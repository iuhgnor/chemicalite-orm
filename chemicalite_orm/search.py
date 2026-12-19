"""Substructure and similarity search helpers backed by ChemicaLite's rdtree."""

from __future__ import annotations

from typing import Any

from sqlalchemy import event, text
from sqlalchemy.ext.hybrid import hybrid_method
from sqlalchemy.orm import DeclarativeBase
from rdkit import Chem


def _quote(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'


def enable_chem_search(
    mol_col: str = "molecule",
    id_col: str = "id",
    fp_bits: int = 2048,
    fp_radius: int = 2,
):
    """Decorate a SQLAlchemy declarative model with chemical search helpers.

    The decorated class gets two hybrid methods, ``has_substructure`` and
    ``similarity_to``, usable inside both ORM and SQL expressions. Two
    ``rdtree`` virtual tables are created alongside the model's table and kept
    in sync by triggers on insert/update/delete. All column and table names
    are quoted, so reserved or unusual identifiers are safe to use.
    """
    if not isinstance(mol_col, str) or not mol_col:
        raise ValueError("mol_col must be a non-empty string")
    if not isinstance(id_col, str) or not id_col:
        raise ValueError("id_col must be a non-empty string")
    if int(fp_bits) <= 0:
        raise ValueError("fp_bits must be positive")
    if int(fp_radius) < 0:
        raise ValueError("fp_radius must be non-negative")

    def decorator(cls: type[DeclarativeBase]):
        table_name = cls.__tablename__  # type: ignore[attr-defined]
        str_idx_table = f"str_idx_{table_name}"
        sim_idx_table = f"sim_idx_{table_name}"
        bits = int(fp_bits)
        radius = int(fp_radius)
        table_q = _quote(table_name)
        str_q = _quote(str_idx_table)
        sim_q = _quote(sim_idx_table)
        mol_q = _quote(mol_col)
        id_q = _quote(id_col)

        @hybrid_method
        def has_substructure(cls_, submol_smiles: str):
            """Rows whose molecule contains ``submol_smiles`` as a substructure.

            The rdtree fingerprint index pre-filters candidates; the join back
            to the source table makes the result exact because pattern
            fingerprints alone can produce false positives.
            """
            if not isinstance(submol_smiles, str) or not submol_smiles:
                raise TypeError("submol_smiles must be a non-empty string")
            if Chem.MolFromSmiles(submol_smiles) is None:
                raise ValueError(f"invalid SMILES: {submol_smiles!r}")
            sql = f"""
                {table_q}.{id_q} IN (
                    SELECT src.{id_q}
                    FROM {str_q} AS idx
                    JOIN {table_q} AS src ON src.{id_q} = idx.id
                    WHERE idx.fp MATCH rdtree_subset(
                        mol_pattern_bfp(mol_from_smiles(:querymol), {bits})
                    )
                    AND mol_is_substruct(src.{mol_q}, mol_from_smiles(:querymol))
                )
            """
            return text(sql).bindparams(querymol=submol_smiles)

        @hybrid_method
        def similarity_to(
            cls_,
            query_smiles: str,
            threshold: float = 0.7,
        ):
            """Rows with Morgan Tanimoto similarity >= ``threshold``.

            ``rdtree_tanimoto`` performs an indexed threshold search on the
            Morgan fingerprints; ``bfp_tanimoto`` is evaluated afterwards on
            the candidate set so the returned rows are exact. To rank the
            returned rows, compute ``bfp_tanimoto`` with
            ``mol_morgan_bfp(query)`` in an explicit ORDER BY, or sort them in
            Python. The database applies the threshold; ordering is not
            index-backed.
            """
            if not isinstance(query_smiles, str) or not query_smiles:
                raise TypeError("query_smiles must be a non-empty string")
            if Chem.MolFromSmiles(query_smiles) is None:
                raise ValueError(f"invalid SMILES: {query_smiles!r}")
            if isinstance(threshold, bool) or not isinstance(threshold, (int, float)):
                raise TypeError("threshold must be a number")
            if not 0.0 <= float(threshold) <= 1.0:
                raise ValueError("threshold must be between 0 and 1")
            sql = f"""
                {table_q}.{id_q} IN (
                    SELECT src.{id_q}
                    FROM {sim_q} AS idx
                    JOIN {table_q} AS src ON src.{id_q} = idx.id
                    WHERE idx.fp MATCH rdtree_tanimoto(
                        mol_morgan_bfp(mol_from_smiles(:querymol), {radius}, {bits}),
                        :threshold
                    )
                    AND bfp_tanimoto(
                        idx.fp,
                        mol_morgan_bfp(mol_from_smiles(:querymol), {radius}, {bits})
                    ) >= :threshold
                )
            """
            return text(sql).bindparams(querymol=query_smiles, threshold=float(threshold))

        cls.has_substructure = has_substructure  # type: ignore[attr-defined]
        cls.similarity_to = similarity_to  # type: ignore[attr-defined]

        @event.listens_for(cls.__table__, "after_create")
        def _create_index_tables(target, connection, **kw):
            create_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
            )

        def rebuild_index(connection) -> None:
            """Rebuild the two rdtree index tables from the model's data.

            Call this after loading rows outside the ORM (or when the index
            tables were dropped/out of sync). Pass the SQLAlchemy
            ``Connection``; ``None`` cells are skipped because they cannot be
            fingerprinted.
            """
            rebuild_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
            )

        cls.rebuild_index = rebuild_index  # type: ignore[attr-defined]
        return cls

    return decorator


def _index_names(table_name: str) -> tuple[str, str]:
    return f"str_idx_{table_name}", f"sim_idx_{table_name}"


def create_index_tables(
    connection: Any,
    *,
    table_name: str,
    mol_col: str,
    id_col: str,
    bits: int,
    radius: int,
) -> None:
    """Create rdtree index tables and triggers for ``table_name``."""
    str_table, sim_table = _index_names(table_name)
    table_q = _quote(table_name)
    str_q = _quote(str_table)
    sim_q = _quote(sim_table)
    mol_q = _quote(mol_col)
    id_q = _quote(id_col)

    connection.execute(
        text(
            f"CREATE VIRTUAL TABLE IF NOT EXISTS {str_q} "
            f"USING rdtree(id integer, fp bits({bits}))"
        )
    )
    connection.execute(
        text(
            f"CREATE VIRTUAL TABLE IF NOT EXISTS {sim_q} "
            f"USING rdtree(id integer, fp bits({bits}))"
        )
    )

    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_insert_{table_name}")}
            AFTER INSERT ON {table_q}
            BEGIN
                INSERT INTO {str_q}(id, fp)
                SELECT NEW.{id_q}, mol_pattern_bfp(NEW.{mol_q}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;

                INSERT INTO {sim_q}(id, fp)
                SELECT NEW.{id_q}, mol_morgan_bfp(NEW.{mol_q}, {radius}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;
            END;
        """)
    )
    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_delete_{table_name}")}
            AFTER DELETE ON {table_q}
            BEGIN
                DELETE FROM {str_q} WHERE id = OLD.{id_q};
                DELETE FROM {sim_q} WHERE id = OLD.{id_q};
            END;
        """)
    )
    # Trigger on updates to the molecule OR the primary key: a primary-key
    # update would otherwise leave the old index row behind.
    connection.execute(
        text(f"""
            CREATE TRIGGER IF NOT EXISTS {_quote(f"trg_update_{table_name}")}
            AFTER UPDATE OF {mol_q}, {id_q} ON {table_q}
            BEGIN
                DELETE FROM {str_q} WHERE id = OLD.{id_q};
                DELETE FROM {sim_q} WHERE id = OLD.{id_q};

                INSERT INTO {str_q}(id, fp)
                SELECT NEW.{id_q}, mol_pattern_bfp(NEW.{mol_q}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;

                INSERT INTO {sim_q}(id, fp)
                SELECT NEW.{id_q}, mol_morgan_bfp(NEW.{mol_q}, {radius}, {bits})
                WHERE NEW.{mol_q} IS NOT NULL;
            END;
        """)
    )


def rebuild_index_tables(
    connection: Any,
    *,
    table_name: str,
    mol_col: str,
    id_col: str,
    bits: int,
    radius: int,
) -> None:
    """Drop and repopulate the rdtree index tables from ``table_name``.

    ``rdtree`` does not accept ``INSERT ... SELECT`` (the engine reports
    ``constraint failed``), so rows are inserted one at a time.
    """
    str_table, sim_table = _index_names(table_name)
    table_q = _quote(table_name)
    str_q = _quote(str_table)
    sim_q = _quote(sim_table)
    mol_q = _quote(mol_col)
    id_q = _quote(id_col)

    connection.execute(text(f"DROP TABLE IF EXISTS {str_q}"))
    connection.execute(text(f"DROP TABLE IF EXISTS {sim_q}"))
    create_index_tables(
        connection,
        table_name=table_name,
        mol_col=mol_col,
        id_col=id_col,
        bits=bits,
        radius=radius,
    )

    rows = connection.execute(
        text(f"SELECT {id_q}, {mol_q} FROM {table_q} ORDER BY {id_q}")
    ).fetchall()
    for rowid, mol_value in rows:
        if mol_value is None:
            continue
        connection.execute(
            text(
                f"INSERT INTO {str_q}(id, fp) "
                f"VALUES (:rowid, mol_pattern_bfp(:mol, {bits}))"
            ),
            {"rowid": rowid, "mol": mol_value},
        )
        connection.execute(
            text(
                f"INSERT INTO {sim_q}(id, fp) "
                f"VALUES (:rowid, mol_morgan_bfp(:mol, {radius}, {bits}))"
            ),
            {"rowid": rowid, "mol": mol_value},
        )
