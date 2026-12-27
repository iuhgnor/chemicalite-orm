"""Substructure and similarity search helpers backed by ChemicaLite's rdtree."""

from __future__ import annotations

from typing import Any, Union

from sqlalchemy import LargeBinary, Select, bindparam, column, event, func, select, table, text
from sqlalchemy.orm import DeclarativeBase
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

from .types import Mol


def _quote(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'


def _query_bfp(fingerprint, bits: int) -> bytes:
    """Serialize an RDKit fingerprint in ChemicaLite's fixed BFP format."""
    payload = bytearray((bits + 7) // 8)
    for bit in fingerprint.GetOnBits():
        payload[bit // 8] |= 1 << (bit % 8)
    return b"BFP\0" + bytes(payload)


def _prepare_substructure_query(
    query: Union[str, Chem.Mol],
    adjust: Union[bool, Chem.AdjustQueryParameters, None],
) -> Chem.Mol:
    """Parse a SMILES string or copy an RDKit query and apply query tuning."""
    if isinstance(query, str):
        if not query:
            raise TypeError(
                "submol_smiles must be a non-empty SMILES string or an RDKit Mol"
            )
        query_mol = Chem.MolFromSmiles(query)
        if query_mol is None:
            raise ValueError(f"invalid SMILES: {query!r}")
    elif isinstance(query, Chem.Mol):
        query_mol = query
    else:
        raise TypeError(
            "submol_smiles must be a non-empty SMILES string or an RDKit Mol"
        )

    if adjust is None or adjust is False:
        return query_mol
    if adjust is True:
        parameters = Chem.AdjustQueryParameters()
    elif isinstance(adjust, Chem.AdjustQueryParameters):
        parameters = adjust
    else:
        raise TypeError("adjust must be a bool or Chem.AdjustQueryParameters")

    # Do not alter a caller-owned RDKit molecule. The adjusted copy is also
    # what is serialized and sent to SQLite.
    adjusted = Chem.AdjustQueryProperties(Chem.Mol(query_mol), parameters)
    if adjusted is None:
        raise ValueError("could not adjust the substructure query")
    return adjusted


class _ChemSelect(Select):
    """A model SELECT that remembers how to order similarity matches."""

    inherit_cache = True

    def order_by_similarity(self):
        score = getattr(self, "_chem_score", None)
        if score is None:
            raise AttributeError(
                "order_by_similarity() is only available for similar_to()"
            )
        if getattr(self, "_chem_similarity_ordered", False):
            return self
        stmt = self.order_by(score().desc(), self._chem_id.asc())
        stmt._chem_similarity_ordered = True
        return stmt


class _ChemCondition:
    """A chemical predicate that can also start an ORM query.

    SQLAlchemy uses ``__clause_element__`` when the object is placed in a
    ``WHERE`` clause. Query methods build a ``SELECT`` for the decorated model;
    use :meth:`select` to reach any SQLAlchemy option not exposed here.
    """

    __slots__ = ("_condition", "_select")

    def __init__(self, condition, select_builder):
        self._condition = condition
        self._select = select_builder

    def __clause_element__(self):
        return self._condition

    def select(self):
        """Return the model query for this condition, without a row limit."""
        return self._select()

    def where(self, *criteria):
        return self._select().where(*criteria)

    def order_by(self, *criteria):
        return self._select().order_by(*criteria)

    def limit(self, limit):
        return self._select().limit(limit)

    def offset(self, offset):
        return self._select().offset(offset)

    def options(self, *options):
        return self._select().options(*options)

    def order_by_similarity(self):
        """Order similarity matches by descending exact score, then id."""
        return self._select().order_by_similarity()


def enable_chem_search(
    mol_col: str = "molecule",
    id_col: str = "id",
    fp_bits: int = 2048,
    fp_radius: int = 2,
):
    """Decorate a SQLAlchemy declarative model with chemical search helpers.

    The decorated class gets two search methods, ``has_substructure`` and
    ``similar_to``. Their results remain valid SQL expressions for
    ``WHERE`` clauses and can also start a model ``SELECT`` directly. Two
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
    if int(fp_bits) % 8:
        raise ValueError("fp_bits must be a multiple of 8")
    if int(fp_radius) < 0:
        raise ValueError("fp_radius must be non-negative")

    def decorator(cls: type[DeclarativeBase]):
        table_name = cls.__tablename__  # type: ignore[attr-defined]
        str_idx_table = f"str_idx_{table_name}"
        sim_idx_table = f"sim_idx_{table_name}"
        bits = int(fp_bits)
        radius = int(fp_radius)
        if mol_col not in cls.__table__.c:
            raise ValueError(f"{cls.__name__} has no molecule column {mol_col!r}")
        if id_col not in cls.__table__.c:
            raise ValueError(f"{cls.__name__} has no id column {id_col!r}")
        id_column = cls.__table__.c[id_col]
        mol_column = cls.__table__.c[mol_col]
        if not isinstance(mol_column.type, Mol):
            raise ValueError(
                f"{cls.__name__} molecule column {mol_col!r} must use the Mol type"
            )
        try:
            integer_id = id_column.type.python_type is int
        except NotImplementedError:
            integer_id = False
        if not integer_id:
            raise ValueError("id_col must use an integer type")
        if not id_column.primary_key or len(cls.__table__.primary_key.columns) != 1:
            raise ValueError("id_col must be the model's single-column primary key")
        # Describe the rdtree tables to SQLAlchemy so a search can be a
        # composable ORM query instead of an opaque SQL string.
        str_index = table(str_idx_table, column("id"), column("fp"))
        sim_index = table(sim_idx_table, column("id"), column("fp"))

        def has_substructure(
            cls_,
            submol_smiles: Union[str, Chem.Mol],
            *,
            adjust: Union[bool, Chem.AdjustQueryParameters, None] = None,
        ) -> _ChemCondition:
            """Rows whose molecule contains the query as a substructure.

            The rdtree fingerprint index pre-filters candidates; the join back
            to the source table makes the result exact because pattern
            fingerprints alone can produce false positives.

            ``submol_smiles`` may be a SMILES string or an RDKit molecule
            (including one built from SMARTS). Pass ``adjust=True`` to apply
            RDKit's default :class:`~rdkit.Chem.AdjustQueryParameters`, or
            pass a configured parameters object to tune generic atoms/bonds,
            degree constraints, and ring constraints. The default,
            ``adjust=None``, preserves the query without adjustment.

            The returned condition supports ``where``, ``order_by`` and
            ``limit`` directly, or :meth:`select` for the whole query.
            """
            query_mol = _prepare_substructure_query(submol_smiles, adjust)
            query_expr = func.mol_from_binary_mol(
                bindparam(
                    "_chem_substructure_query",
                    value=query_mol.ToBinary(),
                    type_=LargeBinary,
                    unique=True,
                )
            )

            def candidate_ids():
                src = cls.__table__.alias("_chem_src")
                return (
                    select(str_index.c.id)
                    .select_from(str_index)
                    .join(src, src.c[id_col] == str_index.c.id)
                    .where(
                        str_index.c.fp.op("MATCH")(
                            func.rdtree_subset(
                                func.mol_pattern_bfp(query_expr, bits)
                            )
                        ),
                        func.mol_is_substruct(src.c[mol_col], query_expr),
                    )
                )

            # IN keeps the existing form composable with any outer SELECT.
            # The source table is aliased because the outer query also uses
            # the model's table; an unaliased join would be correlated away.
            # Reusing the condition for convenience queries keeps the
            # substructure SQL identical to the established WHERE form.
            condition = id_column.in_(candidate_ids())
            return _ChemCondition(
                condition, lambda: _ChemSelect(cls).where(condition)
            )

        def similar_to(
            cls_,
            query_smiles: Union[str, Chem.Mol],
            threshold: float = 0.7,
        ) -> _ChemCondition:
            """Rows with Morgan Tanimoto similarity >= ``threshold``.

            ``query_smiles`` may be a SMILES string or an RDKit molecule.
            ``rdtree_tanimoto`` performs an indexed threshold search on the
            Morgan fingerprints; ``bfp_tanimoto`` is evaluated afterwards on
            the candidate set so the returned rows are exact. To rank the
            returned rows, use ``order_by_similarity()`` on the result. Many
            query methods (``where``, ``order_by``, ``limit``, ...) are
            available directly.
            """
            if isinstance(query_smiles, str):
                if not query_smiles:
                    raise TypeError(
                        "query_smiles must be a non-empty SMILES string or an RDKit Mol"
                    )
                query_mol_obj = Chem.MolFromSmiles(query_smiles)
                if query_mol_obj is None:
                    raise ValueError(f"invalid SMILES: {query_smiles!r}")
            elif isinstance(query_smiles, Chem.Mol):
                query_mol_obj = query_smiles
            else:
                raise TypeError(
                    "query_smiles must be a non-empty SMILES string or an RDKit Mol"
                )
            if query_mol_obj.GetNumAtoms() == 0:
                raise ValueError("query molecule must contain at least one atom")
            if query_mol_obj.HasQuery():
                raise ValueError(
                    "similarity query must be a concrete molecule, "
                    "not a SMARTS/query molecule"
                )
            if isinstance(threshold, bool) or not isinstance(threshold, (int, float)):
                raise TypeError("threshold must be a number")
            if not 0.0 <= float(threshold) <= 1.0:
                raise ValueError("threshold must be between 0 and 1")
            value = float(threshold)
            query_bfp = _query_bfp(
                rdFingerprintGenerator.GetMorganGenerator(
                    radius=radius, fpSize=bits
                ).GetFingerprint(query_mol_obj),
                bits,
            )

            def query_fp():
                return bindparam(
                    "_chem_query_fp", value=query_bfp, type_=LargeBinary, unique=True
                )

            def matches():
                exact = func.bfp_tanimoto(sim_index.c.fp, query_fp()) >= value
                if value == 0.0:
                    # rdtree_tanimoto omits candidates with zero shared bits.
                    # At threshold zero those still satisfy Tanimoto >= 0.
                    return (exact,)
                return (
                    sim_index.c.fp.op("MATCH")(
                        func.rdtree_tanimoto(query_fp(), value)
                    ),
                    exact,
                )

            def candidate_ids():
                return select(sim_index.c.id).where(*matches())

            def score():
                return func.bfp_tanimoto(sim_index.c.fp, query_fp())

            def build_select():
                stmt = (
                    _ChemSelect(cls)
                    .join(
                        sim_index,
                        id_column == sim_index.c.id,
                    )
                    .where(*matches())
                )
                stmt._chem_score = score
                stmt._chem_id = id_column
                return stmt

            return _ChemCondition(id_column.in_(candidate_ids()), build_select)

        cls.has_substructure = classmethod(has_substructure)  # type: ignore[attr-defined]
        cls.similar_to = classmethod(similar_to)  # type: ignore[attr-defined]

        @event.listens_for(cls.__table__, "after_create")
        def _create_index_tables(target, connection, **kw):
            # A table dropped outside SQLAlchemy's metadata leaves its rdtree
            # tables behind; the newly created table starts empty, so any
            # existing index rows are stale. Remove them before recreating.
            for index_table in (str_idx_table, sim_idx_table):
                connection.execute(
                    text(f"DROP TABLE IF EXISTS {_quote(index_table)}")
                )
            create_index_tables(
                connection,
                table_name=table_name,
                mol_col=mol_col,
                id_col=id_col,
                bits=bits,
                radius=radius,
            )

        @event.listens_for(cls.__table__, "after_drop")
        def _drop_index_tables(target, connection, **kw):
            # The virtual tables are not part of the model's metadata, so
            # drop them explicitly; otherwise a later create_all would reuse
            # stale fingerprints for an empty table.
            for index_table in (str_idx_table, sim_idx_table):
                connection.execute(
                    text(f"DROP TABLE IF EXISTS {_quote(index_table)}")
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


def _drop_triggers(connection: Any, table_name: str) -> None:
    for prefix in ("trg_insert_", "trg_delete_", "trg_update_"):
        connection.execute(
            text(f"DROP TRIGGER IF EXISTS {_quote(prefix + table_name)}")
        )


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

    # Rebuilds can change fp_bits/fp_radius. Remove the old triggers so the
    # new definitions cannot be skipped by CREATE TRIGGER IF NOT EXISTS.
    _drop_triggers(connection, table_name)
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

    transaction = (
        connection.begin_nested() if connection.in_transaction() else connection.begin()
    )
    with transaction:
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
        str_rows = []
        sim_rows = []
        for rowid, mol_value in rows:
            if mol_value is None:
                continue
            params = {"rowid": rowid, "mol": mol_value}
            str_rows.append(params)
            sim_rows.append(params)
        if str_rows:
            connection.execute(
                text(
                    f"INSERT INTO {str_q}(id, fp) "
                    f"VALUES (:rowid, mol_pattern_bfp(:mol, {bits}))"
                ),
                str_rows,
            )
            connection.execute(
                text(
                    f"INSERT INTO {sim_q}(id, fp) "
                    f"VALUES (:rowid, mol_morgan_bfp(:mol, {radius}, {bits}))"
                ),
                sim_rows,
            )
