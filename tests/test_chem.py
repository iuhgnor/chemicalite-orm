from unittest.mock import patch

import pytest
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sqlalchemy import create_engine, event, inspect, select, text
from sqlalchemy.exc import StatementError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, load_only, mapped_column

from chemicalite_orm.search import (
    _query_bfp,
    enable_chem_search,
    rebuild_index_tables,
)
from chemicalite_orm.types import Mol


def make_engine():
    engine = create_engine("sqlite:///:memory:")

    @event.listens_for(engine, "connect")
    def load_chemicalite(dbapi_conn, connection_record):
        dbapi_conn.enable_load_extension(True)
        dbapi_conn.load_extension("chemicalite")
        dbapi_conn.enable_load_extension(False)

    return engine


class Base(DeclarativeBase):
    pass


@enable_chem_search(mol_col="molecule", id_col="id", fp_bits=2048, fp_radius=2)
class Compound(Base):
    __tablename__ = "compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[Mol] = mapped_column(Mol, nullable=False)


@pytest.fixture()
def session():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all(
            [
                Compound(id=1, name="ethanol", molecule="CCO"),
                Compound(id=2, name="ether", molecule="CCOC"),
                Compound(id=3, name="benzene", molecule="c1ccccc1"),
                Compound(id=4, name="phenol", molecule="Oc1ccccc1"),
            ]
        )
        s.commit()
        yield s
    engine.dispose()


def test_basic_roundtrip(session):
    c = session.get(Compound, 1)
    assert isinstance(c.molecule, Chem.Mol)
    assert Chem.MolToSmiles(c.molecule) == "CCO"
    raw = session.execute(text("select typeof(molecule) from compound where id=1")).scalar()
    assert raw == "blob"


def test_substructure_exact(session):
    names = session.execute(
        select(Compound.name).where(Compound.has_substructure("c1ccccc1")).order_by(Compound.name)
    ).scalars().all()
    assert names == ["benzene", "phenol"]

    # Pattern fingerprint has false positives on CCOCC; verify exact semantics
    # via realistic chain molecules.
    assert session.execute(
        select(Compound.name).where(Compound.has_substructure("CCO"))
    ).scalars().all() == ["ethanol", "ether"]


def test_similarity_threshold(session):
    # Morgan(r=2,2048) Tanimoto: CCO/CCO=1.0, CCO/CCOC=0.2727, others <=0.0625.
    names = session.execute(
        select(Compound.name).where(Compound.similar_to("CCO", 0.2)).order_by(Compound.name)
    ).scalars().all()
    assert names == ["ethanol", "ether"]
    assert session.execute(
        select(Compound.name).where(Compound.similar_to("CCO", 0.5)).order_by(Compound.name)
    ).scalars().all() == ["ethanol"]
    assert session.execute(
        select(Compound.name).where(Compound.similar_to("CCO", 1.0))
    ).scalars().all() == ["ethanol"]


def test_invalid_smiles_rejected(session):
    with pytest.raises(ValueError):
        Compound.has_substructure("not_a_smiles")
    with pytest.raises(ValueError):
        Compound.similar_to("not_a_smiles")


def test_invalid_threshold(session):
    with pytest.raises(ValueError):
        Compound.similar_to("CCO", 2.0)
    with pytest.raises(TypeError):
        Compound.similar_to("CCO", "0.5")


def test_update_and_delete_maintain_index(session):
    c = session.get(Compound, 1)
    c.molecule = "c1ccccc1"  # becomes benzene
    session.commit()
    names = session.execute(
        select(Compound.name).where(Compound.has_substructure("c1ccccc1")).order_by(Compound.name)
    ).scalars().all()
    assert names == ["benzene", "ethanol", "phenol"]

    session.delete(session.get(Compound, 1))
    session.commit()
    names = session.execute(
        select(Compound.name).where(Compound.has_substructure("c1ccccc1")).order_by(Compound.name)
    ).scalars().all()
    assert names == ["benzene", "phenol"]


def test_primary_key_update_maintains_index(session):
    c = session.get(Compound, 1)
    c.id = 100
    session.commit()
    names = session.execute(
        select(Compound.name).where(Compound.has_substructure("CCO")).order_by(Compound.name)
    ).scalars().all()
    assert names == ["ethanol", "ether"]


def test_rebuild_index_after_bulk_sql(session):
    # Simulate rows loaded outside the ORM in an index-free table, then rebuild.
    session.execute(text("DELETE FROM compound"))
    session.commit()
    session.execute(text("INSERT INTO compound (id, name, molecule) VALUES (1, 'a', mol_from_smiles('CCO'))"))
    session.commit()
    Compound.rebuild_index(session.connection())
    session.commit()
    names = session.execute(
        select(Compound.name).where(Compound.has_substructure("CCO"))
    ).scalars().all()
    assert names == ["a"]


def test_invalid_type_rejected():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add(Compound(id=1, name="bad", molecule=123))
        with pytest.raises((StatementError, TypeError, ValueError)):
            s.flush()
    engine.dispose()


@enable_chem_search()
class NullableCompound(Base):
    __tablename__ = "nullable_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol, nullable=True)


def test_null_molecule_allowed_without_index_row():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all([NullableCompound(id=1, molecule="CCO"), NullableCompound(id=2, molecule=None)])
        s.commit()
        assert s.execute(text("select count(*) from str_idx_nullable_compound")).scalar() == 1
        assert s.execute(select(NullableCompound.id).where(NullableCompound.has_substructure("CCO"))).scalars().all() == [1]
        row = s.get(NullableCompound, 1)
        row.molecule = None
        s.commit()
        assert s.execute(text("select count(*) from str_idx_nullable_compound")).scalar() == 0
        assert s.execute(text("select count(*) from sim_idx_nullable_compound")).scalar() == 0
    engine.dispose()


def test_search_helpers_build_queries_directly(session):
    sub = (
        Compound.has_substructure("c1ccccc1")
        .where(Compound.name != "phenol")
        .order_by(Compound.name)
        .limit(1)
    )
    assert session.scalars(sub).all()[0].name == "benzene"

    similar = Compound.similar_to("CCO", 0.2).where(Compound.name != "ethanol")
    assert session.scalars(similar.order_by(Compound.name)).all()[0].name == "ether"


def test_similarity_results_can_be_ranked_in_sql(session):
    rows = session.scalars(
        Compound.similar_to("CCO", 0.2).order_by_similarity().limit(2)
    ).all()
    assert [row.name for row in rows] == ["ethanol", "ether"]
    assert rows[0].name == "ethanol"  # score 1.0
    assert rows[1].name == "ether"  # score 0.2727

    # Ranking also survives adding a WHERE clause to a similarity query.
    rows = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .where(Compound.name != "ethanol")
        .order_by_similarity()
    ).all()
    assert [row.name for row in rows] == ["ether"]

    with pytest.raises(AttributeError, match="similar_to"):
        Compound.has_substructure("CCO").order_by_similarity()


def test_combined_search_conditions_keep_distinct_parameters(session):
    rows = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .where(Compound.similar_to("CCOC", 0.2))
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["ethanol", "ether"]


@enable_chem_search(fp_bits=16, fp_radius=1)
class ShortFingerprint(Base):
    __tablename__ = "short_fingerprint"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol)


def test_non_default_fingerprint_configuration():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add_all(
            [
                ShortFingerprint(id=1, molecule="CCO"),
                ShortFingerprint(id=2, molecule="CCOC"),
            ]
        )
        session.commit()
        rows = session.scalars(
            ShortFingerprint.similar_to("CCO", 0.2).order_by_similarity()
        ).all()
        assert [row.id for row in rows] == [1, 2]
    engine.dispose()


def test_fingerprint_bits_must_be_byte_aligned():
    with pytest.raises(ValueError, match="multiple of 8"):
        enable_chem_search(fp_bits=10)


@pytest.mark.parametrize(
    ("smiles", "bits", "radius"),
    [
        ("CCO", 2048, 2),
        ("c1ccccc1", 16, 1),
        ("CC(=O)Oc1ccccc1C(=O)O", 256, 2),
        ("C[C@H](O)F", 2048, 2),
    ],
)
def test_query_fingerprint_matches_chemicalite(session, smiles, bits, radius):
    fp = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, fpSize=bits
    ).GetFingerprint(Chem.MolFromSmiles(smiles))
    expected = session.execute(
        text("SELECT mol_morgan_bfp(mol_from_smiles(:s), :r, :b)"),
        {"s": smiles, "r": radius, "b": bits},
    ).scalar_one()
    assert _query_bfp(fp, bits) == bytes(expected)


@pytest.mark.parametrize(
    ("smiles", "bits"),
    [
        ("CCO", 2048),
        ("c1ccccc1", 128),
        ("CC(=O)Oc1ccccc1C(=O)O", 256),
    ],
)
def test_pattern_query_fingerprint_matches_chemicalite(session, smiles, bits):
    fp = Chem.PatternFingerprint(Chem.MolFromSmiles(smiles), fpSize=bits)
    expected = session.execute(
        text("SELECT mol_pattern_bfp(mol_from_smiles(:s), :b)"),
        {"s": smiles, "b": bits},
    ).scalar_one()
    assert _query_bfp(fp, bits) == bytes(expected)


def test_zero_threshold_includes_zero_similarity_rows(session):
    rows = session.scalars(
        Compound.similar_to("CCO", 0.0).order_by(Compound.id)
    ).all()
    assert [row.id for row in rows] == [1, 2, 3, 4]


@enable_chem_search(fp_bits=16, fp_radius=1)
class RebuiltFingerprint(Base):
    __tablename__ = "rebuilt_fingerprint"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol)


def test_rebuild_with_new_fingerprint_config_updates_triggers():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(RebuiltFingerprint(id=1, molecule="CCO"))
        session.commit()
        with engine.begin() as conn:
            rebuild_index_tables(
                conn,
                table_name="rebuilt_fingerprint",
                mol_col="molecule",
                id_col="id",
                bits=32,
                radius=2,
            )
        # 4-byte BFP header plus 32 bits of payload.
        for index_table in ("str_idx_rebuilt_fingerprint", "sim_idx_rebuilt_fingerprint"):
            assert session.execute(
                text(f"SELECT length(fp) FROM {index_table} WHERE id = 1")
            ).scalar() == 8

        session.add(RebuiltFingerprint(id=2, molecule="CCN"))
        session.commit()
        for index_table in ("str_idx_rebuilt_fingerprint", "sim_idx_rebuilt_fingerprint"):
            assert session.execute(
                text(f"SELECT length(fp) FROM {index_table} ORDER BY id")
            ).scalars().all() == [8, 8]
        sim_fp = session.execute(
            text("SELECT fp FROM sim_idx_rebuilt_fingerprint WHERE id = 2")
        ).scalar_one()
        expected_fp = session.execute(
            text("SELECT mol_morgan_bfp(mol_from_smiles(:s), 2, 32)"),
            {"s": "CCN"},
        ).scalar_one()
        assert sim_fp == expected_fp
        assert session.execute(
            text(
                "SELECT id FROM rebuilt_fingerprint WHERE id IN ("
                "SELECT id FROM str_idx_rebuilt_fingerprint "
                "WHERE fp MATCH rdtree_subset(mol_pattern_bfp("
                "mol_from_smiles(:s), 32)))"
            ),
            {"s": "CCN"},
        ).scalars().all() == [2]
    engine.dispose()


def test_drop_all_removes_index_tables_and_recreate_starts_empty():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, name="ethanol", molecule="CCO"))
        session.commit()
    Base.metadata.drop_all(engine)
    tables = set(inspect(engine).get_table_names())
    assert "str_idx_compound" not in tables
    assert "sim_idx_compound" not in tables

    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, name="benzene", molecule="c1ccccc1"))
        session.commit()
        assert [row.name for row in session.scalars(
            Compound.has_substructure("c1ccccc1").select()
        ).all()] == ["benzene"]
    engine.dispose()


def test_rollback_restores_index_state(session):
    row = session.get(Compound, 1)
    row.molecule = "c1ccccc1"
    session.flush()
    assert len(session.scalars(
        Compound.has_substructure("c1ccccc1").select()
    ).all()) == 3
    session.rollback()
    assert [row.name for row in session.scalars(
        Compound.has_substructure("CCO").select()
    ).all()] == ["ethanol", "ether"]


def test_invalid_index_columns_rejected_at_definition():
    with pytest.raises(ValueError, match="molecule column"):
        @enable_chem_search(mol_col="missing")
        class MissingMoleculeColumn(Base):
            __tablename__ = "invalid_search_molecule"
            id: Mapped[int] = mapped_column(primary_key=True)
    with pytest.raises(ValueError, match="single-column primary key"):
        @enable_chem_search(id_col="label")
        class NonPrimaryId(Base):
            __tablename__ = "invalid_search_id"
            id: Mapped[int] = mapped_column(primary_key=True)
            molecule: Mapped[Mol] = mapped_column(Mol)
            label: Mapped[int]


def test_invalid_molecule_column_type_rejected():
    with pytest.raises(ValueError, match="Mol type"):
        @enable_chem_search()
        class StringMolecule(Base):
            __tablename__ = "invalid_search_mol_type"
            id: Mapped[int] = mapped_column(primary_key=True)
            molecule: Mapped[str]


def test_similarity_accepts_rdkit_mol_query(session):
    query = Chem.MolFromSmiles("CCO")
    rows = session.scalars(Compound.similar_to(query, 0.2).order_by_similarity()).all()
    assert [row.name for row in rows] == ["ethanol", "ether"]
    with pytest.raises(ValueError, match="at least one atom"):
        Compound.similar_to(Chem.Mol(), 0.2)
    with pytest.raises(ValueError, match="SMARTS/query"):
        Compound.similar_to(Chem.MolFromSmarts("c1ccccc1"), 0.2)
    with pytest.raises(TypeError):
        Compound.similar_to(123, 0.2)
    with pytest.raises(TypeError):
        Compound.similar_to("", 0.2)


def test_order_by_similarity_is_idempotent(session):
    stmt = Compound.similar_to("CCO", 0.2).order_by_similarity().order_by_similarity()
    assert len(stmt._order_by_clauses) == 2
    assert [row.name for row in session.scalars(stmt.limit(2))] == ["ethanol", "ether"]


def test_condition_helpers_support_offset_options_and_select(session):
    rows = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .order_by(Compound.name)
        .offset(1)
        .limit(1)
    ).all()
    assert [row.name for row in rows] == ["phenol"]

    rows = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .options(load_only(Compound.name))
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["ethanol", "ether"]

    stmt = Compound.similar_to("CCO", 0.2).select()
    assert [
        row.name for row in session.scalars(stmt.order_by(Compound.name))
    ] == ["ethanol", "ether"]


def test_rebuild_index_failure_preserves_previous_index(session):
    with patch(
        "chemicalite_orm.search.create_index_tables",
        side_effect=RuntimeError("boom"),
    ):
        with pytest.raises(RuntimeError, match="boom"):
            Compound.rebuild_index(session.connection())
    names = session.execute(
        select(Compound.name)
        .where(Compound.has_substructure("CCO"))
        .order_by(Compound.name)
    ).scalars().all()
    assert names == ["ethanol", "ether"]


def test_raw_drop_table_discards_stale_index_tables():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, name="ethanol", molecule="CCO"))
        session.commit()
    with engine.begin() as conn:
        conn.execute(text("DROP TABLE compound"))
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, name="benzene", molecule="c1ccccc1"))
        session.commit()
        assert [
            row.name for row in session.scalars(Compound.has_substructure("CCO").select())
        ] == []
        assert [
            row.name
            for row in session.scalars(Compound.has_substructure("c1ccccc1").select())
        ] == ["benzene"]
        assert [
            row.name
            for row in session.scalars(
                Compound.similar_to("CCO", 0.0).order_by_similarity()
            )
        ] == ["benzene"]
    engine.dispose()


def test_reserved_identifiers_and_custom_columns_are_quoted():
    class QuotedBase(DeclarativeBase):
        pass

    @enable_chem_search(mol_col="select", id_col="order", fp_bits=64, fp_radius=2)
    class Quoted(QuotedBase):
        __tablename__ = "group order"
        order: Mapped[int] = mapped_column("order", primary_key=True)
        select: Mapped[Mol] = mapped_column("select", Mol)
        name: Mapped[str] = mapped_column('na"me')

    engine = make_engine()
    QuotedBase.metadata.create_all(engine)
    with Session(engine) as session:
        session.add_all(
            [
                Quoted(order=1, select="CCO", name="ethanol"),
                Quoted(order=2, select="c1ccccc1", name="benzene"),
            ]
        )
        session.commit()
        assert [
            row.name for row in session.scalars(Quoted.has_substructure("CCO").select())
        ] == ["ethanol"]
        assert [
            row.name
            for row in session.scalars(
                Quoted.similar_to("CCO", 0.1).order_by_similarity()
            )
        ] == ["ethanol"]
        row = session.get(Quoted, 1)
        row.select = "c1ccccc1"
        session.commit()
        assert [
            row.name for row in session.scalars(Quoted.has_substructure("CCO").select())
        ] == []
        assert sorted(
            row.name
            for row in session.scalars(Quoted.has_substructure("c1ccccc1").select())
        ) == ["benzene", "ethanol"]
    engine.dispose()
