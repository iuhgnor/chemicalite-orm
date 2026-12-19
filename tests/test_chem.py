import pytest
from rdkit import Chem
from sqlalchemy import create_engine, event, select, text
from sqlalchemy.exc import StatementError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm.search import enable_chem_search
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
