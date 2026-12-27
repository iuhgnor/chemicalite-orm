import pytest
from rdkit import Chem
from sqlalchemy import create_engine, event, select
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search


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


@enable_chem_search()
class Compound(Base):
    __tablename__ = "structure_query_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[Mol] = mapped_column(Mol)


ROWS = [
    (1, "ethanol", "CCO"),
    (2, "ether", "CCOC"),
    (3, "benzene", "c1ccccc1"),
    (4, "phenol", "Oc1ccccc1"),
]


@pytest.fixture()
def session():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all(
            [Compound(id=i, name=name, molecule=smiles) for i, name, smiles in ROWS]
        )
        s.commit()
        yield s
    engine.dispose()


@pytest.mark.parametrize("query", ["CCOC", "c1ccccc1", "CCO", "C"])
def test_has_superstructure_matches_rdkit_semantics(session, query):
    query_mol = Chem.MolFromSmiles(query)
    expected = sorted(
        name
        for _, name, smiles in ROWS
        if query_mol.HasSubstructMatch(Chem.MolFromSmiles(smiles))
    )
    actual = sorted(
        row.name
        for row in session.scalars(
            Compound.has_superstructure(query).order_by(Compound.name)
        )
    )
    assert actual == expected


def test_exact_match_canonical_equivalence(session):
    assert [
        row.name
        for row in session.scalars(
            Compound.exact_match("CCO").order_by(Compound.name)
        )
    ] == ["ethanol"]
    assert [
        row.name
        for row in session.scalars(
            Compound.exact_match("OCC").order_by(Compound.name)
        )
    ] == ["ethanol"]
    assert [
        row.name
        for row in session.scalars(
            Compound.exact_match(Chem.MolFromSmiles("c1ccccc1")).select()
        )
    ] == ["benzene"]
    assert session.scalars(Compound.exact_match("CCN").select()).all() == []


def test_structure_conditions_support_chaining_and_count(session):
    rows = session.scalars(
        Compound.has_superstructure("CCOC")
        .filter_by(name="ethanol")
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["ethanol"]
    assert session.scalar(Compound.has_superstructure("CCOC").count()) == 2
    assert session.scalar(Compound.exact_match("CCO").count()) == 1
    assert sorted(
        row.name
        for row in session.scalars(
            select(Compound).where(Compound.has_superstructure("CCOC"))
        )
    ) == ["ethanol", "ether"]


def test_structure_query_validation(session):
    for method in (Compound.has_superstructure, Compound.exact_match):
        with pytest.raises(TypeError):
            method("")
        with pytest.raises(TypeError):
            method(123)
        with pytest.raises(ValueError):
            method("not_a_smiles")
        with pytest.raises(ValueError, match="SMARTS/query"):
            method(Chem.MolFromSmarts("c1ccccc1"))
        with pytest.raises(ValueError, match="at least one atom"):
            method(Chem.Mol())
