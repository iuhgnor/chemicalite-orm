import pytest
from rdkit import Chem
from sqlalchemy import create_engine, event, text
from sqlalchemy.exc import OperationalError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search, register_rdkit_functions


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
    __tablename__ = "match_params_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[Mol] = mapped_column(Mol)


ROWS = [
    (1, "R", "C[C@H](O)F"),
    (2, "S", "C[C@@H](O)F"),
    (3, "achiral", "CC(O)F"),
    (4, "ethanol", "CCO"),
]


@pytest.fixture()
def session():
    engine = make_engine()
    register_rdkit_functions(engine)
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all(
            [Compound(id=i, name=name, molecule=smiles) for i, name, smiles in ROWS]
        )
        s.commit()
        yield s
    engine.dispose()


def _names(session, query, **kwargs):
    return sorted(
        row.name
        for row in session.scalars(
            Compound.has_substructure(query, **kwargs).order_by(Compound.name)
        )
    )


def test_default_match_ignores_chirality(session):
    assert _names(session, "C[C@H](O)F") == ["R", "S", "achiral"]


def test_use_chirality_matches_rdkit(session):
    query = Chem.MolFromSmiles("C[C@H](O)F")
    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    expected = sorted(
        name
        for _, name, smiles in ROWS
        if Chem.MolFromSmiles(smiles).HasSubstructMatch(query, params)
    )
    assert _names(session, query, match_params=params) == expected
    assert expected == ["R"]

    other = Chem.MolFromSmiles("C[C@@H](O)F")
    expected_other = sorted(
        name
        for _, name, smiles in ROWS
        if Chem.MolFromSmiles(smiles).HasSubstructMatch(other, params)
    )
    assert _names(session, other, match_params=params) == expected_other
    assert expected_other == ["S"]


def test_match_params_condition_supports_chaining_and_count(session):
    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    cond = Compound.has_substructure("C[C@H](O)F", match_params=params)
    assert session.scalar(cond.count()) == 1
    assert [row.name for row in session.scalars(cond.filter_by(name="R"))] == ["R"]


def test_match_params_validation(session):
    with pytest.raises(TypeError, match="SubstructMatchParameters"):
        Compound.has_substructure("CCO", match_params=True)


def test_match_params_requires_registered_udf():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, name="ethanol", molecule="CCO"))
        session.commit()
        with pytest.raises(OperationalError, match="chemicalite_rdkit_is_substruct"):
            session.scalars(
                Compound.has_substructure(
                    "CCO", match_params=Chem.SubstructMatchParameters()
                ).order_by(Compound.id)
            ).all()
    engine.dispose()


def test_register_rdkit_functions_on_connection_and_validation():
    engine = make_engine()
    with engine.begin() as conn:
        register_rdkit_functions(conn)
        assert conn.execute(
            text("SELECT chemicalite_rdkit_is_substruct(NULL, NULL, '{}')")
        ).scalar() == 0
    with pytest.raises(TypeError):
        register_rdkit_functions("not-an-engine")
    engine.dispose()
