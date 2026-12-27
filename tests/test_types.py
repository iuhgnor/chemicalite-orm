import pytest
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from sqlalchemy import create_engine, event, select
from sqlalchemy.exc import StatementError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Bfp, Mol, enable_chem_search
from chemicalite_orm.functions import (
    bfp_tanimoto,
    mol_from_smiles,
    mol_morgan_bfp,
    mol_to_smiles,
)
from chemicalite_orm.types import _decode_bfp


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
class TypedSample(Base):
    __tablename__ = "typed_sample"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol, nullable=True)
    fingerprint: Mapped[Bfp] = mapped_column(Bfp, nullable=True)


@pytest.fixture()
def session():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        yield s
    engine.dispose()


def _morgan(smiles, bits=2048, radius=2):
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=radius, fpSize=bits
    ).GetFingerprint(Chem.MolFromSmiles(smiles))


def test_mol_roundtrip_and_comparison(session):
    query_fp = _morgan("CCO")
    session.add(TypedSample(id=1, molecule="CCO", fingerprint=query_fp))
    session.add(TypedSample(id=2, molecule=None, fingerprint=None))
    session.commit()

    row = session.get(TypedSample, 1)
    assert isinstance(row.molecule, Chem.Mol)
    assert Chem.MolToSmiles(row.molecule) == "CCO"
    assert isinstance(row.fingerprint, DataStructs.ExplicitBitVect)
    assert row.fingerprint.GetNumBits() == 2048
    assert DataStructs.TanimotoSimilarity(query_fp, row.fingerprint) == pytest.approx(1.0)

    assert [
        item.id
        for item in session.scalars(
            select(TypedSample).where(
                TypedSample.molecule == Chem.MolFromSmiles("CCO")
            )
        )
    ] == [1]

    empty = session.get(TypedSample, 2)
    assert empty.molecule is None
    assert empty.fingerprint is None


def test_bfp_function_expression_returns_rdkit_vect(session):
    fingerprint = session.scalar(
        select(mol_morgan_bfp(mol_from_smiles("CCO"), 2, 2048))
    )
    assert isinstance(fingerprint, DataStructs.ExplicitBitVect)
    assert DataStructs.TanimotoSimilarity(fingerprint, _morgan("CCO")) == pytest.approx(1.0)


def test_function_wrappers_bind_rdkit_arguments(session):
    assert session.scalar(select(mol_to_smiles(Chem.MolFromSmiles("CCO")))) == "CCO"
    left = _morgan("CCO")
    right = _morgan("CCOC")
    score = session.scalar(select(bfp_tanimoto(left, right)))
    assert score == pytest.approx(DataStructs.TanimotoSimilarity(left, right))


def test_bfp_decoder_rejects_invalid_payload():
    with pytest.raises(ValueError, match="invalid BFP payload"):
        _decode_bfp(b"not-a-bfp")


def test_bfp_rejects_unsupported_input(session):
    session.add(TypedSample(id=3, molecule=None, fingerprint=123))
    with pytest.raises((StatementError, TypeError, ValueError)):
        session.flush()
