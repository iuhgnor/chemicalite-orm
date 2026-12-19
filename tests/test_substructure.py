import pytest
from rdkit import Chem
from sqlalchemy import create_engine, event, select, text
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm.molecules import SMILES_SAMPLE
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
    __tablename__ = "generic_substructure_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[Mol] = mapped_column(Mol)


@enable_chem_search(mol_col="molecule", id_col="id", fp_bits=2048, fp_radius=2)
class SampleCompound(Base):
    __tablename__ = "generic_substructure_sample"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol)


BLOG_MOLECULES = {
    10: ("m1", "Cc1cc(C)nc(NC(=O)c2ccc3c(c2)OCO3)c1"),
    11: ("m2", "c1cc(C)nc(NC(=O)c2ccc3c(c2)OCO3)c1"),
    12: ("m3", "c1cc(C)nc(N(C)C(=O)c2ccc3c(c2)OCO3)c1"),
}
BLOG_QUERY = "*c1cccc(NC(=O)*)n1"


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
        s.add_all(
            [
                Compound(id=id_, name=name, molecule=smiles)
                for id_, (name, smiles) in BLOG_MOLECULES.items()
            ]
        )
        s.commit()
        yield s
    engine.dispose()


def _names(session, query=None, **kwargs):
    condition = (
        Compound.has_substructure(query, **kwargs)
        if query is not None
        else Compound.has_substructure(**kwargs)
    )
    return session.scalars(
        select(Compound.name)
        .where(condition)
        .order_by(Compound.name)
    ).all()


def test_blog_generic_substructure_options(session):
    # A raw SMILES asterisk is an atom, not a generic wildcard.
    assert _names(session, BLOG_QUERY) == []

    # Default AdjustQueryProperties inverts the dummy atoms and constrains
    # chain-atom degree; it matches the two amide molecules without N-methyl.
    assert _names(session, BLOG_QUERY, adjust=True) == ["m2", "m3"]

    no_degree = Chem.AdjustQueryParameters()
    no_degree.adjustDegree = False
    assert _names(session, BLOG_QUERY, adjust=no_degree) == ["m1", "m2", "m3"]

    degree_without_rings_or_dummies = Chem.AdjustQueryParameters()
    degree_without_rings_or_dummies.adjustDegree = True
    degree_without_rings_or_dummies.adjustDegreeFlags = (
        Chem.ADJUST_IGNORERINGS | Chem.ADJUST_IGNOREDUMMIES
    )
    assert _names(session, BLOG_QUERY, adjust=degree_without_rings_or_dummies) == [
        "m1",
        "m2",
    ]


def test_mol_and_smarts_queries_are_accepted(session):
    smarts = Chem.MolFromSmarts("c1ccccc1")
    assert _names(session, smarts) == ["benzene", "m1", "m2", "m3", "phenol"]

    smiles_query = Chem.MolFromSmiles(BLOG_QUERY)
    assert _names(session, smiles_query, adjust=True) == ["m2", "m3"]

    molblock_query = Chem.MolFromMolBlock(
        Chem.MolToMolBlock(Chem.MolFromSmiles("CCO"))
    )
    assert _names(session, molblock_query) == ["ethanol", "ether"]
    assert _names(session, "CCO", adjust=False) == ["ethanol", "ether"]


def test_query_object_not_mutated_and_adjust_argument_validated(session):
    query = Chem.MolFromSmiles(BLOG_QUERY)
    before = Chem.MolToSmiles(query)
    params = Chem.AdjustQueryParameters()
    params.adjustDegree = False
    assert _names(session, query, adjust=params) == ["m1", "m2", "m3"]
    assert Chem.MolToSmiles(query) == before

    with pytest.raises(TypeError):
        Compound.has_substructure("CCO", adjust="default")
    with pytest.raises(TypeError):
        Compound.has_substructure(123)
    with pytest.raises(TypeError):
        Compound.has_substructure("")
    with pytest.raises(ValueError):
        Compound.has_substructure("not_a_smiles")

    # Keep the original keyword argument name working.
    assert _names(session, submol_smiles="CCO") == ["ethanol", "ether"]


def test_combined_substructure_conditions_keep_distinct_parameters(session):
    rows = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .where(Compound.has_substructure("O"))
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["m1", "m2", "m3", "phenol"]

    rows = session.scalars(
        Compound.has_substructure("CCO")
        .where(Compound.has_substructure("COC"))
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["ether"]


def _params(**values):
    params = Chem.AdjustQueryParameters.NoAdjustments()
    for key, value in values.items():
        setattr(params, key, value)
    return params


def test_adjusted_queries_match_rdkit_and_prefilter_is_sound():
    engine = make_engine()
    Base.metadata.create_all(engine)
    target_mols = [Chem.MolFromSmiles(smiles) for smiles in SMILES_SAMPLE]
    variants = {
        "default": True,
        "no_degree": _params(adjustDegree=False),
        "heavy_degree": _params(
            adjustHeavyDegree=True,
            adjustHeavyDegreeFlags=Chem.ADJUST_IGNORERINGS | Chem.ADJUST_IGNOREDUMMIES,
        ),
        "ring_count": _params(
            adjustRingCount=True,
            adjustRingCountFlags=Chem.ADJUST_IGNORERINGS | Chem.ADJUST_IGNOREDUMMIES,
        ),
        "ring_chain": _params(adjustRingChain=True),
        "conjugated_five_rings": _params(adjustConjugatedFiveRings=True),
        "single_bonds_between_aromatic_atoms": _params(
            adjustSingleBondsBetweenAromaticAtoms=True
        ),
        "single_bonds_to_degree_one_neighbors": _params(
            adjustSingleBondsToDegreeOneNeighbors=True
        ),
        "generic_atoms": _params(makeAtomsGeneric=True),
        "generic_bonds": _params(makeBondsGeneric=True),
        "stereo_bonds": _params(useStereoCareForBonds=True),
    }
    queries = [
        BLOG_QUERY,
        "c1ccccc1",
        "c1nnccc1",
        "COC",
        "C1CCCCC1",
        "CCO",
    ]
    with Session(engine) as session:
        session.add_all(
            [
                SampleCompound(id=index, molecule=smiles)
                for index, smiles in enumerate(SMILES_SAMPLE, 1)
            ]
        )
        session.commit()
        for query in queries:
            query_mol = Chem.MolFromSmiles(query)
            for name, adjust in variants.items():
                if adjust is True:
                    adjusted = Chem.AdjustQueryProperties(query_mol)
                else:
                    adjusted = Chem.AdjustQueryProperties(query_mol, adjust)
                expected = [
                    index
                    for index, target in enumerate(target_mols, 1)
                    if target.HasSubstructMatch(adjusted)
                ]
                actual = session.scalars(
                    select(SampleCompound.id)
                    .where(SampleCompound.has_substructure(query, adjust=adjust))
                    .order_by(SampleCompound.id)
                ).all()
                assert actual == expected, (query, name)

                candidates = session.scalars(
                    text(
                        "select id from str_idx_generic_substructure_sample "
                        "where fp match rdtree_subset("
                        "mol_pattern_bfp(mol_from_binary_mol(:query), 2048)) "
                        "order by id"
                    ),
                    {"query": adjusted.ToBinary()},
                ).all()
                assert set(expected) <= set(candidates), (query, name)
    engine.dispose()
