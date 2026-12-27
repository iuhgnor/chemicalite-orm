import pytest
from rdkit import Chem
from rdkit.Chem import rdGeneralizedSubstruct
from sqlalchemy import create_engine, event, select
from sqlalchemy.exc import OperationalError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search, register_rdkit_functions
from chemicalite_orm.markush import MarkushStructure, V3000GenerationError
from tests.test_markush_structure import LINK1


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
    __tablename__ = "advanced_query_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol)


TARGETS = [
    (1, "OC1CCCC1"),
    (2, "OC1CCCCC1O"),
    (3, "OC1CCCCC(O)C1O"),
    (4, "OC1CCCCC1"),
    (5, "CCO"),
]


@pytest.fixture()
def session():
    engine = make_engine()
    register_rdkit_functions(engine)
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all(
            [Compound(id=i, molecule=smiles) for i, smiles in TARGETS]
        )
        s.commit()
        yield s
    engine.dispose()


def test_markush_enumerator_integration():
    structure = MarkushStructure.from_v3000(LINK1)
    bundle = structure.to_mol_bundle()
    assert len(bundle) == 4
    enumerated = structure.enumerate()
    assert isinstance(enumerated, tuple)
    assert [mol.GetNumAtoms() for mol in enumerated] == [6, 8, 10, 12]
    assert all(isinstance(mol, Chem.Mol) for mol in enumerated)


def test_markush_generalized_substruct_match():
    structure = MarkushStructure.from_v3000(LINK1)
    extended = structure.to_extended_query()
    outcomes = []
    for _, smiles in TARGETS:
        target = Chem.MolFromSmiles(smiles)
        expected = rdGeneralizedSubstruct.MolHasSubstructMatch(target, extended)
        outcomes.append(expected)
        assert structure.has_substruct_match(target) is expected
        assert structure.has_substruct_match(smiles) is expected
        match = structure.get_substruct_match(target)
        if expected:
            assert isinstance(match, tuple) and match
        else:
            assert match is None
    assert True in outcomes and False in outcomes
    with pytest.raises(TypeError, match="SubstructMatchParameters"):
        structure.has_substruct_match("CCO", params=True)


def test_rgroup_structures_reject_rdkit_advanced_operations():
    structure = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1", rgroups={1: ["*C"]}
    )
    for operation in (
        structure.to_mol_bundle,
        structure.to_extended_query,
    ):
        with pytest.raises(V3000GenerationError, match="RGROUP"):
            operation()
    assert structure.has_substruct_match("Cc1ccccc1") is True
    assert structure.has_substruct_match("Oc1ccccc1") is False
    assert structure.get_substruct_match("Cc1ccccc1") is not None


def test_expand_rgroups_and_rest_h():
    from chemicalite_orm import RLogic

    structure = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1", rgroups={1: ["*C", "*O"]}
    )
    expanded = structure.expand_rgroups()
    assert sorted(Chem.MolToSmiles(mol) for mol in expanded) == [
        "Cc1ccccc1",
        "Oc1ccccc1",
    ]
    with_rest_h = structure.expand_rgroups(include_rest_h=True)
    assert sorted(Chem.MolToSmiles(mol) for mol in with_rest_h) == [
        "Cc1ccccc1",
        "Oc1ccccc1",
        "c1ccccc1",
    ]
    assert structure.has_substruct_match("c1ccccc1") is False
    assert structure.has_substruct_match("c1ccccc1", include_rest_h=True) is True
    assert structure.get_substruct_match("Oc1ccccc1") is not None
    with pytest.raises(V3000GenerationError, match="exceeding"):
        structure.expand_rgroups(max_structures=1)

    rest_h_logic = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1",
        rgroups={1: ["*C"]},
        logic={1: RLogic(rest_h=True)},
    )
    assert sorted(
        Chem.MolToSmiles(mol) for mol in rest_h_logic.expand_rgroups()
    ) == ["Cc1ccccc1", "c1ccccc1"]

    two_labels = MarkushStructure.from_smiles(
        "[*:1]c1ccc([*:2])cc1",
        rgroups={1: ["*C", "*O"], 2: ["*N"]},
    )
    assert sorted(
        Chem.MolToSmiles(mol) for mol in two_labels.expand_rgroups()
    ) == ["Cc1ccc(N)cc1", "Nc1ccc(O)cc1"]


def test_expand_rgroups_rejects_complex_rlogic():
    from chemicalite_orm import RLogic

    structure = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1",
        rgroups={1: ["*C"]},
        logic={1: RLogic(if_then=1, rest_h=True, occurrence="1-3")},
    )
    with pytest.raises(V3000GenerationError, match="RLOGIC"):
        structure.expand_rgroups()


def test_sql_has_substructure_accepts_extended_query(session):
    structure = MarkushStructure.from_v3000(LINK1)
    extended = structure.to_extended_query()
    expected = [
        row_id
        for row_id, smiles in TARGETS
        if rdGeneralizedSubstruct.MolHasSubstructMatch(
            Chem.MolFromSmiles(smiles), extended
        )
    ]
    assert expected

    actual = session.scalars(
        Compound.has_substructure(extended).order_by(Compound.id)
    ).all()
    assert [row.id for row in actual] == expected
    assert session.scalar(Compound.has_substructure(extended).count()) == len(expected)
    assert [
        row.id
        for row in session.scalars(
            select(Compound)
            .where(Compound.has_substructure(extended))
            .order_by(Compound.id)
        )
    ] == expected

    with_params = session.scalars(
        Compound.has_substructure(
            extended, match_params=Chem.SubstructMatchParameters()
        ).order_by(Compound.id)
    ).all()
    assert [row.id for row in with_params] == expected
    with pytest.raises(ValueError, match="adjust is not supported"):
        Compound.has_substructure(extended, adjust=True)


def test_sql_has_substructure_accepts_mol_bundle(session):
    structure = MarkushStructure.from_v3000(LINK1)
    bundle = structure.to_mol_bundle()
    expected = [
        row_id
        for row_id, smiles in TARGETS
        if any(
            Chem.MolFromSmiles(smiles).HasSubstructMatch(member)
            for member in bundle
        )
    ]
    assert expected
    rows = session.scalars(
        Compound.has_substructure(bundle).order_by(Compound.id)
    ).all()
    assert [row.id for row in rows] == expected
    assert session.scalar(Compound.has_substructure(bundle).count()) == len(expected)
    assert [
        row.id
        for row in session.scalars(
            Compound.has_substructure(bundle).filter_by(molecule="OC1CCCC1")
        )
    ] == [1]


def test_extended_query_requires_registered_udf():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, molecule="CCO"))
        session.commit()
        extended = MarkushStructure.from_v3000(LINK1).to_extended_query()
        with pytest.raises(
            OperationalError,
            match="chemicalite_rdkit_extended_is_substruct",
        ):
            session.scalars(
                Compound.has_substructure(extended).order_by(Compound.id)
            ).all()
    engine.dispose()


def test_empty_mol_bundle_rejected():
    from rdkit.Chem import rdMolEnumerator

    empty = rdMolEnumerator.Enumerate(Chem.MolFromSmiles("CCO"))
    with pytest.raises(ValueError, match="contains no molecules"):
        Compound.has_substructure(empty)


def test_markush_generalized_substruct_match_uses_rdkit():
    structure = MarkushStructure.from_v3000(LINK1)
    extended = structure.to_extended_query()
    assert isinstance(
        extended, rdGeneralizedSubstruct.ExtendedQueryMol
    )
    target = Chem.MolFromSmiles("OC1CCCC1")
    assert structure.has_substruct_match(target) == (
        rdGeneralizedSubstruct.MolHasSubstructMatch(target, extended)
    )
    match = structure.get_substruct_match(target)
    assert match == tuple(
        rdGeneralizedSubstruct.MolGetSubstructMatch(target, extended)
    )
    assert structure.get_substruct_match("CCO") is None
    assert structure.has_substruct_match("CCO") is False


def test_cxsmiles_link_node_roundtrip():
    link = MarkushStructure.from_cxsmiles(
        "OC1CCCC1 |LN:1:1.4.2.5|", name="link"
    )
    assert "link_nodes" in link.features
    assert link.link_nodes
    assert link.validate().valid
    cxsmiles = link.to_cxsmiles()
    assert "LN:" in cxsmiles
    back = MarkushStructure.from_cxsmiles(cxsmiles)
    assert back.link_nodes
    assert "link_nodes" in back.features


def test_cxsmiles_position_variation_strict_and_lossy():
    structure = MarkushStructure.from_cxsmiles(
        "CO*.C1=CC=NC=C1 |c:2,4,6,m:2:3.5.4|"
    )
    assert "position_variation" in structure.features
    endpoints = [
        bond.position_variation_endpoints
        for bond in structure.bonds
        if bond.is_position_variation
    ]
    assert len(endpoints) == 1 and len(endpoints[0]) == 3
    with pytest.raises(V3000GenerationError, match="position variation"):
        structure.to_cxsmiles()
    assert isinstance(structure.to_cxsmiles(strict=False), str)
    with pytest.raises(ValueError):
        MarkushStructure.from_cxsmiles("not a cxsmiles")


def test_cxsmiles_rejects_rgroup_definitions():
    structure = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1", rgroups={1: ["*C"]}
    )
    with pytest.raises(V3000GenerationError, match="RGROUP"):
        structure.to_cxsmiles()
