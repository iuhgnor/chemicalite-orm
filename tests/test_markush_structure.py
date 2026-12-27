import pytest
from rdkit import Chem

from chemicalite_orm.markush import (
    LinkNode,
    MarkushStructure,
    RGroupDefinition,
    RGroupMember,
    RLogic,
    V3000ParseError,
    V3000ValidationError,
    validate_v3000,
)

# Examples from the RDKit blog post "Intro to the molecule enumerator":
# https://greglandrum.github.io/rdkit-blog/posts/2021-05-13-intro-to-the-molecule-enumerator.html
PV1 = """  Mrv2007 06232015292D          

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 9 8 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C -1.7083 2.415 0 0
M  V30 2 C -3.042 1.645 0 0
M  V30 3 C -3.042 0.105 0 0
M  V30 4 N -1.7083 -0.665 0 0
M  V30 5 C -0.3747 0.105 0 0
M  V30 6 C -0.3747 1.645 0 0
M  V30 7 * -0.8192 1.3883 0 0
M  V30 8 O -0.8192 3.6983 0 0
M  V30 9 C 0.5145 4.4683 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 3
M  V30 3 1 3 4
M  V30 4 2 4 5
M  V30 5 1 5 6
M  V30 6 2 1 6
M  V30 7 1 7 8 ENDPTS=(3 1 5 6) ATTACH=ANY
M  V30 8 1 8 9
M  V30 END BOND
M  V30 END CTAB
M  END"""

LINK1 = """one linknode
  Mrv2007 06222005102D          

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 6 6 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 8.25 12.1847 0 0
M  V30 2 C 6.9164 12.9547 0 0
M  V30 3 C 6.9164 14.4947 0 0
M  V30 4 C 9.5836 14.4947 0 0
M  V30 5 C 9.5836 12.9547 0 0
M  V30 6 O 8.25 10.6447 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3
M  V30 3 1 4 5
M  V30 4 1 1 5
M  V30 5 1 3 4
M  V30 6 1 1 6
M  V30 END BOND
M  V30 LINKNODE 1 4 2 1 2 1 5
M  V30 END CTAB
M  END"""

# RDKit FileParsers/test_data/query_A.v3k.mol (atom "A" generic atom)
QUERY_A = """  Mrv2007 06162014152D          

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 7 7 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C -1.21 1.3201 0 0
M  V30 2 C -2.5437 0.5501 0 0
M  V30 3 C -2.5437 -0.9901 0 0
M  V30 4 C -1.21 -1.7601 0 0
M  V30 5 C 0.1238 -0.9901 0 0
M  V30 6 C 0.1238 0.5501 0 0
M  V30 7 A -3.8774 -1.7601 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 1 6
M  V30 3 2 2 3
M  V30 4 1 3 4
M  V30 5 2 4 5
M  V30 6 1 5 6
M  V30 7 1 3 7
M  V30 END BOND
M  V30 END CTAB
M  END"""


def test_from_smiles_roundtrip_and_canonical_output():
    structure = MarkushStructure.from_smiles("CCO", name="ethanol")
    assert structure.name == "ethanol"
    assert len(structure.atoms) == 3
    assert len(structure.bonds) == 2
    assert structure.features == frozenset()
    report = structure.validate()
    assert report.valid
    text = structure.to_v3000()
    assert "M  V30 COUNTS 3 2 0 0 0" in text
    assert MarkushStructure.from_v3000(text) == structure


def test_original_v3000_preserved_and_canonical_rewritten():
    text = "\n" + PV1 + "\n"
    structure = MarkushStructure.from_v3000(text)
    assert structure.original_v3000 == text
    assert structure.to_v3000(canonical=False) == text
    canonical = structure.to_v3000(canonical=True)
    assert MarkushStructure.from_v3000(canonical) == structure


def test_rdkit_generic_query_atoms_parse_and_roundtrip():
    structure = MarkushStructure.from_v3000(QUERY_A)
    assert structure.atoms[6].symbol == "A"
    assert structure.atoms[6].is_query_atom
    assert "query_atoms" in structure.features
    assert structure.validate().valid
    reparsed = MarkushStructure.from_v3000(structure.to_v3000())
    assert reparsed == structure


def test_from_mol_converts_smarts_query_features():
    molecular_structure = MarkushStructure.from_mol(
        Chem.MolFromSmarts("[c,n]1ccccc1"), name="atom-list"
    )
    assert molecular_structure.atoms[0].symbol == "[C,N]"
    assert {"query_atoms", "atom_lists"} <= molecular_structure.features
    assert MarkushStructure.from_v3000(
        molecular_structure.to_v3000()
    ) == molecular_structure

    smartsq = MarkushStructure.from_mol(
        Chem.MolFromSmarts("[#6;A]1ccccc1"), name="smartsq"
    )
    assert "sgroups" in smartsq.features
    assert "query_atoms" in smartsq.features
    assert any("QUERYTYPE=SMARTSQ" in line for line in smartsq.table.sgroup_lines)
    assert MarkushStructure.from_v3000(smartsq.to_v3000()) == smartsq


def test_from_mol_does_not_mutate_input():
    mol = Chem.MolFromSmiles("[*:1]c1ccccc1")
    original_map = mol.GetAtomWithIdx(0).GetAtomMapNum()
    structure = MarkushStructure.from_mol(mol)
    assert structure.atoms[0].symbol == "R#"
    assert structure.atoms[0].rgroup_labels == (1,)
    assert mol.GetAtomWithIdx(0).GetAtomMapNum() == original_map
    assert not mol.GetAtomWithIdx(0).HasProp("_MolFileRLabel")


def test_position_variation_parse_and_builder():
    structure = MarkushStructure.from_v3000(PV1)
    bond = structure.table.bond_by_id[7]
    assert bond.is_position_variation
    assert bond.position_variation_endpoints == (1, 5, 6)
    assert bond.attribute("ATTACH") == "ANY"
    assert "position_variation" in structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure

    built = MarkushStructure.from_smiles("CCO").with_position_variation_bond(
        1, [1, 2, 3], attach="ANY"
    )
    assert built.bonds[0].position_variation_endpoints == (1, 2, 3)
    reparsed = MarkushStructure.from_v3000(built.to_v3000())
    assert reparsed.bonds[0].position_variation_endpoints == (1, 2, 3)

    with pytest.raises(ValueError, match="does not exist"):
        built.with_position_variation_bond(99, [1, 2])
    with pytest.raises(ValueError, match="cannot be empty"):
        built.with_position_variation_bond(1, [])
    bad = MarkushStructure.from_v3000(
        PV1.replace("ENDPTS=(3 1 5 6)", "ENDPTS=(3 1 5 99)")
    )
    assert any("position variation" in error for error in bad.validate().errors)


def test_link_node_parse_roundtrip_and_builder():
    structure = MarkushStructure.from_v3000(LINK1)
    assert structure.name == "one linknode"
    assert len(structure.link_nodes) == 1
    assert structure.link_nodes[0] == LinkNode((1, 4, 2, 1, 2, 1, 5))
    assert structure.link_nodes[0].repeat_count == 4
    assert "link_nodes" in structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure

    built = MarkushStructure.from_smiles("CC").with_link_node([1, 4, 2, 1, 2, 1, 5])
    assert built.link_nodes[0].link_index == 1
    with pytest.raises(ValueError):
        LinkNode((1,))


def test_rgroup_definition_generation_and_roundtrip():
    structure = MarkushStructure.from_smiles(
        "[*:1]c1cccc(NC(=O)[*:2])n1",
        rgroups={
            1: ["*C", "*CC", Chem.MolFromSmiles("*c1ccccc1")],
            2: ["*C", "*O"],
        },
        logic={1: RLogic(if_then=1, rest_h=True, occurrence="1-3")},
        name="amide_markush",
    )
    assert structure.name == "amide_markush"
    assert set(structure.rgroups) == {1, 2}
    assert [atom.rgroup_labels for atom in structure.atoms if atom.symbol == "R#"] == [
        (1,),
        (2,),
    ]
    assert {"r_groups", "r_group_definitions", "attachment_points", "r_logic"} <= set(
        structure.features
    )
    assert structure.rgroups[1].logic == RLogic(1, True, "1-3")
    assert [len(definition.members) for definition in structure.rgroup_definitions] == [
        3,
        2,
    ]
    assert all(
        member.attachment_points
        for definition in structure.rgroup_definitions
        for member in definition.members
    )
    report = structure.validate()
    assert report.valid
    assert report.warnings == ()

    text = structure.to_v3000()
    assert "M  V30 BEGIN RGROUP 1" in text
    assert "M  V30 RLOGIC 1 1 1-3" in text
    assert "ATTCHPT=1" in text
    assert "M  V30 END RGROUP" in text
    reparsed = MarkushStructure.from_v3000(text)
    assert reparsed == structure
    assert reparsed.rgroups[1].logic == RLogic(1, True, "1-3")


def test_rgroup_helpers_and_with_rgroup():
    member = RGroupMember.from_smiles("*C")
    assert len(member.atoms) == 1
    assert member.atoms[0].symbol == "C"
    assert member.atoms[0].attribute("ATTCHPT") == "1"
    with pytest.raises(ValueError, match="exactly one dummy"):
        RGroupMember.from_smiles("CC")
    with pytest.raises(ValueError, match="exactly one dummy"):
        RGroupMember.from_smiles("*C.*O")

    structure = MarkushStructure.from_smiles("[*:1]c1ccccc1")
    assert structure.validate().valid
    assert "r_groups" in structure.features
    assert any("without definitions" in item for item in structure.validate().warnings)

    updated = structure.with_rgroup(1, ["*C", "*O"])
    assert isinstance(updated.rgroups[1], RGroupDefinition)
    assert updated.validate().valid
    updated = updated.with_rgroup(1, ["*N"])
    assert len(updated.rgroups[1].members) == 1
    assert updated.atoms[0].rgroup_labels == (1,)


def test_validation_report_and_limits():
    broken_counts = validate_v3000(PV1.replace("COUNTS 9 8", "COUNTS 10 8"))
    assert not broken_counts.valid
    assert any("COUNTS declares" in error for error in broken_counts.errors)

    missing_endpoint = validate_v3000(
        PV1.replace("M  V30 8 1 8 9", "M  V30 8 1 8 99")
    )
    assert not missing_endpoint.valid
    assert any("missing atom 99" in error for error in missing_endpoint.errors)

    missing_counts = validate_v3000("not a molfile")
    assert not missing_counts.valid
    assert "counts line" in missing_counts.errors[0]

    with pytest.raises(V3000ParseError):
        MarkushStructure.from_v3000(PV1, max_atoms=3)


def test_v3000_continuation_lines_are_joined():
    text = """cont
  chem

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 1 0 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 DAT 0 ATOMS=(1 1) QUERYTYPE=SMARTSQ QUERYOP== -
M  V30 FIELDDATA="[#6&A]"
M  V30 END SGROUP
M  V30 END CTAB
M  END"""
    structure = MarkushStructure.from_v3000(text)
    assert len(structure.table.sgroup_lines) == 1
    assert "FIELDDATA=" in structure.table.sgroup_lines[0]
    assert "query_atoms" in structure.features
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure


def test_input_validation_errors():
    with pytest.raises(TypeError):
        MarkushStructure.from_mol("CCO")
    with pytest.raises(ValueError):
        MarkushStructure.from_smiles("not_a_smiles")
    with pytest.raises(TypeError):
        RGroupMember.from_mol("CC")
    with pytest.raises(TypeError):
        MarkushStructure.from_smiles("[*:1]c1ccccc1").with_rgroup(1, "*C")
    with pytest.raises(ValueError, match="does not exist"):
        MarkushStructure.from_smiles("[*:1]c1ccccc1").with_position_variation_bond(
            99, [1]
        )
