from pathlib import Path

import pytest
from rdkit import Chem

from chemicalite_orm.markush import (
    MarkushStructure,
    SGroup,
    StereoCollection,
    V3000GenerationError,
    validate_v3000,
)

DATA = Path(__file__).parent / "data" / "rdkit"


def rdkit_fixture_v3000(filename):
    path = DATA / filename
    if path.suffix == ".sdf":
        supplier = Chem.SDMolSupplier(str(path), sanitize=False)
        mol = next(item for item in supplier if item is not None)
    else:
        mol = Chem.MolFromMolBlock(path.read_text(), sanitize=False)
    assert mol is not None
    return Chem.MolToMolBlock(mol, forceV3000=True)


def test_atom_list_fixture_accessors_and_roundtrip():
    text = rdkit_fixture_v3000("list-query.mol")
    structure = MarkushStructure.from_v3000(text)
    atom = structure.atoms[-1]
    assert atom.symbol == "[C,N,P]"
    assert atom.atom_list == ("C", "N", "P")
    assert atom.not_atom_list == ()
    assert atom.is_query_atom
    assert {"query_atoms", "atom_lists"} <= structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure
    assert Chem.MolFromMolBlock(structure.to_v3000(), sanitize=False) is not None


def test_not_list_fixture_accessors_and_roundtrip():
    text = rdkit_fixture_v3000("not-list-query.mol")
    structure = MarkushStructure.from_v3000(text)
    atom = structure.atoms[-1]
    assert atom.not_atom_list == ("N", "O")
    assert atom.atom_list == ()
    assert atom.is_query_atom
    assert {"query_atoms", "atom_lists"} <= structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure
    assert Chem.MolFromMolBlock(structure.to_v3000(), sanitize=False) is not None


def test_bond_query_fixture_accessors_and_roundtrip():
    text = rdkit_fixture_v3000("bond-query.mol")
    structure = MarkushStructure.from_v3000(text)
    query_bond = structure.table.bond_by_id[2]
    assert query_bond.kind == 5
    assert query_bond.is_query_bond
    assert not query_bond.is_any_bond
    assert "query_bonds" in structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure
    assert Chem.MolFromMolBlock(structure.to_v3000(), sanitize=False) is not None


def test_generic_query_atom_fixture():
    structure = MarkushStructure.from_v3000(
        (DATA / "query_Q.v3k.mol").read_text()
    )
    atom = structure.atoms[-1]
    assert atom.symbol == "Q"
    assert atom.generic_symbol == "Q"
    assert atom.atom_list == ()
    assert atom.is_query_atom
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure


def test_enhanced_stereo_collections_accessors_and_roundtrip():
    text = rdkit_fixture_v3000("mol_with_enhanced_stereo_2_And_groups.sdf")
    structure = MarkushStructure.from_v3000(text)
    assert isinstance(structure.collections[0], StereoCollection)
    by_kind = {collection.kind: collection for collection in structure.collections}
    assert set(by_kind) == {"MDLV30/STERAC1", "MDLV30/STERAC2"}
    assert by_kind["MDLV30/STERAC1"].atoms == (5, 8)
    assert by_kind["MDLV30/STERAC2"].atoms == (17, 21)
    assert "enhanced_stereo" in structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure

    broken = structure.to_v3000().replace("ATOMS=(2 5 8)", "ATOMS=(2 5 99)")
    report = validate_v3000(broken)
    assert not report.valid
    assert any("COLLECTION" in error and "99" in error for error in report.errors)


def test_sgroup_accessors_and_roundtrip():
    structure = MarkushStructure.from_mol(
        Chem.MolFromSmarts("[#6;A]1ccccc1"), name="smartsq"
    )
    assert len(structure.sgroups) == 1
    sgroup = structure.sgroups[0]
    assert isinstance(sgroup, SGroup)
    assert sgroup.index == 1
    assert sgroup.sgroup_type == "DAT"
    assert sgroup.atoms == (1,)
    assert sgroup.query_type == "SMARTSQ"
    assert sgroup.attribute("QUERYOP") == "="
    assert "sgroups" in structure.features
    assert structure.validate().valid
    assert MarkushStructure.from_v3000(structure.to_v3000()) == structure

    broken = structure.to_v3000().replace("ATOMS=(1 1)", "ATOMS=(1 99)")
    report = validate_v3000(broken)
    assert not report.valid
    assert any("SGROUP" in error and "99" in error for error in report.errors)


def test_sgroup_and_collection_editing():
    structure = MarkushStructure.from_smiles("CCO")
    sgroup = SGroup(
        index=1,
        sgroup_type="DAT",
        atoms=(1,),
        attributes=(
            ("QUERYTYPE", "SMARTSQ"),
            ("QUERYOP", "="),
            ("FIELDDATA", '"[#6&A]"'),
        ),
    )
    updated = structure.with_sgroup(sgroup)
    assert updated.sgroups[0].query_type == "SMARTSQ"
    assert updated.table.sgroup_count == 1
    assert validate_v3000(updated.to_v3000()).valid
    assert MarkushStructure.from_v3000(updated.to_v3000()) == updated

    removed = updated.without_sgroup(1)
    assert removed.sgroups == ()
    assert "sgroups" not in removed.features
    with pytest.raises(ValueError, match="does not exist"):
        removed.without_sgroup(1)
    with pytest.raises(TypeError):
        structure.with_sgroup("bad")
    with pytest.raises(Exception):
        structure.with_sgroup(
            SGroup(index=1, sgroup_type="DAT", atoms=(99,))
        )

    collection = StereoCollection(kind="MDLV30/STEABS", atoms=(1,))
    with_collection = structure.with_collection(collection)
    assert with_collection.collections[0].kind == "MDLV30/STEABS"
    assert with_collection.collections[0].atoms == (1,)
    assert "enhanced_stereo" in with_collection.features
    assert MarkushStructure.from_v3000(
        with_collection.to_v3000()
    ) == with_collection
    without = with_collection.without_collection("MDLV30/STEABS")
    assert without.collections == ()
    with pytest.raises(ValueError, match="does not exist"):
        without.without_collection("MDLV30/STEABS")
    with pytest.raises(TypeError):
        structure.with_collection("bad")
    with pytest.raises(Exception):
        structure.with_collection(
            StereoCollection(kind="MDLV30/STEABS", atoms=(99,))
        )


def test_sgroup_editing_preserves_attributes_and_wraps_long_lines():
    structure = MarkushStructure.from_smiles("CCO")
    long_label = '"' + "A" * 120 + '"'
    sgroup = SGroup(
        index=1,
        sgroup_type="DAT",
        atoms=(1,),
        attributes=(("LABEL", long_label),),
    )
    updated = structure.with_sgroup(sgroup)
    text = updated.to_v3000()
    v30_lines = [line for line in text.splitlines() if line.startswith("M  V30 ")]
    assert all(len(line) <= 80 for line in v30_lines)
    assert any(line.endswith("-") for line in v30_lines)
    reparsed = MarkushStructure.from_v3000(text)
    assert reparsed == updated
    assert reparsed.sgroups[0].attribute("LABEL") == long_label


def test_markush_atom_charge_and_isotope_accessors():
    structure = MarkushStructure.from_smiles("[13CH3:7][NH3+]")
    atom0, atom1 = structure.atoms
    assert atom0.isotope == 13
    assert atom0.charge == 0
    assert atom1.charge == 1
    assert atom0.aamap == 7
    assert atom0.attributes_dict.get("MASS") == "13"


def test_from_v2000_query_fixtures():
    list_structure = MarkushStructure.from_v2000(
        (DATA / "list-query.mol").read_text()
    )
    assert list_structure.atoms[-1].atom_list == ("C", "N", "P")
    assert {"query_atoms", "atom_lists"} <= list_structure.features
    assert list_structure.validate().valid
    assert MarkushStructure.from_v3000(list_structure.to_v3000()) == list_structure

    not_list = MarkushStructure.from_v2000(
        (DATA / "not-list-query.mol").read_text()
    )
    assert not_list.atoms[-1].not_atom_list == ("N", "O")
    assert "atom_lists" in not_list.features
    assert not_list.validate().valid

    bond_query = MarkushStructure.from_v2000(
        (DATA / "bond-query.mol").read_text()
    )
    assert bond_query.table.bond_by_id[2].is_query_bond
    assert "query_bonds" in bond_query.features
    assert bond_query.validate().valid


def test_to_v2000_roundtrip_and_rejections():
    structure = MarkushStructure.from_v2000(
        (DATA / "list-query.mol").read_text()
    )
    text = structure.to_v2000()
    counts_line = text.splitlines()[3]
    assert "V2000" in counts_line
    assert "V3000" not in counts_line
    reparsed = MarkushStructure.from_v2000(text)
    assert reparsed.atoms[-1].atom_list == ("C", "N", "P")
    assert reparsed.features == structure.features
    assert reparsed.validate().valid

    link = MarkushStructure.from_v3000(
        """one linknode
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
    )
    with pytest.raises(V3000GenerationError, match="LINKNODE"):
        link.to_v2000()

    rgroup = MarkushStructure.from_smiles(
        "[*:1]c1ccccc1", rgroups={1: ["*C"]}
    )
    with pytest.raises(V3000GenerationError, match="RGROUP"):
        rgroup.to_v2000()
