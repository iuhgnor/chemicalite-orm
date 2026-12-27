from pathlib import Path

import pytest
from rdkit import Chem

from chemicalite_orm.markush import (
    MarkushStructure,
    SGroup,
    StereoCollection,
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


def test_markush_atom_charge_and_isotope_accessors():
    structure = MarkushStructure.from_smiles("[13CH3:7][NH3+]")
    atom0, atom1 = structure.atoms
    assert atom0.isotope == 13
    assert atom0.charge == 0
    assert atom1.charge == 1
    assert atom0.aamap == 7
    assert atom0.attributes_dict.get("MASS") == "13"
