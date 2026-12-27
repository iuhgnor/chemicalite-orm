from rdkit import Chem
from sqlalchemy import create_engine, event, select, text
from sqlalchemy.orm import Session

from chemicalite_orm.functions import (
    mol_from_smiles,
    mol_prop_list,
    mol_replace_substructs,
    mol_to_smiles,
    sdf_writer,
    smi_writer,
)


def make_engine():
    engine = create_engine("sqlite:///:memory:")

    @event.listens_for(engine, "connect")
    def load_chemicalite(dbapi_conn, connection_record):
        dbapi_conn.enable_load_extension(True)
        dbapi_conn.load_extension("chemicalite")
        dbapi_conn.enable_load_extension(False)

    return engine


def test_mol_prop_list_matches_raw_sql():
    engine = make_engine()
    smiles = "CC(=O)Oc1ccccc1C(=O)O"
    with Session(engine) as session:
        props = mol_prop_list(mol_from_smiles(smiles))
        actual = session.scalars(select(props.c.property)).all()
        expected = session.execute(
            text(
                "SELECT property FROM mol_prop_list(mol_from_smiles(:smiles))"
            ),
            {"smiles": smiles},
        ).scalars().all()
        assert actual == expected
        assert "numArom" in actual

        direct = mol_prop_list(Chem.MolFromSmiles(smiles))
        direct_props = session.scalars(select(direct.c.property)).all()
        assert direct_props
        assert all(isinstance(prop, str) for prop in direct_props)
    engine.dispose()


def test_mol_replace_substructs_returns_typed_mol_column():
    engine = make_engine()
    with Session(engine) as session:
        replaced = mol_replace_substructs(
            mol_from_smiles("CCO"),
            mol_from_smiles("C"),
            mol_from_smiles("N"),
        )
        products = session.scalars(
            select(replaced.c.result).order_by(text("1"))
        ).all()
        assert all(isinstance(product, Chem.Mol) for product in products)
        assert sorted(Chem.MolToSmiles(product) for product in products) == [
            "CNO",
            "NCO",
        ]

        direct = mol_replace_substructs(
            Chem.MolFromSmiles("CCO"),
            Chem.MolFromSmiles("C"),
            Chem.MolFromSmiles("N"),
        )
        assert sorted(
            Chem.MolToSmiles(product)
            for product in session.scalars(select(direct.c.result))
        ) == ["CNO", "NCO"]
    engine.dispose()


def test_file_writer_function_wrappers(tmp_path):
    engine = make_engine()
    with Session(engine) as session:
        smi_path = tmp_path / "out.smi"
        sdf_path = tmp_path / "out.sdf"
        assert session.scalar(
            select(smi_writer(mol_from_smiles("CCO"), str(smi_path)))
        ) == 1
        assert session.scalar(
            select(sdf_writer(mol_from_smiles("CCO"), str(sdf_path)))
        ) == 1
        assert smi_path.exists() and smi_path.read_text().strip()
        assert sdf_path.exists() and sdf_path.read_text().strip()
        assert "CCO" in smi_path.read_text()
    engine.dispose()


def test_scalar_function_wrappers_have_docs():
    assert "mol_to_smiles" in mol_to_smiles.__doc__
    assert "Return type" in mol_to_smiles.__doc__
    assert "mol_prop_list" in mol_prop_list.__doc__
    assert "mol_replace_substructs" in mol_replace_substructs.__doc__
