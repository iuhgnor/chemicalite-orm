import pytest
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from sqlalchemy import create_engine, event, select, text
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search
from chemicalite_orm.search import (
    _query_bfp,
    _rdkit_query_fingerprint,
)


def make_engine():
    engine = create_engine("sqlite:///:memory:")

    @event.listens_for(engine, "connect")
    def load_chemicalite(dbapi_conn, connection_record):
        dbapi_conn.enable_load_extension(True)
        dbapi_conn.load_extension("chemicalite")
        dbapi_conn.enable_load_extension(False)

    return engine


def _morgan(smiles):
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=2048
    ).GetFingerprint(Chem.MolFromSmiles(smiles))


def test_dice_metric_returns_exact_scores_in_sql():
    class Base(DeclarativeBase):
        pass

    @enable_chem_search(metric="dice")
    class DiceCompound(Base):
        __tablename__ = "dice_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        name: Mapped[str]
        molecule: Mapped[Mol] = mapped_column(Mol)

    engine = make_engine()
    Base.metadata.create_all(engine)
    rows = [
        (1, "ethanol", "CCO"),
        (2, "ether", "CCOC"),
        (3, "benzene", "c1ccccc1"),
        (4, "phenol", "Oc1ccccc1"),
    ]
    with Session(engine) as session:
        session.add_all(
            [DiceCompound(id=i, name=n, molecule=s) for i, n, s in rows]
        )
        session.commit()

        query_fp = _morgan("CCO")
        expected = {
            name: DataStructs.DiceSimilarity(query_fp, _morgan(smiles))
            for _, name, smiles in rows
        }
        result = session.execute(
            DiceCompound.similar_to("CCO", 0.2)
            .with_similarity_score()
            .order_by_similarity()
        ).all()
        assert [(row[0].name, row[1]) for row in result] == [
            (name, expected[name])
            for name in ("ethanol", "ether")
        ]
        stmt = DiceCompound.similar_to("CCO", 0.2).with_similarity_score()
        sql = str(stmt.compile(dialect=engine.dialect))
        assert "bfp_dice" in sql
        assert "rdtree_tanimoto" not in sql

        # Dice has no rdtree prefilter, but threshold zero still returns all rows.
        all_rows = session.execute(
            DiceCompound.similar_to("CCO", 0.0)
            .with_similarity_score(label="score")
            .order_by_similarity()
        ).all()
        expected_order = sorted(
            [(i, expected[name]) for i, name, _ in rows],
            key=lambda item: (-item[1], item[0]),
        )
        assert [row[0].id for row in all_rows] == [i for i, _ in expected_order]
        assert [row.score for row in all_rows] == pytest.approx(
            [score for _, score in expected_order]
        )
    engine.dispose()


def test_score_selection_rejects_substructure_queries():
    class Base(DeclarativeBase):
        pass

    @enable_chem_search()
    class Compound(Base):
        __tablename__ = "score_reject_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    with pytest.raises(AttributeError, match="similar_to"):
        Compound.has_substructure("CCO").with_similarity_score()


@pytest.mark.parametrize(
    ("fp_type", "bits", "radius"),
    [
        ("morgan", 2048, 2),
        ("feat_morgan", 128, 2),
        ("layered", 128, 2),
        ("atom_pairs", 128, 2),
        ("topological_torsion", 128, 2),
        ("maccs", 168, 2),
    ],
)
def test_fingerprint_types_match_rdkit_and_index(fp_type, bits, radius):
    class Base(DeclarativeBase):
        pass

    @enable_chem_search(fp_bits=bits, fp_radius=radius, fp_type=fp_type)
    class Item(Base):
        __tablename__ = f"fingerprint_{fp_type}"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    target = "CC(=O)Oc1ccccc1C(=O)O"
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add_all([Item(id=1, molecule=target), Item(id=2, molecule="CCO")])
        session.commit()
        stored = session.execute(
            text(f"SELECT fp FROM sim_idx_fingerprint_{fp_type} WHERE id = 1")
        ).scalar_one()
        expected = _query_bfp(
            _rdkit_query_fingerprint(
                Chem.MolFromSmiles(target), fp_type, bits, radius
            ),
            bits,
        )
        assert bytes(stored) == expected
        assert [
            row.id
            for row in session.scalars(
                Item.similar_to(target, 1.0).order_by_similarity()
            )
        ] == [1]
        assert Item._chem_search_config["fp_type"] == fp_type
    engine.dispose()


def test_similarity_configuration_validation():
    with pytest.raises(ValueError, match="fp_type"):
        enable_chem_search(fp_type="unknown")
    with pytest.raises(ValueError, match="metric"):
        enable_chem_search(metric="cosine")
    with pytest.raises(ValueError, match="168"):
        enable_chem_search(fp_type="maccs")
