"""Compare the original raw-SQL searches with the composable query helpers.

Pass a gzipped CSV with a ``smiles`` column. Timings are end-to-end ORM
queries (SQL execution plus model loading), taken as the median of alternating
baseline/optimized runs. The same engine and rows are used for both versions.
"""

import argparse
import csv
import gzip
import statistics
import time
from pathlib import Path

from rdkit import Chem
from sqlalchemy import LargeBinary, bindparam, create_engine, event, func, select, text
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm.search import enable_chem_search
from chemicalite_orm.types import Mol


def measure_pair(baseline, optimized, repeat):
    """Warm both paths, then alternate their order to reduce drift."""
    baseline()
    optimized()
    old_times = []
    new_times = []
    old_result = new_result = None
    for run in range(repeat):
        if run % 2:
            order = ("new", "old")
        else:
            order = ("old", "new")
        for name in order:
            start = time.perf_counter()
            result = baseline() if name == "old" else optimized()
            elapsed = (time.perf_counter() - start) * 1000
            if name == "old":
                old_result = result
                old_times.append(elapsed)
            else:
                new_result = result
                new_times.append(elapsed)
    return old_result, statistics.median(old_times), new_result, statistics.median(new_times)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="gzipped CSV containing a smiles column")
    parser.add_argument("--limit", type=int, default=5000)
    parser.add_argument("--repeat", type=int, default=5)
    args = parser.parse_args()

    rows = []
    target_mols = []
    with gzip.open(args.csv, "rt", encoding="utf-8") as handle:
        for line in csv.DictReader(handle):
            smiles = line["smiles"]
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                rows.append(smiles)
                target_mols.append(mol)
            if len(rows) >= args.limit:
                break
    print(f"molecules: {len(rows)}; repeat: {args.repeat}; RDKit: {Chem.rdBase.rdkitVersion}")

    engine = create_engine("sqlite:///:memory:")

    @event.listens_for(engine, "connect")
    def load_chemicalite(dbapi_conn, record):
        dbapi_conn.enable_load_extension(True)
        dbapi_conn.load_extension("chemicalite")
        dbapi_conn.enable_load_extension(False)

    class Base(DeclarativeBase):
        pass

    @enable_chem_search()
    class Compound(Base):
        __tablename__ = "compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        smiles: Mapped[str]
        molecule: Mapped[Mol] = mapped_column(Mol)

    Base.metadata.create_all(engine)
    start = time.perf_counter()
    with engine.begin() as conn:
        conn.execute(
            text(
                "INSERT INTO compound (id, smiles, molecule) "
                "VALUES (:id, :smiles, mol_from_smiles(:smiles))"
            ),
            [{"id": index, "smiles": smiles} for index, smiles in enumerate(rows, 1)],
        )
    print(f"load: {(time.perf_counter() - start) * 1000:.0f} ms")

    # These are the exact raw-SQL predicates the helpers used before this
    # change. They are the baseline, not a hand-written slower alternative.
    old_sub = text("""
        compound.id IN (
            SELECT src.id FROM str_idx_compound AS idx
            JOIN compound AS src ON src.id = idx.id
            WHERE idx.fp MATCH rdtree_subset(
                mol_pattern_bfp(mol_from_smiles(:querymol), 2048))
            AND mol_is_substruct(src.molecule, mol_from_smiles(:querymol))
        )
    """)
    old_sim = text("""
        compound.id IN (
            SELECT src.id FROM sim_idx_compound AS idx
            JOIN compound AS src ON src.id = idx.id
            WHERE idx.fp MATCH rdtree_tanimoto(
                mol_morgan_bfp(mol_from_smiles(:querymol), 2, 2048), :threshold)
            AND bfp_tanimoto(idx.fp,
                mol_morgan_bfp(mol_from_smiles(:querymol), 2, 2048)) >= :threshold
        )
    """)

    with Session(engine) as session:
        print("\nSubstructure (all matches, ordered by id)")
        for query in ["c1ccccc1", "C(=O)O", "CCN", "O", "C1CCNCC1", "c1ccncc1"]:
            old_stmt = select(Compound).where(old_sub.bindparams(querymol=query))
            new_stmt = Compound.has_substructure(query).order_by(Compound.id)
            old, old_ms, new, new_ms = measure_pair(
                lambda: session.scalars(old_stmt).all(),
                lambda: session.scalars(new_stmt).all(),
                args.repeat,
            )
            assert [row.id for row in old] == [row.id for row in new], query
            print(
                f"SUB {query!r:12} n={len(new):4} baseline={old_ms:8.2f} ms "
                f"optimized={new_ms:8.2f} ms speedup={old_ms / new_ms:5.2f}x"
            )

        print("\nGeneric substructure (all matches, ordered by id)")
        no_degree = Chem.AdjustQueryParameters()
        no_degree.adjustDegree = False
        generic_queries = [
            ("amide default", "*c1cccc(NC(=O)*)n1", True),
            ("amide no degree", "*c1cccc(NC(=O)*)n1", no_degree),
            ("methoxy", "COC", True),
            ("ethanol", "CCO", True),
        ]
        for label, query, adjust in generic_queries:
            mol = Chem.MolFromSmiles(query)
            parameters = (
                Chem.AdjustQueryParameters() if adjust is True else adjust
            )
            adjusted = Chem.AdjustQueryProperties(
                Chem.Mol(mol), parameters
            )
            new_stmt = (
                Compound.has_substructure(query, adjust=adjust)
                .order_by(Compound.id)
            )
            query_blob = bindparam(
                "_benchmark_generic_query",
                value=adjusted.ToBinary(),
                type_=LargeBinary,
                unique=True,
            )
            old_stmt = (
                select(Compound)
                .where(
                    func.mol_is_substruct(
                        Compound.molecule,
                        func.mol_from_binary_mol(query_blob),
                    )
                )
                .order_by(Compound.id)
            )
            old, old_ms, new, new_ms = measure_pair(
                lambda: session.scalars(old_stmt).all(),
                lambda: session.scalars(new_stmt).all(),
                args.repeat,
            )
            assert [row.id for row in old] == [row.id for row in new], label
            expected = [
                index
                for index, target in enumerate(target_mols, 1)
                if target.HasSubstructMatch(adjusted)
            ]
            assert [row.id for row in new] == expected, label
            print(
                f"GEN {label:18} n={len(new):4} full_scan={old_ms:8.2f} ms "
                f"api={new_ms:8.2f} ms speedup={old_ms / new_ms:5.2f}x"
            )

        queries = [
            ("ethanol", "CCO", 0.2),
            ("benzene", "c1ccccc1", 0.3),
            ("aspirin", "CC(=O)Oc1ccccc1C(=O)O", 0.2),
            ("diethylamine", "CCN(CC)CC", 0.3),
            ("piperidine", "C1CCNCC1", 0.2),
        ]
        for index in [0, len(rows) // 4, len(rows) // 2, 3 * len(rows) // 4, len(rows) - 1]:
            queries.append((f"dataset[{index}]", rows[index], 0.2))

        print("\nSimilarity (all matches, ordered by id)")
        ranked = []
        for label, query, threshold in queries:
            old_stmt = select(Compound).where(
                old_sim.bindparams(querymol=query, threshold=threshold)
            )
            new_stmt = Compound.similar_to(query, threshold).order_by(Compound.id)
            old, old_ms, new, new_ms = measure_pair(
                lambda: session.scalars(old_stmt).all(),
                lambda: session.scalars(new_stmt).all(),
                args.repeat,
            )
            assert [row.id for row in old] == [row.id for row in new], (label, threshold)
            print(
                f"SIM {label:18} t={threshold:.1f} n={len(new):4} "
                f"baseline={old_ms:8.2f} ms optimized={new_ms:8.2f} ms "
                f"speedup={old_ms / new_ms:5.2f}x"
            )

            # Baseline ranking recomputes fingerprints from source molecules;
            # the new query orders the indexed candidates by the same exact
            # score and returns only the top 10.
            old_rank_stmt = (
                select(Compound)
                .where(old_sim.bindparams(querymol=query, threshold=threshold))
                .order_by(
                    func.bfp_tanimoto(
                        func.mol_morgan_bfp(Compound.molecule, 2, 2048),
                        func.mol_morgan_bfp(
                            func.mol_from_smiles(query), 2, 2048
                        ),
                    ).desc(),
                    Compound.id.asc(),
                )
                .limit(10)
            )
            new_rank_stmt = (
                Compound.similar_to(query, threshold)
                .order_by_similarity()
                .limit(10)
            )
            old_rank, old_rank_ms, new_rank, new_rank_ms = measure_pair(
                lambda: session.scalars(old_rank_stmt).all(),
                lambda: session.scalars(new_rank_stmt).all(),
                args.repeat,
            )
            assert [row.id for row in old_rank] == [row.id for row in new_rank], (
                label,
                threshold,
            )
            ranked.append(old_rank_ms / new_rank_ms)
            print(
                f"    top10 baseline={old_rank_ms:8.2f} ms "
                f"optimized={new_rank_ms:8.2f} ms speedup={old_rank_ms / new_rank_ms:5.2f}x"
            )
        print(f"\nTop-10 median speedup: {statistics.median(ranked):.2f}x")


if __name__ == "__main__":
    main()
