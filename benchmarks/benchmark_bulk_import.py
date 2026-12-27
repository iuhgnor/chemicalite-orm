"""Compare ORM inserts with Compound.bulk_insert for bulk loading.

Both paths load the same synthetic records built by cycling the bundled
SMILES_SAMPLE, create the rdtree indexes, and assert the same indexed row
counts. Timings exclude table creation and include model/index maintenance.
"""

import argparse
import statistics
import time

from rdkit import Chem
from sqlalchemy import create_engine, event, text
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search
from chemicalite_orm.types import Mol as MolType
from chemicalite_orm.molecules import SMILES_SAMPLE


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
    __tablename__ = "bulk_benchmark_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[MolType] = mapped_column(MolType)


def build_records(count):
    records = []
    while len(records) < count:
        for smiles in SMILES_SAMPLE:
            if len(records) >= count:
                break
            records.append({"molecule": smiles})
    return records


def check_index_counts(engine, expected):
    with Session(engine) as session:
        source = session.execute(
            text("SELECT COUNT(*) FROM bulk_benchmark_compound")
        ).scalar_one()
        pattern = session.execute(
            text("SELECT COUNT(*) FROM str_idx_bulk_benchmark_compound")
        ).scalar_one()
        similarity = session.execute(
            text("SELECT COUNT(*) FROM sim_idx_bulk_benchmark_compound")
        ).scalar_one()
    assert (source, pattern, similarity) == (expected, expected, expected)


def run_orm(records):
    engine = make_engine()
    Base.metadata.create_all(engine)
    start = time.perf_counter()
    with Session(engine) as session:
        session.add_all([Compound(molecule=row["molecule"]) for row in records])
        session.commit()
    elapsed = (time.perf_counter() - start) * 1000
    check_index_counts(engine, len(records))
    engine.dispose()
    return elapsed


def run_bulk(records):
    engine = make_engine()
    Base.metadata.create_all(engine)
    start = time.perf_counter()
    with engine.begin() as connection:
        Compound.bulk_insert(connection, records)
    elapsed = (time.perf_counter() - start) * 1000
    check_index_counts(engine, len(records))
    engine.dispose()
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=2000)
    parser.add_argument("--repeat", type=int, default=3)
    args = parser.parse_args()

    records = build_records(args.count)
    print(
        f"molecules: {len(records)}; repeat: {args.repeat}; "
        f"RDKit: {Chem.rdBase.rdkitVersion}"
    )
    orm_times = []
    bulk_times = []
    for run in range(args.repeat):
        if run % 2:
            bulk_times.append(run_bulk(records))
            orm_times.append(run_orm(records))
        else:
            orm_times.append(run_orm(records))
            bulk_times.append(run_bulk(records))

    orm_median = statistics.median(orm_times)
    bulk_median = statistics.median(bulk_times)
    print(f"ORM add_all median: {orm_median:.1f} ms")
    print(f"bulk_insert median: {bulk_median:.1f} ms")
    print(f"speedup: {orm_median / bulk_median:.2f}x")


if __name__ == "__main__":
    main()
