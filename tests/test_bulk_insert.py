import pytest
from rdkit import Chem
from sqlalchemy import create_engine, event, select, text
from sqlalchemy.exc import StatementError
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search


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
class BulkCompound(Base):
    __tablename__ = "bulk_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    molecule: Mapped[Mol] = mapped_column(Mol)


def test_bulk_insert_loads_rows_and_rebuilds_indexes():
    engine = make_engine()
    Base.metadata.create_all(engine)
    records = [
        {"molecule": "CCO"},
        {"molecule": Chem.MolFromSmiles("c1ccccc1")},
        {"molecule": "CCOC"},
    ]
    with engine.begin() as conn:
        assert BulkCompound.bulk_insert(conn, []) == 0
        assert BulkCompound.bulk_insert(conn, records) == 3
        assert BulkCompound.validate_index(conn) == []

    with Session(engine) as session:
        assert session.execute(
            text("SELECT COUNT(*) FROM bulk_compound")
        ).scalar() == 3
        assert sorted(
            row.id
            for row in session.scalars(
                BulkCompound.has_substructure("CCO").order_by(BulkCompound.id)
            )
        ) == [1, 3]

        # Triggers are restored after the bulk load.
        session.add(BulkCompound(molecule="CCN"))
        session.commit()
        assert sorted(
            row.id
            for row in session.scalars(
                BulkCompound.has_substructure("CCN").order_by(BulkCompound.id)
            )
        ) == [4]
    engine.dispose()


def test_bulk_insert_failure_rolls_back_and_restores_indexes():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(BulkCompound(molecule="CCO"))
        session.commit()

    with engine.connect() as conn:
        transaction = conn.begin()
        with pytest.raises((StatementError, ValueError, TypeError)):
            BulkCompound.bulk_insert(
                conn,
                [{"molecule": "CCN"}, {"molecule": "not_a_smiles"}],
            )
        assert conn.execute(
            text("SELECT COUNT(*) FROM bulk_compound")
        ).scalar() == 1
        assert BulkCompound.validate_index(conn) == []
        transaction.commit()

    with Session(engine) as session:
        session.add(BulkCompound(molecule="CCN"))
        session.commit()
        assert sorted(
            row.id
            for row in session.scalars(
                BulkCompound.has_substructure("CCO").order_by(BulkCompound.id)
            )
        ) == [1]
        assert sorted(
            row.id
            for row in session.scalars(
                BulkCompound.has_substructure("CCN").order_by(BulkCompound.id)
            )
        ) == [2]
    engine.dispose()
