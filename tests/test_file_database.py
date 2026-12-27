import pytest
from sqlalchemy import create_engine, event, select
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column

from chemicalite_orm import Mol, enable_chem_search
from chemicalite_orm.types import Mol as MolType


def make_engine(path):
    engine = create_engine(f"sqlite:///{path}")

    @event.listens_for(engine, "connect")
    def load_chemicalite(dbapi_conn, connection_record):
        dbapi_conn.enable_load_extension(True)
        dbapi_conn.load_extension("chemicalite")
        dbapi_conn.enable_load_extension(False)

    return engine


class Base(DeclarativeBase):
    pass


@enable_chem_search(fp_bits=128, fp_radius=2)
class FileCompound(Base):
    __tablename__ = "file_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[MolType] = mapped_column(Mol)


def test_file_database_persists_indexes_and_reconnects(tmp_path):
    path = tmp_path / "chemicalite.sqlite"
    engine = make_engine(path)
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add_all(
            [
                FileCompound(id=1, name="ethanol", molecule="CCO"),
                FileCompound(id=2, name="benzene", molecule="c1ccccc1"),
            ]
        )
        session.commit()
        assert FileCompound.validate_index(session.connection()) == []
    engine.dispose()

    reopened = make_engine(path)
    with Session(reopened) as session:
        assert FileCompound.validate_index(session.connection()) == []
        assert FileCompound.ensure_index(session.connection()) is False
        row = session.get(FileCompound, 1)
        assert row.name == "ethanol"
        assert row.molecule is not None
        assert sorted(
            item.name
            for item in session.scalars(
                FileCompound.has_substructure("c1ccccc1").order_by(FileCompound.name)
            )
        ) == ["benzene"]
        assert [
            item.name
            for item in session.scalars(
                FileCompound.similar_to("CCO", 0.9).order_by_similarity()
            )
        ] == ["ethanol"]
        assert [
            item.name
            for item in session.scalars(FileCompound.exact_match("OCC").select())
        ] == ["ethanol"]
        assert [
            item.name
            for item in session.scalars(
                FileCompound.has_superstructure("CCOC").select()
            )
        ] == ["ethanol"]

        FileCompound.bulk_insert(
            session.connection(),
            [{"name": "ether", "molecule": "CCOC"}],
        )
        session.commit()
        assert sorted(
            item.name
            for item in session.scalars(
                FileCompound.has_substructure("COC").order_by(FileCompound.name)
            )
        ) == ["ether"]
    reopened.dispose()

    final = make_engine(path)
    with Session(final) as session:
        assert sorted(
            item.name
            for item in session.scalars(
                FileCompound.has_substructure("CCO").order_by(FileCompound.name)
            )
        ) == ["ethanol", "ether"]
        assert FileCompound.validate_index(session.connection()) == []
    final.dispose()
