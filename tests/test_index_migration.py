import pytest
from sqlalchemy import create_engine, event, text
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


def test_validate_and_ensure_index_up_to_date():
    class Base(DeclarativeBase):
        pass

    @enable_chem_search()
    class Compound(Base):
        __tablename__ = "validate_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(Compound(id=1, molecule="CCO"))
        session.commit()
        assert Compound.validate_index(session.connection()) == []
        assert Compound.ensure_index(session.connection()) is False
    engine.dispose()


def test_ensure_index_repairs_missing_index_and_trigger():
    class Base(DeclarativeBase):
        pass

    @enable_chem_search()
    class RepairCompound(Base):
        __tablename__ = "repair_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    engine = make_engine()
    Base.metadata.create_all(engine)
    with engine.begin() as conn:
        conn.execute(text('DROP TRIGGER "trg_insert_repair_compound"'))
        conn.execute(text('DROP TABLE "sim_idx_repair_compound"'))
    with engine.begin() as conn:
        issues = RepairCompound.validate_index(conn)
        assert any(
            "trigger" in issue and "does not exist" in issue for issue in issues
        )
        assert any(
            "similarity index" in issue and "does not exist" in issue
            for issue in issues
        )
        assert RepairCompound.ensure_index(conn) is True
        assert RepairCompound.validate_index(conn) == []
    with Session(engine) as session:
        session.add(RepairCompound(id=1, molecule="CCO"))
        session.commit()
        assert [
            row.id
            for row in session.scalars(
                RepairCompound.similar_to("CCO", 1.0).order_by_similarity()
            )
        ] == [1]
    engine.dispose()


def test_ensure_index_migrates_changed_configuration():
    class BaseV1(DeclarativeBase):
        pass

    @enable_chem_search(fp_bits=128, fp_radius=2, fp_type="morgan")
    class V1(BaseV1):
        __tablename__ = "migration_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    engine = make_engine()
    BaseV1.metadata.create_all(engine)
    with Session(engine) as session:
        session.add(V1(id=1, molecule="CCO"))
        session.commit()

    class BaseV2(DeclarativeBase):
        pass

    @enable_chem_search(fp_bits=64, fp_radius=3, fp_type="feat_morgan")
    class V2(BaseV2):
        __tablename__ = "migration_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    with engine.begin() as conn:
        issues = V2.validate_index(conn)
        assert any(
            "bits(128)" in issue and "bits(64)" in issue for issue in issues
        )
        assert any("does not match configured index" in issue for issue in issues)
        assert V2.ensure_index(conn) is True
        assert V2.validate_index(conn) == []
        table_sql = conn.execute(
            text(
                "SELECT sql FROM sqlite_master WHERE type='table' "
                "AND name='sim_idx_migration_compound'"
            )
        ).scalar_one()
        assert "bits(64)" in table_sql
        trigger_sql = conn.execute(
            text(
                "SELECT sql FROM sqlite_master WHERE type='trigger' "
                "AND name='trg_insert_migration_compound'"
            )
        ).scalar_one()
        assert "mol_feat_morgan_bfp" in trigger_sql
        assert "3, 64" in trigger_sql
    with Session(engine) as session:
        session.add(V2(id=2, molecule="CCN"))
        session.commit()
        assert [
            row.id
            for row in session.scalars(
                V2.similar_to("CCN", 1.0).order_by_similarity()
            )
        ] == [2]

    class BaseV2Dice(DeclarativeBase):
        pass

    @enable_chem_search(
        fp_bits=64, fp_radius=3, fp_type="feat_morgan", metric="dice"
    )
    class V2Dice(BaseV2Dice):
        __tablename__ = "migration_compound"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    with engine.connect() as conn:
        # Metric changes are query-time only and need no index rebuild.
        assert V2Dice.validate_index(conn) == []
    engine.dispose()


def test_validate_and_ensure_missing_source_table():
    class Base(DeclarativeBase):
        pass

    @enable_chem_search()
    class Missing(Base):
        __tablename__ = "missing_index_table"
        id: Mapped[int] = mapped_column(primary_key=True)
        molecule: Mapped[Mol] = mapped_column(Mol)

    engine = make_engine()
    with engine.begin() as conn:
        assert Missing.validate_index(conn) == [
            "source table 'missing_index_table' does not exist"
        ]
        with pytest.raises(ValueError, match="does not exist"):
            Missing.ensure_index(conn)
    engine.dispose()
