import pytest
from sqlalchemy import create_engine, event, func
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
class Compound(Base):
    __tablename__ = "chain_compound"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str]
    molecule: Mapped[Mol] = mapped_column(Mol)


class Annotation(Base):
    __tablename__ = "chain_annotation"
    id: Mapped[int] = mapped_column(primary_key=True)
    compound_id: Mapped[int]
    label: Mapped[str]


@pytest.fixture()
def session():
    engine = make_engine()
    Base.metadata.create_all(engine)
    with Session(engine) as s:
        s.add_all(
            [
                Compound(id=1, name="ethanol", molecule="CCO"),
                Compound(id=2, name="ether", molecule="CCOC"),
                Compound(id=3, name="benzene", molecule="c1ccccc1"),
                Compound(id=4, name="phenol", molecule="Oc1ccccc1"),
            ]
        )
        s.add_all(
            [
                Annotation(id=1, compound_id=3, label="ring"),
                Annotation(id=2, compound_id=3, label="aromatic"),
                Annotation(id=3, compound_id=4, label="ring"),
            ]
        )
        s.commit()
        yield s
    engine.dispose()


def test_filter_by_on_conditions(session):
    rows = session.scalars(
        Compound.has_substructure("c1ccccc1").filter_by(name="phenol")
    ).all()
    assert [row.name for row in rows] == ["phenol"]

    rows = session.scalars(
        Compound.similar_to("CCO", 0.2).filter_by(name="ethanol")
    ).all()
    assert [row.name for row in rows] == ["ethanol"]


def test_with_entities_and_with_only_columns(session):
    names = session.scalars(
        Compound.has_substructure("CCO").with_entities(Compound.name)
    ).all()
    assert sorted(names) == ["ethanol", "ether"]

    names = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .with_only_columns(Compound.name)
        .order_by(Compound.name)
    ).all()
    assert names == ["ethanol", "ether"]


def test_join_group_by_and_having(session):
    rows = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .join(Annotation, Annotation.compound_id == Compound.id)
        .group_by(Compound.id)
        .having(func.count(Annotation.id) >= 2)
    ).all()
    assert [row.name for row in rows] == ["benzene"]

    rows = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .outerjoin(Annotation, Annotation.compound_id == Compound.id)
        .order_by(Compound.name, Annotation.id)
    ).all()
    assert [row.name for row in rows] == ["benzene", "benzene", "phenol"]


def test_distinct(session):
    rows = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .join(Annotation, Annotation.compound_id == Compound.id)
        .distinct()
        .order_by(Compound.name)
    ).all()
    assert [row.name for row in rows] == ["benzene", "phenol"]


def test_count(session):
    assert session.scalar(Compound.has_substructure("c1ccccc1").count()) == 2
    assert session.scalar(Compound.similar_to("CCO", 0.2).count()) == 2
    assert (
        session.scalar(
            Compound.has_substructure("c1ccccc1")
            .order_by(Compound.name)
            .limit(1)
            .count()
        )
        == 1
    )
    assert (
        session.scalar(
            Compound.has_substructure("c1ccccc1")
            .join(Annotation, Annotation.compound_id == Compound.id)
            .distinct()
            .count()
        )
        == 2
    )
