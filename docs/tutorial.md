# ChemicaLite ORM Tutorial

This tutorial walks through using chemicalite-orm from model definition to chemical search and V3000/Markush query structure authoring. For installation and environment setup, see [Installation in the README](../README.md#installation).


## 1. Define a model and load the extension

```python
from rdkit import Chem
from sqlalchemy import Integer, String, create_engine, event, select
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, sessionmaker

from chemicalite_orm.search import enable_chem_search
from chemicalite_orm.types import Mol


engine = create_engine("sqlite:///chemicalite.db")


@event.listens_for(engine, "connect")
def load_chemicalite(dbapi_conn, connection_record):
    dbapi_conn.enable_load_extension(True)
    dbapi_conn.load_extension("chemicalite")


Base = DeclarativeBase()


@enable_chem_search(mol_col="molecule", id_col="id", fp_bits=2048, fp_radius=2)
class Compound(Base):
    __tablename__ = "compound"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    name: Mapped[str] = mapped_column(String, nullable=False)
    smiles: Mapped[str] = mapped_column(String, nullable=False)
    molecule: Mapped[Mol] = mapped_column(Mol, nullable=False)


Base.metadata.create_all(engine)
SessionLocal = sessionmaker(bind=engine)
```

`create_all` creates two `rdtree` fingerprint index tables (`str_idx_compound` and `sim_idx_compound`) and the triggers that maintain them.

## 2. Insert, update and delete

The ORM maintains the indexes automatically:

```python
with SessionLocal() as session:
    session.add(Compound(name="ethanol", smiles="CCO", molecule="CCO"))
    session.add(Compound(name="ether", smiles="CCOC", molecule="CCOC"))
    session.commit()

    c = session.get(Compound, 1)
    c.molecule = Chem.MolFromSmiles("CCN")
    session.commit()

    session.delete(session.get(Compound, 1))
    session.commit()
```

If you bypass the ORM for a bulk import (for example, by executing SQL directly), rebuild the indexes after the import:

```python
with SessionLocal() as session:
    Compound.rebuild_index(session.connection())
    session.commit()
```

## 3. Substructure search

```python
with SessionLocal() as session:
    compounds = session.scalars(
        Compound.has_substructure("c1ccccc1")
        .order_by(Compound.name)
        .limit(10)
    ).all()

mols = [c.molecule for c in compounds[:10]]
Chem.Draw.MolsToGridImage(mols, molsPerRow=5)
```

The query uses the `rdtree_subset` fingerprint index to prefilter candidates, then confirms each candidate exactly with `mol_is_substruct`. This avoids the false positives that pattern fingerprints alone can produce.

The conditions returned by `has_substructure` and `similar_to` work both as `WHERE` expressions and as the starting point for a model query. The original form still works:

```python
stmt = select(Compound).where(Compound.has_substructure("c1ccccc1"))
```

Condition objects support chaining `.where()`, `.order_by()`, `.limit()`, `.offset()` and `.options()`. Use `.select()` to get the full SQLAlchemy `Select`.

### Generic atoms and adjustable query properties

`has_substructure()` also accepts an RDKit `Mol` (including one built with `Chem.MolFromSmarts()` or `Chem.MolFromMolBlock()`) and can adjust query properties before matching:

```python
from rdkit import Chem

# In a SMILES string, "*" is a dummy atom rather than a generic wildcard.
# adjust=True applies RDKit's default AdjustQueryProperties() settings.
query = Chem.MolFromSmiles("*c1cccc(NC(=O)*)n1")
matches = session.scalars(
    Compound.has_substructure(query, adjust=True).order_by(Compound.id)
).all()

# Customize the query: here, do not add the default degree constraints.
params = Chem.AdjustQueryParameters()
params.adjustDegree = False
matches = session.scalars(
    Compound.has_substructure(query, adjust=params).order_by(Compound.id)
).all()
```

- `adjust=None` (the default) preserves the previous, unadjusted matching behavior; `adjust=False` is equivalent.
- `adjust=True` applies RDKit's default `AdjustQueryParameters()`.
- `adjust=Chem.AdjustQueryParameters(...)` applies the configured options, including generic atoms/bonds, degree constraints, and ring constraints. See the [RDKit `AdjustQueryProperties` documentation](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolops.html#rdkit.Chem.rdmolops.AdjustQueryProperties).
- The caller's RDKit molecule is not modified. The query is adjusted and serialized once in Python; its pattern fingerprint is also computed once in Python and sent to SQLite as a bound parameter alongside the binary query used by the exact check.

### Chirality and RDKit match parameters

Pass a `Chem.SubstructMatchParameters` object via `match_params` to apply RDKit's full post-match options, such as chirality. This needs RDKit helper functions registered once on the engine (or connection):

```python
from rdkit import Chem
from chemicalite_orm import register_rdkit_functions

register_rdkit_functions(engine)

params = Chem.SubstructMatchParameters()
params.useChirality = True
rows = session.scalars(
    Compound.has_substructure("C[C@H](O)F", match_params=params)
    .order_by(Compound.name)
).all()
```

The rdtree pattern-fingerprint prefilter still runs in SQL; candidate rows are then verified by an RDKit-backed SQLite function using the supplied parameters. Serialized options include `useChirality`, `useEnhancedStereo`, `specifiedStereoQueryMatchesUnspecified`, `useGenericMatchers`, `useQueryQueryMatches`, `recursionPossible`, `maxMatches`, `maxRecursiveMatches`, `uniquify`, `numThreads`, `aromaticMatchesConjugated`, `atomProperties` and `bondProperties`. Custom `setExtraFinalCheck` callbacks cannot cross the SQLite boundary and are not applied. If the helper functions are not registered, SQLite raises `no such function: chemicalite_rdkit_is_substruct`.

### Superstructure and exact matching

Two additional condition builders return the same chainable query objects:

```python
# Rows whose molecule is a substructure of the query
smaller = session.scalars(
    Compound.has_superstructure("CC(=O)Oc1ccccc1C(=O)O")
    .order_by(Compound.name)
).all()

# Rows canonically identical to the query (equivalent SMILES match)
same = session.scalars(
    Compound.exact_match("OCC").order_by(Compound.name)
).all()
```

Both accept a SMILES string or a concrete RDKit `Chem.Mol` and reject SMARTS/query molecules. They compare each row with `mol_is_superstruct` / `mol_cmp` without an rdtree fingerprint prefilter, so they scan stored molecules; use `has_substructure()` when the pattern-fingerprint index prefilter is desired.

## 4. Similarity search

`similar_to()` accepts either a SMILES string or an RDKit `Chem.Mol`, just like `has_substructure()`.

```python
with SessionLocal() as session:
    compounds = session.scalars(
        Compound.similar_to("CCO", 0.2)
        .where(Compound.name != "unknown")
        .order_by_similarity()
        .limit(10)
    ).all()
```

By default this uses Morgan fingerprints (radius 2, 2048 bits) and Tanimoto similarity. The fingerprint and metric are configured on the model:

```python
@enable_chem_search(
    fp_type="feat_morgan",
    fp_bits=2048,
    fp_radius=2,
    metric="dice",
)
class Compound(Base):
    ...
```

Supported `fp_type` values are `morgan` (default), `feat_morgan`, `layered`, `atom_pairs`, `topological_torsion` and `maccs` (which requires `fp_bits=168`). Supported metrics are `tanimoto` (default) and `dice`. Tanimoto uses `rdtree_tanimoto` for indexed pre-filtering; Dice has no rdtree access method, so it scans the stored similarity fingerprints and applies exact `bfp_dice` scoring. `order_by_similarity()` orders matches in SQL by descending exact score, with ties broken by ascending `id`; a subsequent `limit()` therefore returns the true top N. It is available only on queries produced by `similar_to()`. Without it, `.order_by()` can still be used like any other query.

To return the exact similarity score together with each model row:

```python
rows = session.execute(
    Compound.similar_to("CCO", 0.2)
    .with_similarity_score()
    .order_by_similarity()
).all()
for compound, score in rows:
    print(compound.name, score)
```

`with_similarity_score(label="score")` customizes the result column label. It is available on `similar_to()` queries, including after `.where()` chaining.

The similarity query fingerprint is computed once in Python from the configured fingerprint type and passed to SQLite as a bound parameter, avoiding recomputing fingerprints for every candidate. Ranking reads the fingerprint already stored in the index table.

![Search results](./images/5.png)

## SQL function helpers

`chemicalite_orm.functions` exposes ChemicaLite scalar functions as SQLAlchemy expressions, coercing RDKit `Mol` and fingerprint arguments automatically, and exposes the two virtual-table modules as table-valued helpers:

```python
from chemicalite_orm.functions import (
    mol_from_smiles,
    mol_prop_list,
    mol_replace_substructs,
)

with SessionLocal() as session:
    props = mol_prop_list(mol_from_smiles("CCO"))
    property_names = session.scalars(select(props.c.property)).all()

    replaced = mol_replace_substructs(
        mol_from_smiles("CCO"),
        mol_from_smiles("C"),
        mol_from_smiles("N"),
    )
    products = session.scalars(select(replaced.c.result)).all()
```

`mol_prop_list(...)` yields a `property` text column; `mol_replace_substructs(...)` yields a typed `Mol` `result` column. Scalar wrappers include their return type and a docstring.

## Query chaining helpers

The conditions returned by `has_substructure()` and `similar_to()` also expose common `Select` chaining directly:

- `.join()`, `.outerjoin()`, `.group_by()`, `.having()`, `.distinct()`, `.filter_by()`, `.with_only_columns()` and the `.with_entities()` alias
- `.order_by_similarity()` and `.with_similarity_score()` on `similar_to()` queries
- `.count()`, which returns a `SELECT` producing the row count:

```python
count = session.scalar(
    Compound.similar_to("CCO", 0.2)
    .where(Compound.name != "unknown")
    .count()
)
```

Use `.select()` when you need a SQLAlchemy option that is not wrapped directly.

## Index validation and configuration changes

Decorated models expose two helpers for keeping the rdtree index tables and triggers in sync with the model configuration:

```python
issues = Compound.validate_index(connection)  # [] when consistent
rebuilt = Compound.ensure_index(connection)   # True only if a rebuild was needed
```

`validate_index()` reports missing index tables or triggers, `bits(...)` mismatches, and trigger definitions that do not match the configured fingerprint settings. It does not report `metric` changes because the metric only affects query scoring, not stored fingerprints.

`ensure_index()` validates first and calls `rebuild_index()` only when something is missing or out of date. A typical migration is:

```python
@enable_chem_search(fp_type="feat_morgan", fp_bits=1024, fp_radius=3)
class Compound(Base):
    ...

with engine.begin() as conn:
    Compound.ensure_index(conn)
```

`ensure_index()` raises `ValueError` if the model's source table does not exist yet.

## Bulk import

`Compound.bulk_insert(connection, rows)` loads an iterable of row mappings while maintaining both chemical indexes in one pass:

```python
with engine.begin() as conn:
    inserted = Compound.bulk_insert(
        conn,
        [
            {"molecule": "CCO"},
            {"molecule": Chem.MolFromSmiles("c1ccccc1")},
        ],
    )
```

It drops the maintenance triggers for the insert, then rebuilds both rdtree indexes and recreates the triggers inside a transaction or savepoint. If a row fails (for example an invalid SMILES), previous rows and indexes remain intact. Empty input returns `0`. Rows may contain any model columns accepted by `table.insert()`, and molecule values may be SMILES strings or RDKit `Mol` objects.

A reproducible comparison is available in `benchmarks/benchmark_bulk_import.py`:

```bash
pixi run -e test python benchmarks/benchmark_bulk_import.py --count 2000 --repeat 3
```

## Markush and V3000 query tutorial

`MarkushStructure` is the primary representation for Markush and advanced V3000 query structures. V3000 molfile is its canonical serialization format; the class is intended for authoring, parsing, editing and validation. It is **not** a Markush matching/search engine.

### Build a query from a scaffold and R-groups

Use atom-map dummy atoms `[*:1]`, `[*:2]`, ... in the scaffold to mark R sites. In each R-group member fragment, one `*` dummy atom marks the attachment point.

~~~python
from rdkit import Chem
from chemicalite_orm import MarkushStructure, RLogic

query = MarkushStructure.from_smiles(
    "[*:1]c1cccc(NC(=O)[*:2])n1",
    rgroups={
        1: ["*C", "*CC", "*c1ccccc1"],
        2: ["*C", "*O", Chem.MolFromSmiles("*F")],
    },
    logic={1: RLogic(if_then=1, rest_h=True, occurrence="1-3")},
    name="amide_markush",
)
molfile = query.to_v3000()
~~~

What gets generated:

- Scaffold dummy atoms become V3000 `R#` atoms with `RGROUPS=(1 n)`.
- The member dummy atom is removed and its neighbor receives `ATTCHPT=1`.
- Each R-group is written as `M  V30 BEGIN RGROUP n` ... `END RGROUP`, with an `RLOGIC` line and one member CTAB per definition.

`MarkushStructure.from_mol()` accepts an RDKit `Chem.Mol` directly; `RGroupMember.from_smiles()` and `RGroupMember.from_mol()` can be used when building definitions explicitly.

### Parse, inspect and validate

~~~python
parsed = MarkushStructure.from_v3000(molfile)
assert parsed.name == "amide_markush"
print(sorted(parsed.features))
print(parsed.rgroups[1].logic)
print([(a.index, a.symbol, a.rgroup_labels) for a in parsed.atoms[:1]])
print(parsed.validate())
~~~

Useful properties and methods:

- `parsed.atoms`, `parsed.bonds`, `parsed.link_nodes`
- `parsed.rgroups` mapping label to `RGroupDefinition`
- `parsed.features` set of detected features such as `query_atoms`, `atom_lists`, `r_groups`, `position_variation`, `link_nodes`, `sgroups`
- `parsed.original_v3000` keeps the exact submitted text; `to_v3000(canonical=False)` returns it unchanged
- `to_v3000(canonical=True)` writes a deterministic, normalized V3000 block

`validate_v3000(text)` works without constructing a persistent object:

~~~python
from chemicalite_orm import validate_v3000

report = validate_v3000(molfile)
if not report.valid:
    print("errors:", report.errors)
if report.warnings:
    print("warnings:", report.warnings)
~~~

Validation catches malformed counts, duplicate atom/bond ids, missing bond endpoints, invalid position-variation references, malformed link nodes, empty R-group definitions and warns about R labels without definitions or missing attachment points.

### Convert RDKit query/SMARTS structures

`from_mol()` also converts RDKit query molecules. For example:

~~~python
ring_query = MarkushStructure.from_mol(
    Chem.MolFromSmarts("[c,n]1ccccc1"),
    name="hetero_ring",
)
print(ring_query.atoms[0].symbol)  # [C,N]
print(sorted(ring_query.features))

smartsq_query = MarkushStructure.from_mol(
    Chem.MolFromSmarts("[#6;A]1ccccc1"),
    name="smartsq",
)
print(smartsq_query.table.sgroup_lines)
~~~

RDKit query atoms/atom lists are kept as V3000 query atom tokens, and query features written by RDKit as SGROUP DAT `QUERYTYPE=SMARTSQ` lines are preserved as raw SGROUP blocks.

### Edit immutably

Editing methods return a new `MarkushStructure` and leave the original object unchanged:

~~~python
updated = (
    query
    .with_rgroup(2, ["*C", "*F"], logic=RLogic(rest_h=True))
    .with_position_variation_bond(7, [1, 5, 6], attach="ANY")
    .with_link_node([1, 4, 2, 1, 2, 1, 5])
)
print(updated.to_v3000())
~~~

- `with_rgroup(label, members, logic=...)` replaces or adds an R-group definition.
- `with_position_variation_bond(bond_index, endpoints, attach="ANY")` adds `ENDPTS=(n ...) ATTACH=ANY` to an existing bond. `bond_index` is the 1-based V3000 bond id.
- `with_link_node(tokens)` appends `M  V30 LINKNODE ...`; `tokens` follow CTfile LINKNODE syntax.

For more complex manual edits, parse a V3000 block exported from your sketcher with `MarkushStructure.from_v3000()`, edit it with these helpers, and call `to_v3000()`.

### Structured query accessors

Query atoms, bonds, subgroups and enhanced stereo collections have structured accessors:

~~~python
from chemicalite_orm import MarkushStructure

structure = MarkushStructure.from_v3000(molfile)

for atom in structure.atoms:
    print(atom.atom_list, atom.not_atom_list, atom.generic_symbol)
    print(atom.charge, atom.isotope, atom.attributes_dict)

for bond in structure.bonds:
    print(bond.is_query_bond, bond.is_any_bond, bond.topology)
    print(bond.is_position_variation, bond.position_variation_endpoints)

for sgroup in structure.sgroups:
    print(sgroup.index, sgroup.sgroup_type, sgroup.atoms, sgroup.query_type)

for collection in structure.collections:
    print(collection.kind, collection.atoms)
~~~

- Atom-list symbols such as `[C,N,P]` are exposed through `atom.atom_list`.
- NOT-list symbols such as `"NOT [N,O]"` are exposed through `atom.not_atom_list`.
- Generic symbols `A`, `Q`, `X`, `*` etc. are exposed through `atom.generic_symbol`.
- Query bond types 5–8 are exposed through `bond.is_query_bond`; `bond.is_any_bond` is true for type 8.
- SGROUP lines are parsed into `SGroup` objects; COLLECTION lines are parsed into `StereoCollection` objects. The raw V3000 lines are still preserved for round-trip output.

### RDKit enumerator and generalized matching

`MarkushStructure` can bridge parsed V3000 queries to RDKit's advanced query APIs:

~~~python
from rdkit import Chem
from chemicalite_orm import MarkushStructure

structure = MarkushStructure.from_v3000(link_node_molfile)

# RDKit molblock for the root CTAB (RGROUP blocks are not passed to RDKit)
mol = structure.to_rdkit_mol(sanitize=False)

# rdMolEnumerator: link nodes, position variation, repeat units
bundle = structure.to_mol_bundle()   # rdkit.Chem.rdchem.MolBundle
molecules = structure.enumerate()    # tuple of Chem.Mol

# rdGeneralizedSubstruct matching
extended = structure.to_extended_query()
print(structure.has_substruct_match("OC1CCCC1"))
print(structure.get_substruct_match("OC1CCCC1"))
~~~

RGROUP definition blocks are not supported by RDKit's enumerator/generalized matcher; those methods raise `V3000GenerationError` if the structure has R-group definitions.

The same RDKit integration is available through the SQLAlchemy search API:

~~~python
from chemicalite_orm import register_rdkit_functions

register_rdkit_functions(engine)  # required for ExtendedQueryMol

# Generalized matching via RDKit's ExtendedQueryMol (full scan; no rdtree prefilter)
rows = session.scalars(
    Compound.has_substructure(structure.to_extended_query()).order_by(Compound.id)
).all()

# MolBundle is expanded to an OR of indexed member queries
rows = session.scalars(
    Compound.has_substructure(structure.to_mol_bundle()).order_by(Compound.id)
).all()
~~~

`ExtendedQueryMol` queries require `register_rdkit_functions(engine)` (or a connection) and use a Python-backed SQLite UDF. `MolBundle` queries use the existing pattern-fingerprint index path for each member automatically; an empty bundle raises `ValueError`.

### CXSMILES

Parse and generate CXSMILES strings for supported RDKit features:

~~~python
from chemicalite_orm import MarkushStructure

link = MarkushStructure.from_cxsmiles(
    "OC1CCCC1 |LN:1:1.4.2.5|", name="link"
)
print(link.features)
print(link.to_cxsmiles())

pv = MarkushStructure.from_cxsmiles(
    "CO*.C1=CC=NC=C1 |c:2,4,6,m:2:3.5.4|"
)
assert "position_variation" in pv.features
~~~

RDKit 2024.09 can read position variation from CXSMILES but cannot write it back; `to_cxsmiles()` raises `V3000GenerationError` for position variation in strict mode, and `to_cxsmiles(strict=False)` returns RDKit's lossy output. RGROUP definitions are always rejected by `to_cxsmiles()`.

### R-group expansion and basic matching

Simple R-group structures can be expanded into concrete molecules and matched directly:

~~~python
from chemicalite_orm import MarkushStructure, RLogic

structure = MarkushStructure.from_smiles(
    "[*:1]c1ccccc1",
    rgroups={1: ["*C", "*O"]},
)
molecules = structure.expand_rgroups()
# [Cc1ccccc1, Oc1ccccc1]

with_h = structure.expand_rgroups(include_rest_h=True)
# also includes c1ccccc1

print(structure.has_substruct_match("Cc1ccccc1"))   # True
print(structure.has_substruct_match("c1ccccc1"))    # False
print(structure.has_substruct_match("c1ccccc1", include_rest_h=True))  # True
print(structure.get_substruct_match("Cc1ccccc1"))
~~~

R-group expansion is bounded by `max_structures` (default 1000) and uses each R-group's `RLogic.rest_h` when `include_rest_h` is not specified. It supports single-attachment-point R-group members and simple membership/rest-H rules. Nested R-groups, complex RLOGIC/occurrence rules, multi-attachment members, and root/member SGROUP, COLLECTION or LINKNODE records are rejected with `V3000GenerationError`.

### SGroup and stereo collection editing

Parsed SGroup and COLLECTION objects can be edited immutably:

~~~python
from chemicalite_orm import MarkushStructure, SGroup, StereoCollection

structure = MarkushStructure.from_smiles("CCO")
structure = structure.with_sgroup(
    SGroup(
        index=1,
        sgroup_type="DAT",
        atoms=(1,),
        attributes=(("QUERYTYPE", "SMARTSQ"), ("QUERYOP", "=")),
    )
)
structure = structure.with_collection(
    StereoCollection(kind="MDLV30/STEABS", atoms=(1,))
)
structure = structure.without_sgroup(1)
structure = structure.without_collection("MDLV30/STEABS")
~~~

`with_sgroup()` / `without_sgroup()` and `with_collection()` / `without_collection()` return new structures and validate atom references. V3000 output wraps lines longer than 80 characters with standard `-` continuation lines and round-trips through `from_v3000()`.

### V2000 query molfile

V2000 query molfiles can be imported through RDKit and exported when representable:

~~~python
from chemicalite_orm import MarkushStructure

structure = MarkushStructure.from_v2000(v2000_text)
print(structure.features)
v2000_text = structure.to_v2000()
~~~

`from_v2000()` supports RDKit-readable query features such as query atoms, atom lists, NOT lists and query bond types. `to_v2000()` writes V2000 for basic/query structures; RGROUP definitions, LINKNODE, position variation, SGROUP and enhanced stereo COLLECTION blocks are rejected in strict mode. Use `strict=False` only when a lossy V2000 export is acceptable.

### Round-trip and compatibility notes

Supported V3000 content includes query atoms and atom lists, `R#`/`RGROUPS`, RGROUP blocks with `RLOGIC` and member CTABs, position variation `ENDPTS=(...) ATTACH=...`, `LINKNODE` records, and preserved SGROUP/COLLECTION blocks. Unknown CTAB lines raise `V3000ParseError` in strict mode and are preserved in non-strict mode.

Parsing limits default to 10,000 atoms, 10,000 bonds and 1,000 R-group members; pass lower limits to `from_v3000` or `validate_v3000` when accepting untrusted files. V3000/RGROUP/RLOGIC dialects vary between vendors, so validate exported files against the target sketcher or search engine. For matching compounds against generic or RDKit advanced queries (link node, position variation), use `has_substructure()` with a `Chem.Mol`/SMARTS, `MolBundle`, or `ExtendedQueryMol`; for full Markush R-group matching, use an external Markush engine.
