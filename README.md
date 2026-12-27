# ChemicaLite ORM

## Installation

`chemicalite-orm` is a Python package, but its `chemicalite` SQLite extension is distributed only through conda-forge. A pip-only environment is not sufficient: create a conda or pixi environment that includes ChemicaLite and a compatible RDKit build, then install the ORM.

### Install from PyPI

```bash
conda create -n chem-orm -c conda-forge \
  python=3.12 rdkit=2024.9.6 chemicalite=2024.05.1 sqlalchemy pip
conda activate chem-orm
pip install chemicalite-orm
```

`mamba` or `micromamba` can replace `conda`. The RDKit and ChemicaLite versions above are the verified combination; choose another Python build by changing `python=` to a supported version from 3.9 to 3.13. Installing these native dependencies from conda-forge before the pip step keeps pip from selecting an incompatible RDKit build.

The current PyPI release is 0.2.0. The 0.4.0 API documented below is on `main`; use the development environment below to install it from source until 0.4.0 is published.

### Development environment

The project uses [pixi](https://pixi.sh/) to pin the tested environment:

```bash
git clone https://github.com/iuhgnor/chemicalite-orm.git
cd chemicalite-orm
pixi install -e test
pixi run -e test pytest
```

For an interactive session:

```bash
pixi run -e default python
```

`pixi.toml` declares the RDKit, ChemicaLite and Python constraints. The package metadata declares Python 3.9–3.13 and RDKit 2024.9.6. The verified test environment uses Python 3.12.16, SQLAlchemy 2.1.10, RDKit 2024.9.6 and ChemicaLite 2024.05.1. RDKit is intentionally kept on the 2024.9 release series because ChemicaLite 2024.05.1's current conda-forge builds are linked against `librdkit >=2024.9.6,<2024.9.7.0a0`. A dependency-only pixi solve succeeds for Python 3.9 and 3.13; the test suite is run on Python 3.12.

ChemicaLite 2024.05.1 provides conda-forge builds for Linux x86_64 and macOS x86_64/arm64. There is no native Windows build, so Windows users need WSL2.

## Usage

### 1. Define a model and load the extension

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

### 2. Insert, update and delete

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

### 3. Substructure search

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

#### Generic atoms and adjustable query properties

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

#### Chirality and RDKit match parameters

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

#### Superstructure and exact matching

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

### 4. Similarity search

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

![Search results](./examples/images/5.png)

### SQL function helpers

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

### Query chaining helpers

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

### Index validation and configuration changes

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

### Bulk import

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

### Markush and V3000 query structures

`MarkushStructure` is the main representation for Markush and advanced V3000 query structures. V3000 molfile is its canonical serialization format, while the original input text is preserved separately. It supports parsing/generation/validation, not Markush search.

```python
from rdkit import Chem
from chemicalite_orm import MarkushStructure, RLogic

query = MarkushStructure.from_smiles(
    "[*:1]c1cccc(NC(=O)[*:2])n1",
    rgroups={
        1: ["*C", "*CC", "*c1ccccc1"],
        2: ["*C", "*O"],
    },
    logic={1: RLogic(if_then=1, rest_h=True, occurrence="1-3")},
    name="amide_markush",
)
molfile = query.to_v3000()

parsed = MarkushStructure.from_v3000(molfile)
print(parsed.features)
print(parsed.validate())
```

Conventions:
- In a scaffold, `[*:1]`, `[*:2]` atom-map dummies become V3000 `R#` atoms with `RGROUPS=(1 n)`.
- In an R-group member fragment, a single `*` dummy marks the attachment point; it is removed and the neighboring atom receives `ATTCHPT=1`.
- R-group definitions are written as V3000 `BEGIN RGROUP ... END RGROUP` blocks with `RLOGIC` and member CTABs.

Immutable editing helpers:

```python
query = query.with_rgroup(2, ["*C", "*F"])
query = query.with_position_variation_bond(7, [1, 5, 6], attach="ANY")
query = query.with_link_node([1, 4, 2, 1, 2, 1, 5])
```

Supported V3000 content includes query atoms/atom lists (from RDKit Mol/SMARTS conversion), R`#`/`RGROUPS`, RGROUP blocks with RLOGIC and member CTABs, position variation `ENDPTS=(...) ATTACH=...`, LINKNODE records, and preserved SGROUP/COLLECTION blocks. Unknown CTAB lines are rejected in strict mode or preserved in non-strict mode. Parsing limits default to 10,000 atoms, 10,000 bonds and 1,000 R-group members and can be lowered via arguments.

Use `validate_v3000(text)` to inspect a molfile without constructing a persistent object:

```python
report = validate_v3000(molfile)
if not report.valid:
    print(report.errors, report.warnings)
```

## Notes

- `molecule` accepts a SMILES string, an `rdkit.Chem.Mol`, or `None` when the column is nullable. Invalid SMILES raise `ValueError`.
- Substructure and similarity search validate their inputs. `threshold` must be between `0.0` and `1.0`.
- `id_col` must be the model's single-column integer primary key. Missing or incompatible configured columns raise `ValueError` when the model is defined.
- `enable_chem_search` creates the index tables and triggers automatically. Do not modify `str_idx_*` or `sim_idx_*` by hand.
- A similarity threshold of `0.0` includes every indexed molecule, including zero-similarity matches. Because ChemicaLite's `rdtree_tanimoto` omits zero-similarity rows, this case scans all similarity fingerprints instead of using the index prefilter; Dice similarity also scans stored fingerprints because rdtree has no Dice access method. Use Tanimoto with a positive threshold when index acceleration matters.
- Changing `fp_bits`, `fp_radius` or `fp_type` requires an index rebuild. Set the new values on `@enable_chem_search`, then call `ensure_index` or `rebuild_index`; this also updates the triggers to the new configuration. Dropping the model table with SQLAlchemy metadata also removes its index tables.
- `rebuild_index` expects a SQLAlchemy `Connection` and skips records with a `NULL` molecule.
- `fp_bits` must be a multiple of 8, a constraint of ChemicaLite's `rdtree`. An invalid value raises `ValueError` when the model is defined.

## Query performance benchmarks

`benchmarks/benchmark_queries.py` alternates between the original SQL and the new query API on the same data. It verifies that both return the same IDs, including the order of the top 10. The script accepts a gzip-compressed CSV with a `smiles` column:

```bash
pixi run -e test python benchmarks/benchmark_queries.py chembl_5thresh.csv.gz --limit 5000 --repeat 5
```

Environment: WSL2 x86_64, AMD Ryzen 7 4800U, Python 3.12.16, SQLAlchemy 2.1.10, RDKit 2024.09.6 and ChemicaLite 2024.05.1. The data is a public ChEMBL gzip CSV (`chembl_5thresh.csv.gz`, SHA-256 `84724fc5967c7e4a750d458bf9937b8bd0a9171f5b0b6b1551b7d70487b4295b`), taking the first 5000 RDKit-parseable molecules in file order. SQLite runs in memory; loading and index construction took 5035 ms and is excluded from query timings.

Each query includes SQL execution and ORM object loading. The baseline and the new API are warmed up on the same database, then run five times each in alternating order; the table reports the median. The script asserts that both return the same ID set and the same ID order for the top 10. The baseline is the original SQL from before the change. To rank the top 10, it recomputed candidate fingerprints from the source molecule's `molecule` column in `ORDER BY`; the new API uses the `fp` already stored in the index table and a query fingerprint computed only once.

**Substructure search (all matches, ordered by id)**

| SMILES | Matches | Baseline ms | New API ms | Speedup |
|---|---:|---:|---:|---:|
| `c1ccccc1` | 4519 | 424.34 | 419.56 | 1.01× |
| `C(=O)O` | 732 | 82.32 | 80.16 | 1.03× |
| `CCN` | 4302 | 427.86 | 436.57 | 0.98× |
| `O` | 4582 | 515.79 | 509.07 | 1.01× |
| `C1CCNCC1` | 929 | 115.76 | 115.72 | 1.00× |
| `c1ccncc1` | 913 | 90.03 | 89.43 | 1.01× |

Substructure search keeps its original execution path; the change only makes the query directly chainable. Performance is flat within measurement variation.

**Generic substructure search (all matches, ordered by id)**

The generic cases were added after the tables above and recorded in a follow-up run of the updated script on the same machine and data (load and index construction took 6195 ms). They compare `has_substructure()` with an unindexed full scan using `mol_is_substruct()`. Both paths are checked against RDKit's `HasSubstructMatch(adjusted)` for the same adjusted query, so the comparison measures the index prefilter rather than a change to matching semantics.

| Query | Matches | Full scan ms | New API ms | Speedup |
|---|---:|---:|---:|---:|
| amide, default adjustment | 0 | 260.17 | 6.34 | 41.01× |
| amide, `adjustDegree=False` | 14 | 234.24 | 5.87 | 39.91× |
| methoxy | 2374 | 330.30 | 282.16 | 1.17× |
| ethanol | 2257 | 364.63 | 268.19 | 1.36× |

The amide pattern is `*c1cccc(NC(=O)*)n1`. With RDKit's default degree constraints it matches no rows in this sample; disabling degree adjustment finds 14. The largest gains here come from selective queries where the fingerprint index avoids most exact checks. Broad patterns with thousands of matches are only slightly faster because verifying many candidates dominates. These figures measure the benefit of the index for adjusted queries; they are not a speedup over the original SMILES-only API.

**Similarity search (all matches, ordered by id)**

| Query | Threshold | Matches | Baseline ms | New API ms | Speedup |
|---|---:|---:|---:|---:|---:|
| ethanol | 0.2 | 3 | 1.14 | 0.91 | 1.26× |
| benzene | 0.3 | 0 | 0.24 | 0.12 | 1.96× |
| aspirin | 0.2 | 133 | 8.17 | 7.77 | 1.05× |
| diethylamine | 0.3 | 0 | 0.28 | 0.17 | 1.64× |
| piperidine | 0.2 | 0 | 2.16 | 1.94 | 1.12× |
| dataset[0] | 0.2 | 612 | 37.52 | 36.89 | 1.02× |
| dataset[1250] | 0.2 | 365 | 24.82 | 24.15 | 1.03× |
| dataset[2500] | 0.2 | 90 | 7.48 | 7.04 | 1.06× |
| dataset[3750] | 0.2 | 117 | 8.16 | 7.68 | 1.06× |
| dataset[4999] | 0.2 | 276 | 16.84 | 16.29 | 1.03× |

Unranked similarity search improves slightly overall. Queries with no matches take only fractions of a millisecond, so their ratios mostly measure overhead and should not be read as speedups for large queries.

**Similarity top 10 (descending exact score, ties by id)**

| Query | Matches | Baseline ms | New API ms | Speedup |
|---|---:|---:|---:|---:|
| ethanol | 3 | 1.31 | 0.88 | 1.48× |
| benzene | 0 | 0.31 | 0.14 | 2.19× |
| aspirin | 133 | 12.97 | 3.43 | 3.78× |
| diethylamine | 0 | 0.36 | 0.23 | 1.60× |
| piperidine | 0 | 2.19 | 1.98 | 1.11× |
| dataset[0] | 612 | 58.85 | 4.58 | 12.85× |
| dataset[1250] | 365 | 40.61 | 4.61 | 8.81× |
| dataset[2500] | 90 | 11.47 | 3.82 | 3.00× |
| dataset[3750] | 117 | 12.97 | 3.70 | 3.50× |
| dataset[4999] | 276 | 26.74 | 4.25 | 6.29× |

The median top-10 speedup is **3.25×**; queries with at least 90 matches range from 3.0× to 12.9×. This comes from two changes: the query fingerprint is computed once in Python and passed as a parameter, and ranking uses the fingerprint stored in the index table instead of regenerating it from each source molecule. Scores are still exact `bfp_tanimoto` values, not approximate rankings.

These results come from a single dataset sample on one machine. They establish the direction and rough size of the improvement, not a fixed speedup across all datasets or hardware. Additional checks at 10,000 and 20,000 molecules keep the top-10 median gain at 3.3×–4.0× while substructure and unranked similarity stay flat. The full record, including the scaling table, is in [benchmarks/RESULTS.md](benchmarks/RESULTS.md).
