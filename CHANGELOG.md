# Changelog

## 0.3.0 — 2026-12-19

### Added

- `has_substructure()` accepts RDKit query molecules, including SMARTS and
  MolBlock queries, in addition to SMILES strings.
- `adjust=True` applies RDKit's default `AdjustQueryProperties()` settings;
  `adjust=Chem.AdjustQueryParameters(...)` exposes generic atoms/bonds,
  degree constraints, ring constraints, and the other RDKit query options.
- Regression and differential tests covering the RDKit blog's generic query
  examples, prefilter soundness, and query validation.
- A generic-substructure benchmark case comparing the indexed API with an
  unindexed exact scan, with results documented for both query tuning modes.

### Changed

- Substructure queries are parsed and adjusted once in Python, then sent to
  SQLite as a single binary bound parameter shared by the prefilter and exact
  match. Existing queries keep their previous, unadjusted semantics.
- Python support is declared as 3.9–3.13 and RDKit is constrained to the
  2024.9.6 ABI used by ChemicaLite 2024.05.1; pixi pins the verified versions.

### Notes

- Chirality and other `SubstructMatchParameters` options are not exposed yet:
  ChemicaLite's `mol_is_substruct()` accepts only the molecule and query.

## 0.2.0 — 2026-12-19

### Added

- Substructure and similarity conditions that also start model queries, with `.where()`, `.order_by()`, `.limit()`, `.offset()`, `.options()` and `.select()` chaining.
- Exact similarity ranking with `order_by_similarity()`, including deterministic id tie-breaking.
- SQLAlchemy `Mol` type support for nullable molecule columns and explicit validation of SMILES inputs and search configuration.
- English documentation, an English benchmark report and a reproducible comparison script.

### Changed

- Similarity queries compute the query fingerprint once with RDKit and pass it as a bound parameter. Ranking reads the fingerprint stored in the index table instead of recomputing candidate fingerprints from source molecules.
- Declared RDKit as a package dependency alongside SQLAlchemy; ChemicaLite itself remains a conda-forge/pixi prerequisite.

### Fixed

- Rebuilding with different fingerprint settings now replaces the old index triggers, so subsequent writes use the new bit width and radius.
- Dropping model tables removes their index tables, preventing stale fingerprints from surviving `drop_all()` / `create_all()`.
- A similarity threshold of `0.0` now includes zero-similarity indexed molecules.
