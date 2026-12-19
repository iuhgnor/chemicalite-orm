# Changelog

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
