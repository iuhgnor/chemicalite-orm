# Changelog

## Unreleased

### Added

- Bounded single-attachment R-group expansion via `MarkushStructure.expand_rgroups()` and `MarkushStructure.has_substruct_match()` / `get_substruct_match()` support for simple R-group structures, including rest-H.
- Immutable SGroup and stereo COLLECTION editing via `with_sgroup()` / `without_sgroup()` and `with_collection()` / `without_collection()`, with `SGroup.to_v3000_line()` and `StereoCollection.to_v3000_line()`.
- `sdf_writer` and `smi_writer` scalar function wrappers.
- V3000 output now wraps lines longer than 80 characters using continuation lines.
- V2000 query molfile import/export via `MarkushStructure.from_v2000()` and `to_v2000()`, with strict rejection of V3000-only features.

### Changed

- `MarkushStructure.has_substruct_match()` now performs bounded R-group expansion for structures with R-group definitions instead of rejecting them; RDKit enumerator/generalized-query/CXSMILES limitations for RGROUP structures remain.

## 0.5.0 — 2026-12-27

### Added

- `MarkushStructure`, an immutable semantic representation for Markush and advanced V3000 query structures. It parses and writes V3000 molblocks, preserves the original input text separately from canonical output, and exposes atoms, bonds, link nodes, R-group definitions and RLOGIC metadata.
- Construction helpers: `MarkushStructure.from_v3000()`, `from_mol()`, `from_smiles()`, `RGroupMember.from_smiles()` / `from_mol()`, and immutable editing via `with_rgroup()`, `with_position_variation_bond()` and `with_link_node()`.
- Validation helpers `MarkushStructure.validate()` and `validate_v3000()` reporting errors, warnings and feature detection (query atoms, atom lists, R-groups, position variation, link nodes, S-groups, enhanced stereo).

### Added

- Structured query accessors: `V3000Atom` atom-list/NOT-list/generic-symbol/charge/isotope properties, `V3000Bond` query-bond/topology/attach properties, and parsed `SGroup` / `StereoCollection` accessors.
- RDKit advanced query integration: `MarkushStructure.to_rdkit_mol()`, `to_mol_bundle()`, `enumerate()`, `to_extended_query()`, `has_substruct_match()` and `get_substruct_match()` wrapping `rdMolEnumerator` and `rdGeneralizedSubstruct`.
- `has_substructure()` now accepts RDKit `MolBundle` and `ExtendedQueryMol` queries (extended queries require `register_rdkit_functions()`).
- `MarkushStructure.from_cxsmiles()` / `to_cxsmiles()` for RDKit-supported CXSMILES features, plus additional RDKit V3000 test fixtures and round-trip tests.

### Changed

- Moved the README usage guide to `docs/tutorial.md`, added a Markush/V3000 authoring and validation tutorial, and removed `examples/demo.ipynb`.

## 0.4.0 — 2026-12-27

### Added

- Configurable similarity fingerprints (`fp_type`: `morgan`, `feat_morgan`, `layered`, `atom_pairs`, `topological_torsion`, `maccs`) and metrics (`metric`: `tanimoto`, `dice`).
- `similar_to(...).with_similarity_score()` to select exact similarity scores alongside model rows.
- Additional condition chaining helpers: `join`, `outerjoin`, `group_by`, `having`, `distinct`, `filter_by`, `with_only_columns`, `with_entities`, `count`.
- `has_superstructure()` and `exact_match()` query helpers.
- `validate_index()` and `ensure_index()` model helpers for detecting and migrating index/trigger configuration changes.
- `has_substructure(..., match_params=...)` with `register_rdkit_functions()` for RDKit `SubstructMatchParameters` such as chirality.
- Table-valued helpers `mol_prop_list()` and `mol_replace_substructs()`, plus docstrings and return type docs for scalar wrappers.
- `bulk_insert()` model helper for batch loading with transactional index rebuilds.
- File-backed SQLite integration tests and a GitHub Actions test workflow.

### Changed

- Substructure queries compute the pattern fingerprint once in Python and bind it as a parameter.
- `README.md` documents the new search options, chaining helpers, index migration helpers, table-valued functions and bulk import.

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
