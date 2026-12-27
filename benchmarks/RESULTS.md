# Query benchmark results

Environment: WSL2 x86_64, AMD Ryzen 7 4800U, Python 3.12.16, SQLAlchemy 2.1.10, RDKit 2024.09.6 and ChemicaLite 2024.05.1.

Data: a public ChEMBL gzip CSV (`chembl_5thresh.csv.gz`, SHA-256 `84724fc5967c7e4a750d458bf9937b8bd0a9171f5b0b6b1551b7d70487b4295b`), taking the first 5000 RDKit-parseable molecules in file order. SQLite runs in memory; loading and index construction took 5035 ms and is excluded from query timings.

Method: `benchmarks/benchmark_queries.py --limit 5000 --repeat 5`. Each query includes SQL execution and ORM object loading. The baseline and the new API are warmed up on the same database, then run five times each in alternating order; the table reports the median. The script asserts that both return the same ID set and the same ID order for the top 10. The baseline is the original SQL from before the change. To rank the top 10, it recomputed candidate fingerprints from the source molecule's `molecule` column in `ORDER BY`; the new API uses the `fp` already stored in the index table and a query fingerprint computed only once.

## Substructure search (all matches, ordered by id)

| SMILES | Matches | Baseline ms | New API ms | Speedup |
|---|---:|---:|---:|---:|
| `c1ccccc1` | 4519 | 424.34 | 419.56 | 1.01× |
| `C(=O)O` | 732 | 82.32 | 80.16 | 1.03× |
| `CCN` | 4302 | 427.86 | 436.57 | 0.98× |
| `O` | 4582 | 515.79 | 509.07 | 1.01× |
| `C1CCNCC1` | 929 | 115.76 | 115.72 | 1.00× |
| `c1ccncc1` | 913 | 90.03 | 89.43 | 1.01× |

Substructure search keeps its original execution path; the change only makes the query directly chainable. Performance is flat within measurement variation.

## Generic substructure search (all matches, ordered by id)

These cases were added after the tables above and recorded in a follow-up run of the updated script on the same machine and data (load and index construction took 6195 ms). They compare `has_substructure()` with an unindexed full scan using `mol_is_substruct()`. Both paths are checked against RDKit's `HasSubstructMatch(adjusted)` for the same adjusted query, so the comparison measures the index prefilter rather than a change to matching semantics.

| Query | Matches | Full scan ms | New API ms | Speedup |
|---|---:|---:|---:|---:|
| amide, default adjustment | 0 | 260.17 | 6.34 | 41.01× |
| amide, `adjustDegree=False` | 14 | 234.24 | 5.87 | 39.91× |
| methoxy | 2374 | 330.30 | 282.16 | 1.17× |
| ethanol | 2257 | 364.63 | 268.19 | 1.36× |

The amide pattern is `*c1cccc(NC(=O)*)n1`. With RDKit's default degree constraints it matches no rows in this sample; disabling degree adjustment finds 14. The largest gains here come from selective queries where the fingerprint index avoids most exact checks. Broad patterns with thousands of matches are only slightly faster because verifying many candidates dominates. These figures measure the benefit of the index for adjusted queries; they are not a speedup over the original SMILES-only API.

## Similarity search (all matches, ordered by id)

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

## Similarity top 10 (descending exact score, ties by id)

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

These results come from a single dataset sample on one machine. They establish the direction and rough size of the improvement, not a fixed speedup across all datasets or hardware.

## Scaling check

To check that the gain is not specific to 5,000 rows, the same script, machine and input file were used with larger RDKit-parseable prefixes. Every run still validated that both APIs returned the same IDs and the same top-10 ordering.

| Rows | Repeat | Substructure median speedup | Similarity (all) median speedup | Top-10 median speedup |
|---:|---:|---:|---:|---:|
| 5,000 | 5 | 1.01× | 1.06× | 3.25× |
| 10,000 | 3 | 0.99× | 1.04× | 3.34× |
| 20,000 | 7 | 1.00× | 0.99× | 3.96× |

Substructure and unranked similarity remain flat within measurement variation. At 20,000 rows, the seven-repeat run's per-query top-10 speedups ranged from 1.11× (4 matches) to 14.92× (2,440 matches), and the substructure speedups ranged from 0.89× to 1.06×. The top-10 improvement therefore grows with the number of candidates that need ranking. The 10,000-row run used only three repeats and was noticeably noisier; the main tables above remain the five-repeat 5,000-row record.

## Threshold-zero cost

`similar_to()` at threshold `0.0` must include zero-similarity molecules, which `rdtree_tanimoto` omits. That path therefore scans all similarity fingerprints instead of using the index prefilter. On the same 5,000-row in-memory database, a warm `CCO` query ordered by id returned 3 rows at threshold `0.2` in a median 0.76 ms, versus all 5,000 rows at threshold `0.0` in 275.64 ms (7 runs each). This is the expected cost of exact zero-threshold semantics, not a speedup comparison; prefer a positive threshold when index acceleration matters.

## Bulk import

```bash
pixi run -e test python benchmarks/benchmark_bulk_import.py --count 2000 --repeat 3
```

Environment: WSL2 x86_64, Python 3.12.16, SQLAlchemy 2.1.10, RDKit 2024.09.6 and ChemicaLite 2024.05.1. The dataset cycles the bundled `SMILES_SAMPLE` to 2,000 rows. Each run creates a fresh in-memory database, excluding table creation and including rdtree index maintenance; three alternating runs are reported as medians. Both paths assert that the source table and both index tables contain 2,000 rows.

| Loading path | Median ms | Speedup |
|---|---:|---:|
| `Session.add_all` with maintenance triggers | 1032.6 | 1.00× |
| `Compound.bulk_insert` dropping triggers and rebuilding once | 930.4 | 1.11× |

`bulk_insert()` is primarily a transactional convenience API; the speedup comes from avoiding per-row trigger execution and running the rebuild as executemany batches. The gain is modest at this scale and will depend on row count and fingerprint cost.
