# BioKit contract

Package `biotoolkit` (src layout, stdlib only at runtime). Every module has a primary owner and a reviewer, listed in the Ownership table below.
## Ownership

| Module / component | Owner | Reviewer |
|---|---|---|
| lab1_dna.py | Rahma | Doha |
| lab2_ops.py | Doha | Farah |
| lab3_pdp_brute.py | Farah | Mari |
| lab4_pdp_bb.py | Mari | Shady |
| lab5_motif_score.py | Shady | Rahma |
| lab6_motif_search.py | Farah | Doha |
| lab7_rearrangements.py | Mari | Shady |
| pipeline.py | Shady | Farah |
| repl.py | Doha | Mari |
| cli.py | Farah | Rahma |
| parallel.py (Bonus A) | Mari | Shady |
| gui.py (Bonus B) | Shady | Mari |
| tests, pyproject.toml, contract.md | Rahma | Doha |

## Rules
* Algorithm modules: stdlib only, no `input()`, no `print()`.
* Distance multisets are `collections.Counter` (never `set`).
* Random seed, if ever used: **42** only. The pipeline itself uses no randomness.
* Interfaces (REPL, CLI) contain no algorithm logic; they call module functions.

## Indexing
| Function | Convention |
|---|---|
| `find_sites` (lab1) | **1-based** start positions, overlaps allowed |
| `most_gc_rich_window` (lab1) | **0-based** start index |
| `digest` `cut_offset` (lab2) | bases after the START of the site (EcoRI G^AATTC = 1) |
| `consensus_score`, `brute_force_motif` (lab5) | **1-based** start vectors |
| `nearest_windows` (lab6) | **1-based** |
| `reverse`, `simple_reversal_sort` moves (lab7) | **1-based**, inclusive rho(i, j) |
| report section [2] | 1-based positions |

## Exported functions (return shapes)
* **lab1_dna**: `complement`, `reverse_complement`, `gc_content` (exact fraction), `hydrogen_bonds`, `is_palindromic_site`, `find_sites` -> list[int], `most_gc_rich_window` -> (int, str, float), `parse_fasta` -> dict, `storage_mb`.
* **lab2_ops**: `transcribe`, `translate` -> str, `classify` -> "Silent"/"Missense"/"Nonsense"/"Frameshift", `pcr_copies` -> float, `cycles_needed`, `digest` -> list[str] (fragment strings), `copy_sequential` / `copy_doubling` -> (copies, operations).
* **lab3_pdp_brute**: `delta_multiset` -> Counter, `n_from_len`, `brute_force_pdp` -> list of sorted lists, `brute_force_pdp_stats` -> (solutions, candidates_tested), `mirror`.
* **lab4_pdp_bb**: `distances` -> Counter, `partial_digest` -> (solutions, {"calls","tested"}), `place`, `spdp` -> (w, pairs, maps).
* **lab5_motif_score**: `profile`, `consensus`, `score`, `info_content`, `consensus_score`, `greedy_motif_search` -> list of l-mers, `brute_force_motif` -> (1-based vector, score).
* **lab6_motif_search**: `hamming`, `total_distance`, `brute_force_median` -> (pattern, distance), `nearest_windows`, `median_string_bb` -> (pattern, distance, visited, leaves).
* **lab7_rearrangements**: `reverse`, `simple_reversal_sort` -> [((i, j), perm), ...], `bfs_distances` -> dict, `pancake_sort` -> list of flip sizes.

## Edge cases (all handled without crashing)
| Case | Behaviour |
|---|---|
| Empty sequence | complement `""`, gc 0.0, find_sites `[]`, digest `[]` |
| Non-ACGT characters | complement passes them through; GC counts them in the denominator only |
| Lowercase FASTA / input | uppercased everywhere |
| Incomplete trailing codon | ignored by `translate` |
| No AUG | `translate` returns `""` |
| Unknown codon (e.g. with N) | translated as `X` |
| Empty multiset L | `brute_force_pdp` -> `[]`; `partial_digest` -> `([], {"calls":0,"tested":0})` |
| L of invalid length | no solutions |
| Length-0/1 permutation | sorting returns `[]`; `bfs_distances(1) == {(1,): 0}` |
| Not a permutation of 1..n | `ValueError` (REPL/CLI print `error: ...`) |
| Motif length > shortest sequence | greedy -> `[]`; brute force -> `((), 0)`; median string -> `("", 0, 0, 0)`; pipeline prints "skipped" |
| Zero-cut enzyme | `digest` returns `[seq]`; pipeline: `positions: []`, `X = [0, len]` |
| Invalid start vector | `consensus_score` raises `ValueError` |

## Pipeline notes
* Stages 2–4 use the **first** FASTA record. Stage 4 builds X from the cut coordinates (`pos - 1 + cut_offset`), which equal the 1-based positions when `cut_offset == 1`.
* Brute-force PDP is skipped above 8 sites, BFS above n = 8, median string above l = 10 (printed as "skipped").
* Stage 5: input FASTA if it has >= 2 sequences (scored with `motif_len`, start vector all ones), else `data/motif_example.txt` (l = 8, start vector (11, 18, 4, 2, 10)). Switch: `pipeline.USE_INPUT_FASTA_FOR_MOTIFS`.
* `brute_force_motif` uses an exact bound (same answer as the literal loop; `prune=False` gives the literal loop).

## Bonus A - parallel search (parallel.py, owner: Mari) 

`--jobs K` on `toolkit pdp-brute | motif-score --search | reversals | pipeline`
  (also `pdp_brute(L, jobs=K)` in the REPL and `run_pipeline(..., jobs=K)`).
  Uses `concurrent.futures.ProcessPoolExecutor`; `K <= 1` runs the serial code.
* Functions: `parallel_brute_force_pdp`, `parallel_brute_force_motif`,
  `parallel_bfs_distances` (+ `distance_histogram`). Same return values and
  order as the serial functions; `report.txt` is byte-identical for any K.
* Work is split on the first decision of the search and merged in serial order.
* Benchmark: `toolkit bench [--workload pdp|motif|bfs|all] [--jobs-list 1 2 4 8]`
  prints seconds, speedup and a parity check against K=1. Instances use seed 42.
  Wall-clock times vary by machine; speedup needs more than one CPU core.
* Edge cases: empty/invalid L, single sequence, motif longer than a sequence,
  n < 3 permutations all fall back to the serial result.

## Bonus B - Tkinter GUI (gui.py, owner: Shady)

 * Start with `toolkit gui` or `python -m biotoolkit.gui`. Four tabs: to-scale
  restriction map, sliding-window GC plot, motif logo, permutation diagram.
* `restriction_map_data`, `gc_plot_data`, `motif_logo_data`,
  `permutation_diagram_data` call the core modules (no algorithm logic in the
  drawing code) and are unit-tested to match the CLI/pipeline values.
* Indexing: sites and window starts are 1-based; cut coordinates are 0-based
  offsets from the left end (same as X in the pipeline).
* Without tkinter or a display, `toolkit gui` prints an error and returns 1.
