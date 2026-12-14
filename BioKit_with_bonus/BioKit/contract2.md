# BioKit API & Behavior Contract

**Course:** Bioinformatics Algorithms (Fall 2026–2027)
**Team Name / Number:** `خرجونا بقا `
**Submission Date:** December 15, 2026
**Random seed:** `42` whenever randomness is used (the submitted code uses none).

## 1. Ownership

| Component | Primary Owner | Secondary Reviewer |
|:--|:--|:--|
| `src/biotoolkit/lab1_dna.py` | `Rahma` | `farah` |
| `src/biotoolkit/lab2_ops.py` | `Rahma` | `doha` |
| `src/biotoolkit/lab3_pdp_brute.py` | `Doha` | `mary` |
| `src/biotoolkit/lab4_pdp_bb.py` | `Doha` | `shady` |
| `src/biotoolkit/lab5_motif_score.py` | `mary` | `rahma` |
| `src/biotoolkit/lab6_motif_search.py` | `shady` | `doha` |
| `src/biotoolkit/lab7_rearrangements.py` | `Farah` | `shady` |
| `repl.py`, `__main__.py` | `shady` | `mary` |
| `cli.py` | `shady` | `rahma` |
| `pipeline.py` | `shady` | `doha` |
| `tests/` | `shady` | `mary` |
| Bonus A / Bonus B | shady | shady |

## 2. Indexing and return values

- 1-based: `find_sites`, `nearest_windows`, `consensus_score` starts, `reverse(p, i, j)` (inclusive).
- 0-based: the start returned by `most_gc_rich_window`.
- `digest` returns fragment strings; `partial_digest` returns `(solutions, {"calls", "tested"})`;
  `simple_reversal_sort` returns `[((i, j), permutation), ...]`; `median_string_bb` returns
  `(median, distance, visited, leaves)`.

## 3. Public functions

The names and signatures of the course contract are kept.
Added public helpers: `lab3.distance_counter`, `lab3.search_space`, `lab5.extract`,
`lab5.windows`, `lab5.start_vector_count`, `pipeline.parse_permutation`.

**biotoolkit.lab1_dna**

- `complement(seq: str) -> str`
- `reverse_complement(seq: str) -> str`
- `gc_content(seq: str) -> float`
- `hydrogen_bonds(seq: str) -> int`
- `is_palindromic_site(site: str) -> bool`
- `find_sites(seq: str, site: str) -> list`
- `most_gc_rich_window(seq: str, w: int = 20) -> tuple`
- `parse_fasta(text: str) -> dict`
- `storage_mb(n_bases: int, bits: int = 2) -> float`

**biotoolkit.lab2_ops**

- `transcribe(dna: str) -> str`
- `translate(mrna: str) -> str`
- `classify(orig: str, mut: str) -> str`
- `pcr_copies(cycles: int, efficiency: float = 1.0) -> float`
- `cycles_needed(target: float, efficiency: float = 1.0) -> int`
- `digest(seq: str, site: str, cut_offset: int) -> list`
- `copy_sequential(s: str, n: int) -> tuple`
- `copy_doubling(s: str, n: int) -> tuple`

**biotoolkit.lab3_pdp_brute**

- `delta_multiset(X: list) -> collections.Counter`
- `n_from_len(m: int)`
- `brute_force_pdp(L: list) -> list`
- `mirror(X: list) -> list`
- `distance_counter(L) -> collections.Counter`
- `search_space(L) -> tuple`

**biotoolkit.lab4_pdp_bb**

- `distances(y: int, X: list) -> collections.Counter`
- `partial_digest(L: list) -> tuple`
- `spdp(gamma: list, lam: list) -> tuple`
- `place(L: collections.Counter, X: list, w: int, sols: list, stats: dict) -> None`

**biotoolkit.lab5_motif_score**

- `profile(motifs: list) -> dict`
- `consensus(motifs: list) -> str`
- `score(motifs: list) -> int`
- `info_content(counts: list) -> float`
- `consensus_score(dna: list, starts: list, l: int) -> int`
- `greedy_motif_search(dna: list, l: int) -> list`
- `brute_force_motif(dna: list, l: int) -> tuple`

**biotoolkit.lab6_motif_search**

- `hamming(a: str, b: str) -> int`
- `total_distance(w: str, dna: list) -> int`
- `brute_force_median(dna: list, l: int) -> tuple`
- `nearest_windows(v: str, dna: list) -> list`
- `median_string_bb(dna: list, l: int) -> tuple`

**biotoolkit.lab7_rearrangements**

- `reverse(p: tuple, i: int, j: int) -> tuple`
- `simple_reversal_sort(p: tuple) -> list`
- `bfs_distances(n: int, prefix_only: bool = False) -> dict`
- `pancake_sort(p: tuple) -> list`

**biotoolkit.pipeline**

- `run_pipeline(fasta_text: str, enzyme: str, cut_offset: int = 1, motif_len: int = 4, window: int = 20, permutation: tuple = None, input_label: str = 'input.fasta') -> str`

## 4. Edge cases

| Case | Behavior |
|:--|:--|
| Lowercase input | Accepted; returned sequences are uppercase |
| Non-ACGT symbol | `ValueError`; interfaces print `error: ...` |
| RNA | Accepted by `translate` only; mixing T and U is an error |
| Empty sequence | `gc_content` 0.0; complements/translation `""`; `find_sites`/`digest` `[]` |
| Incomplete last codon | Ignored |
| Empty enzyme site | `ValueError` |
| Cut offset outside 1..len(site) | `ValueError` |
| Cut at the very end of a sequence | No empty fragment is returned |
| Empty PDP list | `[]` (counters 0) |
| Non-positive or non-integer distance | `ValueError` |
| Motif longer than shortest sequence | `ValueError` |
| Invalid permutation | `ValueError` |
| `cycles_needed` unreachable | `ValueError` (efficiency below 1e-6 with target above 1) |

## 5. Limits (so a live run cannot hang)

| Step | Limit |
|:--|:--|
| Brute-force PDP, brute-force motif | 2,000,000 combinations |
| Median string search | motif length 10 |
| Exact reversal distance (BFS) | n ≤ 9 |
| PDP stage of the pipeline | 30 points |
| `spdp` | 40 lengths |
| `copy_sequential`, `copy_doubling` | n ≤ 20 |

Direct calls raise `ValueError`; the pipeline writes "skipped" for that step.

## 6. Pipeline choices

- Stages 2–4 use the first FASTA record. X is `{0, length}` plus the site positions.
- Stage 5 uses the input FASTA if it has at least 2 records, else `data/motif_example.txt`.
  All motif steps use `--motif-len`. The start vector is all 1s for input FASTA, and
  `(11,18,4,2,10)` for the fixture when it fits.
- Stage 6 runs both sorts on the same permutation.
- `--window` is validated (≥ 1) and shown in the header; `toolkit fasta --window` reports
  the richest window.
- `input:` shows the file name only.

## 7. Differences from the course sample

- `translate("AUGGCUUUGGGGUAA")` returns `MALG`; the sample says `MAWG`, but UUG is leucine.
- The data files are team-made stand-ins, so stage 5 counters can differ from the sample.

## 8. How to run

```
python -m unittest discover -s tests -v      # no install needed
pip install -e .                             # needs hatchling (download once, before the demo)
biotoolkit                                   # REPL
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
PYTHONPATH=src python3 -m biotoolkit
# or
PYTHONPATH=src python3 -m biotoolkit.repl
CLI (subcommands like fasta/translate/digest/pipeline/bench/gui...):
PYTHONPATH=src python3 -m biotoolkit.cli --help
PYTHONPATH=src python3 -m biotoolkit.cli pipeline --fasta data/example.fasta --enzyme GAATTC --out report.txt
GUI (needs tkinter):
PYTHONPATH=src python3 -m biotoolkit.gui
# or
PYTHONPATH=src python3 -m biotoolkit.cli gui

```
test from data file 
Tests executed: see `TEST_RESULTS.txt`.
