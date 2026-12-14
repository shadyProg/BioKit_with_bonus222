# BioKit API & Behavior Contract

**Course:** Bioinformatics Algorithms (Fall 2026–2027)  
**Team size:** 4–6 students  
**Team Name / Number:** `[Team X]`  
**Submission Date:** December 15, 2026  
**Required random seed:** `42` (whenever randomness is used)

---

## 1. Team Ownership & Accountability

Every module, interface, test suite, and claimed bonus extension must have a primary student owner responsible for implementation and live-demo explanation. Every component must also have a secondary reviewer.

| Component / File                                  | Primary Owner          | Secondary Reviewer |
| :------------------------------------------------ | :--------------------- | :----------------- |
| `src/biotoolkit/lab1_dna.py`                      | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab2_ops.py`                      | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab3_pdp_brute.py`                | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab4_pdp_bb.py`                   | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab5_motif_score.py`              | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab6_motif_search.py`             | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/lab7_rearrangements.py`           | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/repl.py` and `__main__.py`        | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/cli.py`                           | `[Student Name]`       | `[Student Name]`   |
| `src/biotoolkit/pipeline.py`                      | `[Student Name]`       | `[Student Name]`   |
| `tests/test_labs.py` and `tests/test_pipeline.py` | `[Student Name]`       | `[Student Name]`   |
| `pyproject.toml` and packaging                    | `[Student Name]`       | `[Student Name]`   |
| Bonus A: parallel search (if claimed)             | `[Student Name / N/A]` | `[Student Name]`   |
| Bonus B: Tkinter GUI (if claimed)                 | `[Student Name / N/A]` | `[Student Name]`   |

All teams contain 4–6 students. Any team may attempt either or both bonus extensions; the combined extra credit is capped at +15%.

---

## 2. Global Conventions

1. **Runtime dependencies:** Python 3.10+ standard library only under `src/biotoolkit/`; `pyproject.toml` must keep `dependencies = []`.
2. **Random seed:** whenever randomness is used in the application, tests, generated inputs, benchmarks, or bonus code, initialize the relevant random generator with exactly `42`. Do not use another seed or derive alternative seed values.
3. **Coordinate conventions:**
   - Restriction-site starts returned by `find_sites`, motif starts returned by `nearest_windows`, and motif start vectors passed to `consensus_score` are 1-based.
   - Permutation labels are the integers `1..n`.
   - `most_gc_rich_window` preserves the Lab 1 return convention: its returned start index is 0-based.
   - `reverse(perm, i, j)` uses 1-based inclusive endpoints.
   - Internal Python slicing remains 0-based.
4. **Multisets:** PDP distance collections use `collections.Counter`; using `set` is incorrect because it discards multiplicity.
5. **Determinism:** sort PDP solutions lexicographically. Pipeline reports must have fixed section order, stable formatting, no timestamps, hostnames, or absolute paths, and byte-identical output for identical inputs.
6. **Lab materials:** the Lab 1–7 sheets and model answers are supplied with the project. Students may reuse and adapt them. The project assesses refactoring, integration, interfaces, testing, packaging, documentation, and the live demonstration—not reimplementation of the algorithms from scratch.

---

## 3. Exported Module Signatures & Behavior

The following signatures and return shapes follow the supplied lab model answers. Integration code may format returned values for display but must not silently change the public module APIs.

### 3.1 `biotoolkit.lab1_dna`

- `complement(seq: str) -> str`: Watson–Crick complement using `A↔T` and `C↔G`.
- `reverse_complement(seq: str) -> str`: reverse complement.
- `gc_content(seq: str) -> float`: `(count("G") + count("C")) / len(seq)`; project-level empty-input handling is specified in Section 5.
- `hydrogen_bonds(seq: str) -> int`: 2 bonds per A/T and 3 per G/C.
- `is_palindromic_site(site: str) -> bool`: compares the site with its reverse complement.
- `find_sites(seq: str, site: str) -> list[int]`: all overlapping matches, returned as 1-based start positions.
- `most_gc_rich_window(seq: str, w: int = 20) -> tuple[int, str, float]`: returns `(best_start_0based, selected_window, gc_fraction)`. Ties retain the first maximum.
- `parse_fasta(text: str) -> dict[str, str]`: returns an insertion-ordered dictionary mapping each first-token FASTA header identifier to its concatenated, uppercase sequence.
- `storage_mb(n_bases: int, bits: int = 2) -> float`: computes `n_bases * bits / 8 / 1e6`.

### 3.2 `biotoolkit.lab2_ops`

- `transcribe(dna: str) -> str`: replaces uppercase `T` with `U`, as in the supplied solution. The package must normalize case before calling it when lowercase input is accepted.
- `translate(mrna: str) -> str`: converts U to T, starts translation at the first `ATG`/`AUG`, reads in-frame codons, and stops at the first stop codon or end of complete codons.
- `classify(orig: str, mut: str) -> str`: compares translated original and mutated sequences. Returns one of `Frameshift`, `Silent`, `Nonsense`, or `Missense`, following the supplied Lab 2 decision order. It does **not** classify DNA/RNA/INVALID alphabets.
- `pcr_copies(cycles: int, efficiency: float = 1.0) -> float`: returns `(1 + efficiency) ** cycles`.
- `cycles_needed(target: float, efficiency: float = 1.0) -> int`: returns the smallest nonnegative integer `n` for which `(1 + efficiency) ** n >= target`.
- `digest(seq: str, site: str, cut_offset: int) -> list[str]`: finds overlapping occurrences of `site`, cuts at `site_start_0based + cut_offset`, and returns the resulting fragment **strings** in sequence order. `cut_offset` is a boundary offset from the first base of the recognition site; offset 1 means cut immediately after that first base.

Lab 2 also supplies `copy_sequential(s, n)` and `copy_doubling(s, n)` as exercise functions. Include them in `lab2_ops.py` if the team is integrating the complete Lab 2 solution set; they are not required by the six-stage pipeline.

### 3.3 `biotoolkit.lab3_pdp_brute`

- `delta_multiset(X: list[int]) -> Counter[int]`: counts all pairwise absolute distances.
- `n_from_len(m: int) -> int | None`: returns `n` if `m = n(n-1)/2`; otherwise returns `None`.
- `brute_force_pdp(L: list[int] | Counter[int]) -> list[list[int]]`: returns all point sets matching the distance multiset, with each point set sorted and the solution list sorted lexicographically.
- `mirror(X: list[int]) -> list[int]`: for `w = max(X)`, returns the reflected coordinates `sorted(w - x for x in X)`.

The supplied brute-force implementation does not expose a `return_stats` argument. If the report displays the number of combinations tested, calculate it in the pipeline from the same candidate set and combination count; do not add a different public return shape.

### 3.4 `biotoolkit.lab4_pdp_bb`

- `distances(y: int, X: list[int]) -> Counter[int]`: counts `abs(y - x)` for each point in `X`.
- `partial_digest(L: list[int] | Counter[int]) -> tuple[list[list[int]], dict[str, int]]`: returns `(solutions, stats)`, where `stats` has keys `calls` and `tested`.
- `place(L: Counter[int], X: list[int], w: int, sols: list[list[int]], stats: dict[str, int]) -> None`: recursive helper that mutates the solution list and stats dictionary.
- `spdp(gamma: list[int], lam: list[int]) -> tuple[int, list[tuple[int, int]], list[list[int]]]`: returns `(width, candidate_pairs, valid_maps)`.

For the supplied Lab 4 running vector `L = [2,2,3,3,4,5,6,7,8,10]`, the expected `partial_digest` result contains the two maps `[[0,2,4,7,10], [0,3,6,8,10]]` and statistics `calls = 7`, `tested = 10`.

### 3.5 `biotoolkit.lab5_motif_score`

- `profile(motifs: list[str]) -> dict[str, list[int]]`: base-count profile for A, C, G, T.
- `consensus(motifs: list[str]) -> str`: column-wise most frequent base. The supplied implementation uses `Counter.most_common(1)`; do not assume alphabetical tie-breaking unless the implementation is explicitly adapted and tested.
- `score(motifs: list[str]) -> int`: sum of column-wise maximum counts.
- `info_content(counts: list[int]) -> float`: information content of one column, using the supplied formula.
- `consensus_score(dna: list[str], starts: tuple[int, ...] | list[int], l: int) -> int`: extracts l-mers at 1-based starts and scores them.
- `greedy_motif_search(dna: list[str], l: int) -> list[str]`: returns the selected motif strings, one per input sequence.
- `brute_force_motif(dna: list[str], l: int) -> tuple[tuple[int, ...], int]`: returns `(best_start_vector_1based, best_score)`.

### 3.6 `biotoolkit.lab6_motif_search`

- `hamming(a: str, b: str) -> int`: counts unequal character pairs; valid use requires equal-length strings.
- `total_distance(w: str, dna: list[str]) -> int`: sums, over all DNA strings, the minimum Hamming distance from `w` to any same-length window.
- `brute_force_median(dna: list[str], l: int) -> tuple[str, int]`: returns `(best_median_string, minimum_total_distance)`.
- `nearest_windows(v: str, dna: list[str]) -> list[int]`: returns the 1-based start position of a nearest window in each sequence. Ties use the first occurrence.
- `median_string_bb(dna: list[str], l: int) -> tuple[str, int, int, int]`: returns `(best_median, best_distance, vertices_visited, leaves_examined)`.

### 3.7 `biotoolkit.lab7_rearrangements`

- `reverse(p: tuple[int, ...] | list[int], i: int, j: int) -> tuple[int, ...]`: reverses the 1-based inclusive segment `i..j`.
- `simple_reversal_sort(p: tuple[int, ...] | list[int]) -> list[tuple[tuple[int, int], tuple[int, ...]]]`: returns a sequence of `((i, j), resulting_permutation)` steps. The number of reversals is `len(result)`.
- `bfs_distances(n: int, prefix_only: bool = False) -> dict[tuple[int, ...], int]`: BFS distances from the identity permutation. With `prefix_only=False`, considers all reversals; with `True`, considers prefix reversals only.
- `pancake_sort(p: tuple[int, ...] | list[int]) -> list[int]`: returns the prefix-flip lengths in execution order.

### 3.8 `biotoolkit.pipeline`

`run_pipeline(fasta_text: str, enzyme: str, cut_offset: int = 1, motif_len: int = 4, window: int = 20, permutation: tuple[int, ...] | None = None, input_label: str = "input.fasta") -> str`

- Pure function: receives FASTA text, not a file path.
- `input_label` is display-only and must not contain an absolute path; the CLI passes the basename of the input file.
- `permutation=None` means use the instructor-provided `data/permutation.txt` fixture.
- Returns the complete deterministic six-section report as a string.
- The pipeline converts `digest` fragment strings to lengths for the report and formats `simple_reversal_sort` steps as reversal moves.
- Stage 5 calls `greedy_motif_search` and `brute_force_motif` from Lab 5, and `median_string_bb` from Lab 6.

---

## 4. Interface Dispatch & CLI Mapping

Both interfaces must call the shared module functions; algorithm logic must not be duplicated in the REPL or CLI.

| CLI Subcommand | Required behavior / target functions                                                                               |
| :------------- | :----------------------------------------------------------------------------------------------------------------- |
| `fasta`        | Parse FASTA; display record IDs, lengths, GC content, and optionally the GC-rich window.                           |
| `translate`    | Call `transcribe` and `translate`.                                                                                 |
| `mutate`       | Accept original and mutated sequences; call `lab2_ops.classify(orig, mut)` and print the mutation-effect category. |
| `digest`       | Call `find_sites` and `digest`; display 1-based site positions and fragment lengths.                               |
| `pdp-brute`    | Call `lab3_pdp_brute.brute_force_pdp`.                                                                             |
| `pdp-bb`       | Call `lab4_pdp_bb.partial_digest`; display solutions and both counters.                                            |
| `motif-score`  | Call `profile`, `consensus`, `score`, `info_content`, and/or `consensus_score`.                                    |
| `motif-search` | Call Lab 5 `greedy_motif_search` and `brute_force_motif`, and Lab 6 `brute_force_median` and `median_string_bb`.   |
| `reversals`    | Call `simple_reversal_sort` and `bfs_distances`.                                                                   |
| `pancake`      | Call `pancake_sort`.                                                                                               |
| `pipeline`     | Call `pipeline.run_pipeline`.                                                                                      |

### REPL grammar

The REPL must support:

- `help`, `help <name>`, `ls`, `quit`;
- assignment using `set name = expression`;
- registered function calls with positional arguments;
- string, integer, float, list, and tuple literals;
- references to previously assigned variables.

Use a safe parser/allowlist. Do not use unrestricted `eval`, `exec`, or arbitrary attribute access. Invalid syntax, unknown names, and function errors must produce a concise diagnostic and return to the prompt.

---

## 5. Mandatory Edge-Case Behavior

The supplied lab snippets are compact teaching implementations and do not guard every boundary condition. The package must add validation at module boundaries while preserving the valid-input API and return shapes above.

| Edge case                                     | Required package behavior                                                                                                                                                                                                                             |
| :-------------------------------------------- | :---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Empty DNA sequence                            | `gc_content("") == 0.0`; complement, reverse complement, transcription, and translation return `""`; `find_sites` returns `[]`; `digest` returns `[]`.                                                                                                |
| Lowercase input                               | Normalize to uppercase at the package boundary when accepting lowercase DNA/RNA/FASTA input. Returned sequence strings are uppercase.                                                                                                                 |
| Invalid nucleotide symbols                    | Sequence functions requiring canonical DNA/RNA raise `ValueError` in direct calls; CLI/REPL/pipeline catch it and print a concise diagnostic. `classify` retains its Lab 2 mutation-effect meaning and must not be repurposed as alphabet validation. |
| Empty GC window / window longer than sequence | Return a documented validation error (`ValueError`) rather than an invalid slice.                                                                                                                                                                     |
| FASTA parsing                                 | Ignore blank lines; use the first whitespace-delimited token after `>` as the record ID; reject sequence data before the first header; reject duplicate IDs rather than silently overwrite a record.                                                  |
| Enzyme not found                              | `find_sites` returns `[]`; `digest` returns `[seq]` for a nonempty sequence and `[]` for an empty sequence.                                                                                                                                           |
| Cut offset                                    | Require an integer boundary offset from 1 through `len(site)`; offset 1 cuts after the first recognition-site base.                                                                                                                                   |
| Empty PDP multiset                            | `brute_force_pdp([])` and `partial_digest([])` return `[]` solutions with zero work counters where the stats object is available; they must not call `max([])`.                                                                                       |
| Invalid triangular distance count             | `n_from_len(m)` returns `None`, matching the supplied Lab 3 implementation.                                                                                                                                                                           |
| Unequal Hamming strings                       | `hamming` raises `ValueError`; it must not silently truncate through `zip`.                                                                                                                                                                           |
| Motif longer than shortest DNA sequence       | Motif-search functions raise descriptive `ValueError`; CLI/REPL/pipeline show a clean diagnostic.                                                                                                                                                     |
| Empty or malformed motif collection           | Validate that there is at least one sequence, all sequences are nonempty where required, and all selected motifs have equal lengths.                                                                                                                  |
| Length-1 permutation                          | `simple_reversal_sort((1,)) == []`; `pancake_sort((1,)) == []`; `bfs_distances(1) == {(1,): 0}`.                                                                                                                                                      |
| Invalid permutation                           | Require a permutation of exactly the labels `1..n`; otherwise raise `ValueError`.                                                                                                                                                                     |
| One-point / zero-distance approximation ratio | Report ratio `1.0` when both numerator and denominator are zero.                                                                                                                                                                                      |

---

## 6. Required Randomness Policy

The supplied core lab algorithms are deterministic. If a team introduces randomness for test generation, examples, benchmarking, or a bonus extension, every random generator must be initialized with seed `42`.

Examples:

- `random.seed(42)`
- `rng = random.Random(42)`

Do not use time-based seeds, OS entropy, randomly generated seed values, or derived per-worker seed values. Prefer deterministic work partitioning for parallel implementations. If worker-local randomness is genuinely required, initialize each worker's generator with `42`.

---

## 7. Regression and Integration Requirements

Use `unittest`; `pytest` is not allowed. Tests must assert concrete expected outputs, including:

- Lab 1: complement, reverse complement, GC fraction, restriction-site positions, FASTA dictionary, GC-window tuple.
- Lab 2: transcription, translation, all four mutation classifications, PCR counts/cycles, digest fragment strings and lengths.
- Lab 3: valid and invalid triangular counts, pairwise-distance multiplicities, brute-force maps and mirrors.
- Lab 4: solutions, `calls` and `tested` statistics, SPDP width/pairs/maps.
- Lab 5: profile, consensus, score, information content, consensus score, greedy motifs, brute-force motif start vector.
- Lab 6: Hamming distance, total distance, median string, nearest-window positions, branch-and-bound counters.
- Lab 7: reversal operation, complete reversal-sort trace, BFS distances, pancake flips.
- Integration: REPL and CLI must produce byte-identical reports for identical inputs and options.

The known Lab 4 regression vector is:

```python
L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
solutions, stats = partial_digest(L)
# solutions == [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]]
# stats == {"calls": 7, "tested": 10}
```

For any stochastic test fixture or generated data, use seed `42`.

---

## 8. Student Deliverable

Submit the completed `contract.md` with:

- all team members and component owners;
- the final public function signatures;
- any documented integration adapters;
- indexing and return-value conventions;
- edge-case behavior;
- tests actually executed and their results.

The contract must describe the code that is submitted, not an aspirational or incompatible API.
