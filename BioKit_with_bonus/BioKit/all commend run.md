تمام. دي قائمة عملية بكل الأوامر والـ Functions المتاحة في REPL عندك، مكتوبة بصيغة تقدر تعملها Copy/Paste وتجربها مباشرة.

هقسمها حسب المجال، وكل مثال مستقل عن التاني إلا لو وضحت إنه بيعتمد على متغير سابق.

# 1. REPL Basic Commands

```python
help
help gc_content
ls
set dna = "ATGCCGTA"
quit
```

# 2. Lab 1 – DNA Operations

```python
set dna = "ATGCCGTA"

complement(dna)

reverse_complement(dna)

gc_content(dna)

hydrogen_bonds(dna)

is_palindromic_site("GAATTC")

find_sites(dna, "GC")

most_gc_rich_window(dna, 4)

storage_mb(1000)

parse_fasta(">seq1\nATGC\n>seq2\nGGCC")

fasta("data/example.fasta")

read_file("data/example.fasta")
```

# 3. Lab 2 – Molecular Biology

```python
set dna = "ATGGCTTAA"

transcribe(dna)

set mrna = "AUGGCCUAA"

translate(mrna)

mutate("ATGGCT", "ATGGCC")

classify("ATGGCT", "ATGGCC")

pcr_copies(5)

pcr_copies(5, 0.9)

cycles_needed(100, 0.9)

digest("GAATTCGAATTC", "GAATTC", 1)

copy_sequential("DNA", 3)

copy_doubling("DNA", 3)
```

# 4. Lab 3 – Partial Digest Problem

```python
set X = [0, 2, 4, 7]

delta_multiset(X)

distances(7, X)

n_from_len(6)

mirror(X)

brute_force_pdp([2, 2, 3, 3, 4, 5])

brute_force_pdp_stats([2, 2, 3, 3, 4, 5])

brute_force_pdp([2, 2, 3, 3, 4, 5], 2)
```

# 5. Lab 4 – Partial Digest Algorithms

```python
set L = [2, 2, 3, 3, 4, 5]

partial_digest(L)

pdp_bb(L)

pdp_brute(L)

spdp([0, 2, 4, 7], [2, 2, 3, 3, 4, 5])
```

# 6. Lab 5 – Motif Scoring & Search

```python
set motifs = ["ATG", "ATC", "ATA"]

profile(motifs)

consensus(motifs)

score(motifs)

info_content([2, 1, 0, 1])

set dna_list = ["ATGCG", "ATGCC", "ATGCA"]

consensus_score(dna_list, [1, 1, 1], 3)

motif_score(dna_list, [1, 1, 1], 3)

greedy_motif_search(dna_list, 3)

brute_force_motif(dna_list, 3)

motif_search(dna_list, 3)
```

# 7. Lab 6 – Median String Problem

```python
set sequences = ["ATGCG", "ATGCC", "ATGCA"]

hamming("ATGC", "ATCC")

total_distance("ATG", sequences)

nearest_windows("ATG", sequences)

brute_force_median(sequences, 3)

median_string_bb(sequences, 3)
```

# 8. Lab 7 – Genome Rearrangements

```python
set permutation = [3, 1, 2]

reverse(permutation, 1, 2)

reversals(permutation)

simple_reversal_sort(permutation)

pancake(permutation)

pancake_sort(permutation)

bfs_distances(3)
```

# 9. Pipeline

```python
pipeline("data/example.fasta", "GAATTC")
```

مع Parameters إضافية:

```python
pipeline(
    "data/example.fasta",
    "GAATTC",
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation=[3, 1, 2],
    out="report.txt"
)
```

الـ Pipeline بتنفذ مراحل التحليل الستة وبتكتب التقرير في `report.txt`.

---

## 10. أهم أوامر أنصحك تجربها بنفسك

لو وقتك محدود قبل المناقشة، ركز على المجموعة دي:

| Function | بتعمل إيه؟ |
|---|---|
| `gc_content()` | حساب GC Content |
| `reverse_complement()` | تكوين الشريط المكمل المعكوس |
| `translate()` | تحويل mRNA إلى Protein |
| `mutate()` | تصنيف Mutation |
| `digest()` | محاكاة Restriction Enzyme |
| `pcr_copies()` | حساب PCR Copies |
| `partial_digest()` | حل Partial Digest |
| `brute_force_pdp()` | الحل باستخدام Brute Force |
| `greedy_motif_search()` | البحث عن Motifs |
| `median_string_bb()` | Median String باستخدام Branch & Bound |
| `pancake_sort()` | Pancake Sorting |
| `pipeline()` | تشغيل مراحل التحليل بالكامل |

**ملحوظة:** الأمثلة مكتوبة وفق الـ Function signatures في المشروع. بعض الأوامر، خصوصًا `fasta()` و`pipeline()`، محتاجة ملفات موجودة فعلًا في المسار المحدد.