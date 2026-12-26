# Verification guide

[Overview](README.md) · [Main paper](paper.pdf) · [81-entry proof](eighty-one.pdf) · [What is new](SOURCES.md)

Use a clean extraction. In a terminal change to the directory containing this guide. All commands use Python 3.11 or later and only the standard library. If your Python command is `python3` or `py -3`, change the executable accordingly. The programs print their results and do not need to write in the archive. The `-I` and `-B` options isolate the interpreter and suppress bytecode caches.

## 1. One command

```text
python -I -B check.py --full
```

Expected output

```text
PASS 27 file hashes
PASS inverse, 39 nodes, 10 intervals, 4 matrices
PASS quartet, four distinct angles, cutoff 81
PASS 77 entries, four complete intervals and four matching centres
PASS 1904 comparisons, sharp cutoffs 99 and 173
PASS operators
PASS planes
PASS duality
PASS census
PASS spectra
PASS lengths
PASS two integral examples and their finite lists
```

Omitting `--full` gives the first five lines. Any failed check stops the command with a nonzero exit code. If the first line is missing, run `python -I -B audit.py` to check the file list in [SHA256SUMS](SHA256SUMS) and the 27 individual hashes. A failure can mean changed line endings, an incomplete copy or an edited input. The manifest checks the listed contents relative to the supplied digest file. It does not authenticate who supplied the archive. It checks only the listed files, so a file added to the folder is not reported, and it accepts either line ending in SHA256SUMS itself.

## 2. The 81-entry proof

The [input](prefix.txt) is a compressed list. The program reads its first forty values as a multiset of opposite pairs and its last value as the strict boundary. In positive eigenvalue units, duplicate every occurrence before the boundary, append one copy of the boundary and multiply by 4π². Never deduplicate.

```text
python -I -B recover.py
```

Expected output

```text
reached                1 1 6 6 4 14 7
completed rows         0 1 6 7 4 22 28
intervals              0 0 0 0 0 0 10
trace exclusions       0 0 0 0 0 0 3
Terminal matrices 4
   144 284 230 110 14
   148 288 238 106 18
   152 276 230 22 118
   156 280 238 26 114
First column below the diagonal of twice each Gram, in basis order.
```

The seven columns count ranks 0 to 6. In [the argument](eighty-one.pdf#page=4) each row comes from the next shortest vector outside the current subgroup. The pair test uses unused lengths for the two translates. If neither is known below the cutoff, the unknown product can occupy a whole real interval. The endpoint calculation retains every such interval of positive width. It uses equality of the labelled coefficient-vector lists and affine dependence of each length. The final trace test rules out an unseen extension of a full-rank subgroup.

Use `python -I -B recover.py --json` to inspect the lower triangles in `grams2`, the ten `interval_records` and the depth-first `visited` rows. Matrix entries here are **twice** the inner products. To recover an entire node from the rows, keep a stack, truncate it to rank k−1 on visiting rank k, and append the displayed row. The empty node initializes the stack. All ten nondegenerate intervals are [−8, 8]. Two have no excess pair. Both still lack the length 829 and have trace 2820, so the covering bound is 705.

```text
python -I -B quartet.py
```

Expected output

```text
 c  d   doubled inner product    slopes at the next length
 0  1     148                    [-1, 1]
 0  3     144                    [-1, 1]
 2  3     156                    [-1, 1]
 2  1     152                    [-1, 1]
PASS  40 opposite pairs below 1088 and four pairs there. Four distinct classes.
```

The [model reader](quartet.py) takes the six ambient coordinate vectors as **rows**. Its membership equations give index 64. It enumerates the sign sums modulo four and checks all four matrices against the output of the inverse calculation. Use `python -I -B quartet.py --json` to see the actual basis rows, Gram products and slopes. The `moving` field omits zero slopes. At 1088 two further opposite pairs have zero slope. Every earlier pair has slope zero, as also shown in [Section 8](eighty-one.pdf#page=8).

### From just 77 observations

```text
python -I -B intervals.py
```

Expected output

```text
rank          0 1 2 3 4 5 6
completed     0 1 6 10 20 29 49
segments      0 0 0 0 0 2 34
rectangles    0 0 0 0 0 0 6
excess        0 0 0 1 4 8 26
reached       1 1 6 9 16 21 23
missing       0 0 0 0 0 0 19
angle 144, final product in [-32,32] (doubled)
angle 148, final product in [-40,24] (doubled)
angle 152, final product in [-32,32] (doubled)
angle 156, final product in [-40,24] (doubled)
```

The [short-input reader](intervals.py) takes 38 numbers as opposite pairs followed by one copy of 1056. It ignores the rest of the input and uses the square completion, vector enumeration and pair test in [recover.py](recover.py). The file can end immediately after that first 1056 when running this reader separately. This calculation includes two-dimensional rectangles of possible products. It checks equality of the **labelled** strict lists at every corner. A missing dependence test or a moving list would halt the calculation. The `segments` and `rectangles` rows are included in `completed`. In the last four lines, and in the `angle` key of `quartet.py --json`, the number is the doubled inner product 2⟨v₁, v₂⟩ that labels the class, not an angle in degrees.

Run `python -I -B intervals.py --json` for the matrices of all completed boxes and their decisions, including the initial empty matrix. An interval in any slot is encoded as a two-element array. The four terminal boxes have one free entry each. The quick check compares their midpoints with all four matrices from the longer input.

```text
python -I -B distinguish.py
```

Expected output

```text
Four intervals, common ordinary determinant 4375283518144512 -471272739840 -4989035520
77 fixed pairs and five moving pairs in common
68 parameter tests, 1904 comparisons
Sharp observations 81 for the centre, 99 for volume, 173 for full spectra
```

The [comparison program](distinguish.py) enumerates integer vectors up to sign through 1281 at each end and tests the full table of affine terms on [page 8](eighty-one.pdf#page=8). Run with `--json` to see the constant terms, moving terms, four sets of extra terms and the breakpoints in `sweep.events`. Each label [a, b] represents one opposite pair at squared length a + bs. Add multiplicities at a crossing and omit terms above 1281. In the constant-term count, 77 counts **pairs**. It has no role in defining the 77 **observations** used in the inverse calculation.

As an independent way to compare those terms, the program takes the union of the eight lists at the two possible signs of the parameter. It tests every breakpoint with positive absolute parameter and one midpoint per gap. With the cutoff included, order, ties and membership cannot change inside a gap. It also checks the determinant formula and witnesses for sharpness in [Sections 9–10](eighty-one.pdf#page=9).

## 3. The family argument

These independent finite calculations test different steps of a proof that works for arbitrary block sizes. The programs without options, `audit.py`, `operators.py`, `planes.py` and `duality.py`, refuse any argument with exit code 2, and `--help` describes each program.

```text
python -I -B operators.py
python -I -B planes.py
```

- [operators.py](operators.py) enumerates reduced two-dimensional binary operator spaces in effective dimensions 2 and 3. It counts all selectors and checks the sizes of the change-of-basis orbits against the five representatives. The expected sizes are 9, 2, 168, 168 and 3528. The dimension bound is proved in [Sections 12–14](paper.pdf#page=12).
- [planes.py](planes.py) enumerates flags and all lifts for three planes modulo four. It finds 630784 subgroups with full projections and 163216 profiles in fixed coordinates. It compares sign orbits using low and high bits with the carries from the chosen low lifts. The five orbits of flags supporting multiple profiles have sizes 72, 162, 216, 216 and 324. This comparison omits the separate period-eight case by design.

```text
python -I -B models.py
python -I -B duality.py
python -I -B census.py --blocks 2 2 2
```

- [models.py](models.py) constructs upper triangular row bases for all 18 small models. The two bits of A and E record a kernel coordinate and an obstructed pure lift, in that order. For C or D the digit counts the added coordinates. Try `python -I -B models.py F` for the pair of period eight.
- [duality.py](duality.py) constructs each normalized dual by triangular solves. It checks the effective ranks and bits and dualizes twice. It tries all choices of signs for the remaining members with the first fixed. The expected numbers with a common index-two intersection are 4, 3, 3, 3, 2 and 2 for A through F.
- [census.py](census.py) combines the model data with all binary remainders at three specified block dimensions. At (2,2,2) the A through F counts are 9,1,1,1,0,3 with labels and 3,1,1,1,0,1 up to permutation. Without options it prints the multiple types through total rank ten. The displayed input limit of 24 on the sum of the block dimensions keeps this utility bounded.

## 4. The individual integral metrics

```text
python -I -B spectra.py
python -I -B lengths.py
```

The first program checks sign balance, sign inequivalence, the change of projected coordinates to a pure frame, the permitted pairs of squares, and the [table of sufficient bounds](paper.pdf#page=31) by polynomial multiplication. The second enumerates actual vectors from the two stored examples. Its expected output is

```text
B 4 members, 9319 distinct below H, 23157 positive entries with the next one
F 2 members, 19069 distinct below H, 45381 positive entries with the next one
PASS
```

In [examples.json](examples.json), `row_bases` are in the original projected coordinates. The rows of `frame` are bases for the pure intersections. The rows of each `normalized_bases` matrix A use the new coordinates, and the corresponding member Gram matrix is A G Aᵀ with G given by `ambient`. These Grams use ordinary inner products. The doubled convention belongs only to the 81-entry computation.

Use `python -I -B spectra.py --model B` and `python -I -B spectra.py --model F` to regenerate the two objects by name. `python -I -B lengths.py --list B` or `--list F` prints the full list of positive squared lengths in JSON. Expect many digits. Each includes both signs and the first value above the cutoff. The bound for model B and the sharp 81-entry example belong to different metrics.

**Where proof is needed.** The programs confirm the displayed examples. The upper bound on arbitrary real competitors comes from the lifting and matching argument in [Sections 26–30](paper.pdf#page=26). Enumerating the examples alone could only give lower bounds. The companion exhausts the shorter input in [Sections 4–7](eighty-one.pdf#page=4) and compares the solutions in [Sections 8–10](eighty-one.pdf#page=8).

## 5. Rebuilding the PDFs

Copy [paper.tex](paper.tex) and [eighty-one.tex](eighty-one.tex) to an empty directory. Run `tectonic paper.tex` and `tectonic eighty-one.tex`. The reference build uses Tectonic 0.17.0, UTC and `SOURCE_DATE_EPOCH=1798243200`. To rebuild offline with a populated TeX cache, use `tectonic --only-cached --keep-logs paper.tex` and the same options for `eighty-one.tex`. Different engines, cached bundles, fonts or timestamps may give different PDF bytes. Neither PDF is needed as an input for the mathematical programs.
