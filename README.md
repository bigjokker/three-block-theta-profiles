# Three free blocks in the spectra of flat tori

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25656249.svg)](https://doi.org/10.5281/zenodo.25656249)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Read the article](paper.pdf) · [Four flat six-tori from 81 eigenvalues](eighty-one.pdf) · [Verification](VERIFY.md) · [Sources and scope](SOURCES.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

## A listening experiment

You hear the first 81 positive eigenvalues of a flat six-dimensional torus. How many shapes fit? For [this list](prefix.txt) the answer is **exactly four**. Even all the remaining eigenvalues cannot distinguish them. With just the first 80 the volume can still vary continuously.

How does the ambiguity disappear? With only the first 77 observations, every solution lies on one of **four closed intervals**. The next three entries are forced. The 81st picks out the distance from the midpoint. Away from the midpoints, the eight possible shapes at that distance have eight different spectra. On these intervals, 99 entries always recover the volume and 173 recover the full spectrum. Each bound has an example showing why one fewer entry can fail.

The [companion](eighty-one.pdf) gives the input on its first page. The numbers are eigenvalues divided by 4π², with repetitions. To expand the text file, write **each of its first forty entries twice** and the final 1088 once. Keep the array order, including all repeated entries. The multiplicity at 1088 is unknown to the listener.

To try the reconstruction without inspecting any of the four examples, unpack the archive and run the following command from its directory, using Python 3.11 or later.

```text
python -I -B recover.py
```

The program uses only the standard library and the list. It returns four lower triangles in its `--json` output. Its short display shows the first column below the diagonal in each doubled Gram matrix. The first numbers, 144, 148, 152 and 156, are doubled inner products 2⟨v₁, v₂⟩ of the two shortest basis vectors, whose lengths are common to all four lattices. They give four different angles between the two shortest directions.

For the shorter problem, run `python -I -B intervals.py`. It reads only the first 39 numbers of the compressed file. The proof starts on [page 4](eighty-one.pdf#page=4). Run `python -I -B distinguish.py` to test the sharp bounds on the solutions. The complete list formula on [page 8](eighty-one.pdf#page=8) lets you compare parameters with pencil and paper.

For an additional check, run `python -I -B check.py`. This verifies the file hashes and compares the reconstruction with four explicit lattices, including their full length identity and the deformation witnessing sharpness. Run `python -I -B check.py --full` to include the larger computations in the article. No network service, solver or TeX installation is needed.

## The general question

Split space into three summands. Allow every entry of the metric on each summand to vary, keeping the summands perpendicular. Each lattice gives an entire family of length lists. A **profile** is such a family, for all three block metrics together.

The [main article](paper.pdf) classifies all common profiles with more than one class. Several classes already force discrete block projections ([Section 4](paper.pdf#page=4)), so the rational splitting used in the proof is automatic. A profile of a lattice with a non-discrete block projection has a single class. Within a profile the only identifications are the independent signs on the three summands. There are **one, two or four** classes. For each multiple profile we give a small model and a remaining factor defined modulo two. The 18 small models include one quartet and a pair requiring modulus eight. When each block is a plane there are six types of pairs and one quartet up to simultaneous changes of bases and relabelling. Three different counts appear: such types; sign classes of subgroups in fixed coordinates (for three planes modulo four, 5,400 pairs and 72 quartets among 630,784 subgroups); and ordinary isometry classes at a single metric. [Section 32](paper.pdf#page=32) keeps them apart.

* [Sections 1–4](paper.pdf#page=1) give a concrete quartet and explain the counting conventions.
* [Sections 5–20](paper.pdf#page=5) prove the classification, including the lifting argument and a formula for labelled counts.
* [Sections 21–22](paper.pdf#page=21) identify a common subgroup of index two and give the effect of passing to dual lattices.
* [Sections 23–30](paper.pdf#page=23) recover the same number of ordinary isometry classes at individual metrics, allowing arbitrary real competitors in the given dimension.
* [Sections 31–33](paper.pdf#page=31) give exact examples, program outputs and references.

The bound of four concerns a whole family of identities. It gives no upper bound of four for arbitrary isospectral flat tori. The individual metrics in the paper are chosen so that the family controls every competitor. The [companion](eighty-one.pdf) has its own proof at a much smaller metric and an exact minimum number of observations for that spectrum.

## Reading and reuse

The [verification guide](VERIFY.md) separates the short computation needed by the companion, the classification checks and the exact integral examples. The proofs of the general theorems can be read without running the programs. The [article source](paper.tex), [companion source](eighty-one.tex) and [two stored examples](examples.json) are included.

Prepared with AI assistance and internal checks. This edition has no independent human referee report. The verification guide explains what the computations establish. The software is MIT licensed and the articles, data and guides are CC BY 4.0.
