# Sources, scope and credit

[Article](paper.pdf) · [Companion](eighty-one.pdf) · [README](README.md)

## What is being counted

We vary three symmetric blocks freely. A lattice in a profile with several sign classes automatically has discrete projections, so it admits the rational splitting used in the proof. Its profile records squared lengths with multiplicities at **every** such metric. Members are compared in the same coordinates and identified only by whole-block signs. Types of profiles admit simultaneous basis changes and relabelling. The independent count of finite subgroups is in fixed coordinates. These three counts answer different questions.

The individual-metric results concern the ordinary Laplace spectrum on functions. They allow arbitrary real flat tori of the same dimension. They use the frequency lattice, dual to the period lattice. The compact example in the companion uses the same congruences as the opening of the article. Its inverse calculation, including the classification of solutions from 77 entries, does not use the classification or the large integral metrics in the main table.

## Earlier work

- [Nilsson, Rowlett and Rydell](https://doi.org/10.1090/bull/1770) give background on the inverse spectral problem for flat tori.
- [Mårdby, Rowlett and Rydell](https://doi.org/10.1090/proc/17579) give a six-dimensional isospectral triple. The earlier preprint [Four isospectral flat tori in dimension five and eight in dimension six](https://doi.org/10.5281/zenodo.25618718) gives larger examples. Existence of several examples at one spectrum is different from determining every competitor or every family with three free blocks.
- For the operator terminology see [Bračič and Kuzma](https://doi.org/10.1016/j.laa.2008.07.024). The algebraic list in Table 1 is a binary instance of [de Seguins Pazzis, Theorem 6.1 and Lemma 6.2](https://arxiv.org/pdf/1407.4077#page=52). In particular the five rows in the article do not constitute a new classification of operator spaces.
- The three-subspace decomposition used to count binary factors is classical. See S. Brenner, *Endomorphism algebras of vector spaces with distinguished sets of subspaces*, Journal of Algebra 6 (1967), 100–114, especially pp. 109–110, as cited in [Lorand and Weinstein, note 6](https://sigma-journal.com/2015/072/sigma15-072.pdf#page=9). A short proof of the needed case is included.

Grok’s earlier internal proof of the period bound covered one member by its intersections with the sign images of another, and it already gave the statement used here for stable projections. A shorter argument in an earlier draft of this article had a gap in that case. Fable522 found the gap, supplied another proof and showed how multiplicity forces discrete projections. Lemma 5 of the article is a different, direct argument in the quotient by the lattice. It treats only the stable case and uses a second sign class; Sections 6–8 treat an unstable projection. Fable522 and L-Fable checked Lemma 5. These checks are internal AI reviews. The article proves the lattice assertions directly. It treats the lift data, the exceptional period, the residual factors and the recovery from one ordinary spectrum. A related preprint by the author, [*The dimension of the isospectral locus for flat tori*](https://doi.org/10.5281/zenodo.25654755), treats large families and a different sufficient finite construction. It is not a prerequisite. The construction here uses only the two periods in this classification and includes an explicit list bound.

## Research record

The examples are given by exact matrices and congruences. Exploratory numerical choices of parameters are not used as evidence of uniqueness. The [inverse reader](recover.py) accepts the list as its only data. The [realization check](quartet.py) uses explicit models to identify the inverse output and verify sharpness. It reuses the inverse reader. A separate Grok calculation recovered the four centres from the 81-entry list and tested a full interval of deformations. That observation motivated the shorter input. The [interval reader](intervals.py) works from 77 entries and shares exact arithmetic and pair tests with the first reader. The [comparison program](distinguish.py) computes the moving lengths and checks all crossings. The proofs include the sharp bounds and their examples. These programs share code and form part of a single internal research effort.

The [direct enumeration of three-plane flags](planes.py) and [small pencil count](operators.py) use separate descriptions and require no model generator. The [literal length calculation](lengths.py) reads the stored examples, independently of the polynomial counts in [spectra.py](spectra.py).

The author, bigjokker, used AI assistants including OpenAI Codex, Claude, Opus, L-Fable, Fable522 and Grok for research, proofs, code, testing, drafting and internal review. The mathematical arguments and reproducible checks are supplied for inspection. There is no independent human referee report for this edition. External works remain under their own terms.
