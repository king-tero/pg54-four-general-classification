# Maximum four-general sets in PG(5,4) and six-point exchanges

[![Verify the classification](https://github.com/king-tero/pg54-four-general-classification/actions/workflows/verify.yml/badge.svg)](https://github.com/king-tero/pg54-four-general-classification/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25534489.svg)](https://doi.org/10.5281/zenodo.25534489)

**Bernardo Quintero** · [ORCID: 0009-0001-4667-150X](https://orcid.org/0009-0001-4667-150X) · **DOI:** [`10.5281/zenodo.25534489`](https://doi.org/10.5281/zenodo.25534489) · **certXiv:** [certxiv:2612.00166](https://certxiv.org/abs/certxiv:2612.00166)

[Article](classification.pdf) · [LaTeX](classification.tex) · [Intersection distribution](distribution.csv)

How many sets of 21 points in PG(5,4) have no four in a plane? There are two up to projective equivalence. They remain distinct under field automorphisms. One is the classical constacyclic example. The other has a distinguished triangle. These are precisely the two monomial equivalence classes of linear [21,15,5] codes over GF(4).

Any sixteen points of such a set determine the rest. Exchanging six points at a time connects all maximum sets, even when each step has to switch classes. Within the nontransitive class alone the graph splits into components of 98,304 vertices and diameter 12.

## Verification in two stages

Use Python 3.10 or newer, with the standard library only. Run commands at the repository root. The published hashes can be checked on Linux with `sha256sum --strict -c SHA256SUMS`.

### Quick replay

~~~sh
python3 -BO replay.py
~~~

This command takes roughly 11 seconds on the reference machine and requires no compiler. It enumerates the anchored sections from scratch in Python. It checks the extension witnesses and the marked count, verifies the group calculations, inverts the subset moments, and traverses a component both directly and via a quotient. The output of each step must agree with its saved log or CSV file.

The replay uses the **supplied extension lists and subset types**. It cannot exclude an omitted extension or certify the classification of all subsets by itself. This is the job configured in [certxiv.json](certxiv.json). The arguments are computer-assisted and have no proof-assistant formalization.

### Full recomputation

Install a C++20 compiler (`g++` by default, selected by `CXX`). The drivers compile in temporary directories. The following commands also check that the recomputed tables agree with the inputs to the quick replay.

~~~sh
python3 -BO verify.py
python3 -BO search.py --jobs 2
python3 -BO distribution.py --direct
python3 -BO replay.py
~~~

All 18 searches must finish with `EXHAUSTED`. Allow about 12 minutes on two physical cores for the extension searches, plus about two minutes for direct intersection counts. The times are indicative. The full recomputation is also available by manually dispatching the verification workflow.

| Article | Files | What to check |
| --- | --- | --- |
| Models | [model.py](model.py), [verify.py](verify.py), [classes.json](classes.json) | The 5,985 minor witnesses, both changes of coordinates, the constacyclic generator and Hermitian Gram ranks |
| Sections | [classify_independent.cpp](classify_independent.cpp), [geometry.py](geometry.py), [sections.json](sections.json) | The C++ census, the partition into nine anchored classes and the normalization maps |
| Extensions | [search.py](search.py), [enumerate.cpp](enumerate.cpp), [enumerate_affine.cpp](enumerate_affine.cpp) | Both searches compare every sorted row against [ref/](ref/). The six cases with no extensions use the empty list |
| Markings | [verify.py](verify.py) | The total 6,894,720 counts anchored images **meeting the fixed hyperplane in nine points** |
| Intersections | [intersections.cpp](intersections.cpp), [distribution.py](distribution.py) | Regenerate 53,797 nonempty types, compare with [the compressed table](ref/subset_types.csv.gz), invert moments and check divisibility |
| Large intersections | [orbits.py](orbits.py), [extensions.cpp](extensions.cpp) | The `--direct` option checks sizes 12 through 20 independently. [First](direct0.log) and [second](direct1.log) raw logs also give exchange examples |
| Exchanges | [exchanges.py](exchanges.py), [components.py](components.py), [walk.py](walk.py) | Stabilizer chain, local grids, connectivity, kernel, levels and a second breadth-first search on actual sets |

The two source classes are encoded as 0 (A) and 1 (B). In [distribution.csv](distribution.csv) the first letter denotes the fixed set. Each column counts distinct images of the moving set. The digit convention for points appears in Section 1 of the article.

Compile [classification.tex](classification.tex) with three pdfLaTeX passes. Use a separate output directory. The release used `SOURCE_DATE_EPOCH=1797897600`. The [software license](LICENSE) is Apache-2.0. See [CITATION.cff](CITATION.cff) for attribution.

AI assisted the research, implementation and writing.
