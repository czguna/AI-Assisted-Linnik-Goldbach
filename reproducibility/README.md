# Reproducing the draft

Run the following from the extracted package root using Python 3.9 or later. The finite certificates use the standard library and exact rational calculations. Leave assertions enabled.

~~~sh
python -B reproducibility/verify-checksums.py
python -B certificates/six-power-stage-parameters.py --eta .786765
python -B certificates/six-power-stage-parameters.py --eta .786764259838078240
python -B certificates/six-power-energy-good-revised-certificate.py
~~~

The parameter entry point tests a fixed numerical example and an explicit general parameter rule. The reflection entry point verifies 8192 rows per direction, 284 accepted phase intervals, 659 moduli, the cyclic reflection and the 2048-band budget. Imports are relative to each source file. Some printed values concern historical research diagnostics. The [certificate directory](../certificates/) describes the trust boundary.

## PDF

From the package root:

~~~sh
cd preprints
tectonic --untrusted short-shift.tex
~~~

The first Tectonic build may require downloading the public TeX bundle. Subsequent builds can use the cache. This is a conventional article with BibTeX. A TeX Live build can use latexmk with PDF output. Typesetting can vary by TeX toolchain and timestamps. The manifest checks the included PDF bytes.

## Lean

Start from the package root and use Elan to select the pinned toolchain:

~~~sh
cd formalization
lake env lean --version
lake exe cache get
lake env lean six-power-energy-good-revised-finite.lean
~~~

The lock is Lean 4.36.0 with Mathlib at fc4f59e577feb1a4956671bc04ac18aaaf8cd842. Dependency installation may use the network. The module evaluates its axiom report on each of twelve named finite statements. Usual results list propext, Classical.choice and Quot.sound. See [verification scope](../formalization/README.md).

## Release materials

The [release notes](github-release-v1.0-draft.md) and [release fields](github-release-v1.0-draft.json) document the GitHub pre-release. The [Zenodo fields](zenodo-metadata.draft.json) are reserved for a separate deposit. The repository and its GitHub release are citable by URL.

Sources are identified through the [bibliography](../preprints/references.bib), [source locators](../proofs/source-locators.md) and [artifact provenance](provenance.md).
