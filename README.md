# A sharp threshold for mixed norms in Lebesgue spaces

Willy Nilsson · December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](references.bib)

The coarse and uniform embedding threshold for the mixed norms in Theorem 1 is q = 2p/r. In particular neither type of embedding of ℓ₂(ℓ₁) into Lq exists for 2 < q < 4. See [Naor and Schechtman, Question 2](https://www.numdam.org/item/10.5802/aif.3032.pdf#page=19).

## Scope of verification

The proof is written. The local mean argument gives nonembedding independently of the finite trigonometric approximation. That refinement yields coefficient one for exact distances. Only the two-level sources with inner exponent at most two and strictly smaller than the outer exponent are covered.

- `verify.py` checks finite array geometry, the exclusion spectrum, median and conditional identities, a cubic comparison and negative controls. It does not check analytic convergence or the infinite-dimensional consequences.

## Reproduction

Use Python 3.12 with the standard library, pdfLaTeX, and a TeX installation with Latin Modern, microtype and titlesec. Run from this directory.

```sh
set -e
python3.12 -IB verify.py
mkdir -p build
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
done
```

The rebuilt document is `build/paper.pdf`. TeX writes timestamps, so identical content can produce different file hashes.

## Sources and contributions

The earlier [project manuscript](https://github.com/WillyNilsson/ResearchReplay/blob/1a49df7b61e5cb1547ee68a9116ca8ecd73f6e8c/banach-geometry/source/mixed.tex#L360-L462) contains a version of this result. This paper isolates the function target and replaces a continuous Fourier integral by a finite approximation.

Willy Nilsson directed the research. OpenAI ChatGPT and Codex contributed substantially to the mathematical arguments, writing, review and checks. No historical priority or peer review is claimed.
