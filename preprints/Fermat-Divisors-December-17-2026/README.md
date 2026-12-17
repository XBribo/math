# [Congruence exponents of divisors of Fermat numbers](paper.pdf)

XBribo · December 17, 2026 edition · [Fermat numbers](../../CONTENTS.md#family-001)

For each η &gt; 0 and all sufficiently large <i>n</i>, every proper nonunit divisor <i>D</i> of <i>F</i><sub><i>n</i></sub> satisfies <i>v</i><sub>2</sub>(<i>D</i>−1) ≤ (5/21 + η)2<sup><i>n</i></sup>, using the integer <i>abc</i> theorem. The paper also bounds the smaller factor, gives a finite sieve for deficit 4, and describes the boundary for other bases.

See [Theorem A of the cited integer <i>abc</i> preprint](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-abc-conjecture-December-11-2026/paper.pdf).

## Manuscript files

Build the [LaTeX source](build/main.tex) with pdfLaTeX and latexmk:

```sh
cd build
latexmk -pdf -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
cp main.pdf ../paper.pdf
```

## Verification

From the manuscript directory, run the standard-library check for the thirteen rows of the finite sieve in Proposition 5.1.

```sh
python3 -B verification/verify_sieve.py
```

This checks the finite sieve only. The asymptotic bound is proved in the paper.

## Citation

```bibtex
@misc{XBribo:Fermat-Divisors-December-17-2026,
  author = {{XBribo}},
  title = {{Congruence exponents of divisors of Fermat numbers}},
  howpublished = {Preprint},
  year = {2026},
  url = {https://github.com/XBribo/math/blob/main/preprints/Fermat-Divisors-December-17-2026/paper.pdf}
}
```
