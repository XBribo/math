# [Congruence exponents in factorizations of exponential integers](paper.pdf)

XBribo · December 18, 2026 edition · [Exponential factorizations](../../CONTENTS.md#family-001)

Under the truncated Vojta inequality, the paper characterizes when shifted-factor valuations and repeated prime divisors have uniformly sublinear cost. It classifies the dyadic exceptions and their exact slopes. The effective inequality gives a computable periodic profile for factorizations with fixed shifts, and proves that the normalized local valuations synchronize at primes dividing the base.

See [Theorem A and the effective form of truncated Vojta](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) for the input used in the paper.

## Manuscript files

Build the [LaTeX source](build/main.tex) with pdfLaTeX and latexmk:

```sh
cd build
latexmk -pdf -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
cp main.pdf ../paper.pdf
```

## Citation

```bibtex
@misc{XBribo:Exponential-Factorizations-December-18-2026,
  author = {{XBribo}},
  title = {{Congruence exponents in factorizations of exponential integers}},
  howpublished = {Preprint},
  year = {2026},
  url = {https://github.com/XBribo/math/blob/main/preprints/Exponential-Factorizations-December-18-2026/paper.pdf}
}
```
