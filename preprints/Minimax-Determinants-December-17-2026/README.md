# [Minimax determinants under entry rearrangement](paper.pdf)

XBribo · December 17, 2026 edition · [Minimax determinants](../../CONTENTS.md#family-002)

The order-three minimax determinant is determined exactly, certifying [Orrick’s candidate](https://mathoverflow.net/a/84070) for [Bacher’s question](https://mathoverflow.net/q/82721). The paper gives a(4) ≤ 2/25 and a(5) ≤ 261/26624, and classifies the supports of the sorted second differences at the first four critical break counts.

See the [companion proofs](companion/proof-volume.pdf) and the [critical-layer case analyses](companion/critical-layers.pdf).

## Manuscript files

Build the [LaTeX source](build/main.tex) with pdfLaTeX and latexmk:

```sh
cd build
latexmk -pdf -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
cp main.pdf ../paper.pdf
```

## Verification

See the [verification notes](verification/README.md) for commands and scope.

## Citation

```bibtex
@misc{XBribo:Minimax-Determinants-December-17-2026,
  author = {{XBribo}},
  title = {{Minimax determinants under entry rearrangement}},
  howpublished = {Preprint},
  year = {2026},
  url = {https://github.com/XBribo/math/blob/main/preprints/Minimax-Determinants-December-17-2026/paper.pdf}
}
```
