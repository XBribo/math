# [Simultaneous extraction of power sums and optimal polynomial recovery in arbitrary radices](paper.pdf)

Yu-Ming Wang and Zhong-Ze Yuan · December 17, 2026 edition · [Power sums](../../CONTENTS.md#family-003)

For fixed parameters, the least polynomial degree depends on factorial divisibility and the available inputs. A highest-digit correction can raise the degree or preclude recovery even without a collision modulo the full binary factor. Changing the exponent parameter can change the degree but cannot restore a missing decoder.

## Manuscript files

Build the [LaTeX source](build/main.tex) with pdfLaTeX and latexmk.

```sh
cd build
latexmk -pdf -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
cp main.pdf ../paper.pdf
```

The supplied PDF was built with Tectonic 0.17.0. To use the same engine, run `tectonic main.tex` in `build/` and copy the resulting PDF as above. The bibliography is included in the source.

## Verification

Run both checks from the manuscript directory with Python 3.9 or later and assertions enabled. They use only the standard library.

```sh
python3 -B verification/verify_degree.py
python3 -B verification/verify_ranges.py
```

The first script checks 3,049 degree comparisons. The second enumerates all admissible inputs for 3,699 parameter choices and checks Examples 5.7 and 5.8. These are finite tests of the multiset results in Section 5.

## Citation

```bibtex
@misc{WangYuan:Power-Sum-Recovery-December-17-2026,
  author = {Wang, Yu-Ming and Yuan, Zhong-Ze},
  title = {{Simultaneous extraction of power sums and optimal polynomial recovery in arbitrary radices}},
  howpublished = {Preprint},
  year = {2026},
  url = {https://github.com/XBribo/math/blob/main/preprints/Power-Sum-Recovery-December-17-2026/paper.pdf}
}
```
