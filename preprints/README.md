# Preprints

[Manuscript index](../CONTENTS.md) · [History](../history.md)

Each edition has its own directory named `Title-in-words-Month-Day-Year/`.

| Path | Contents |
| --- | --- |
| `paper.pdf` | Typeset manuscript |
| `README.md` | Summary, edition date, build instructions, and BibTeX citation |
| `build/main.tex` | LaTeX entry point |
| `anc/` | Optional data and verification scripts |

For a self-contained pdfLaTeX manuscript, run the following from its edition directory.

```sh
cd build
latexmk -pdf -halt-on-error -interaction=nonstopmode main.tex
cp main.pdf ../paper.pdf
```

For a revision, keep the previous edition and link the two versions in their README files.
