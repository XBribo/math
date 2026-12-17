# Complete order-five proof supplement

- `a5-fallback-body.tex` proves the analytic fallback estimates: terminal paths and exceptional masks, two-level ladder slopes, centered convolution gains, and Schur/coarea bounds.
- `a5-angular-body.tex` adds the strict-Hall angular refinement and the exact union bound. It references the fallback fragment.
- `a5-angular-standalone.tex` includes both fragments in a standalone article; input both fragments in this order to incorporate the result into a main article.
- `verify_a5_angular.js` reconstructs all masks, fallback numerators, grid upper values, analytic boundary rational values, and the strict final inequality. It uses no input files or packages.
- `verification-a5-angular.log` is the exact replay output.

Commands from this directory (Node.js 18+ and a normal TeX Live installation):

    node verify_a5_angular.js
    pdflatex -interaction=nonstopmode -halt-on-error a5-angular-standalone.tex
    pdflatex -interaction=nonstopmode -halt-on-error a5-angular-standalone.tex

The determinant bound is existential. Verification replays finite estimates; it does not return a witness multiset. No prior manuscript beyond these two proof fragments is required.
