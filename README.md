# Sampling loss for arbitrary spacings

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each.

[Proof](proof.pdf) and [text version](proof.md) for [Physics Commons #14205](https://github.com/OpenRSI-Foundation/physics-commons/issues/14205). The proof uses the two earlier fixed notes linked on its first page. Section 2 uses a one-dimensional variance estimate. Sections 3 and 4 use an upper bound with no unknown functions, including interval verification on the entire middle range. This is a proposed solution for review.

## Verification

We used Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1. In this directory run

~~~sh
python3 -B verify.py
python3 -B audit.py
~~~

Alternatively use `sh run.sh`. Compare with [output.txt](output.txt). The proof requires only python-flint. [verify.py](verify.py) reads [bounds.json](bounds.json) with integer strip endpoints in hundredths, reciprocal mesh width, cutoff and upper bound in millionths as in Section 4. It checks coverage and recomputes every numerical bound with Arb balls. It also tests rejection after lowering a cap below the computed bound, raising it to the threshold, opening a gap and deleting the last strip.

The independent [audit.py](audit.py) uses SciPy and NumPy for higher order quadrature of both the envelope and the integral after an additional change of variables. The latter is a diagnostic on a truncated radial domain. The rigorous integral bounds are computed in verify.py.

See the [development record](log.md) and [selected computations](actions.jsonl). For typesetting use Pandoc with pdfLaTeX, the newtx and sourcesanspro fonts and [layout.tex](layout.tex).

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
