# The constant for an empty Fermi diamond

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solution contributions.

[Supplementary proof](proof.pdf) · [Text](proof.md) · [Original note](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.pdf) · [Development notes](log.md) · [Selected actions](actions.jsonl)

The note gives a proposed solution of [Physics Commons #14289](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289). It uses the exact Gram determinant reduction in Sections 1 and 2 of the original note and evaluates the explicit Barnes sums in its Section 7 to order one. The numerical checks are independent of the analytic proof.

## Reproduction

Tested with Python 3.12.3, python-flint 0.9.0, mpmath 1.3.0 and SymPy 1.14.0.

~~~sh
python3 -m pip install python-flint mpmath sympy
sh run.sh
~~~

Compare with [output.txt](output.txt).

* [verify.py](verify.py) uses 768-bit ball arithmetic. The [bounds](bounds.json) are strict intervals in trillionths. The first two use a power series for the derivative of zeta at minus two and its independent representation by zeta at three from the zeta functional equation. At radii 4, 16, 32 and 64, the products entries are the sums of the four explicit blocks after subtracting the growing terms in the question. The interaction entries are the difference between the exact log probability and the sum of the four explicit blocks, before centering. The exact log probability is computed from Section 8 of the original note. Twenty altered intervals are tested for rejection.
* [expand.py](expand.py) uses symbolic algebra for the two duplication identities, the table of fixed lower endpoints and the remaining powers after changing variables. H denotes log of two pi, V denotes log of two, T denotes the derivative of zeta at minus two.
* [audit.py](audit.py) constructs the triangle bases from Cholesky factors of beta moment matrices and tests the two sparse inclusion matrices of Section 2 through degree four, for both reflection labels in each coordinate and three first tilts. It compares the direct mixed derivative of a monomial log Gram determinant for the first logarithm and a power of the second coordinate with its angular decomposition for powers 1, 4 and 9. It also checks the Barnes duplication formula on 25 half-integer and integer arguments. These numerical checks use 65 decimal digits.

## Rebuilding the note

Use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
