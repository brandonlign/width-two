# Signs and roots of order polynomials of width-two posets

Brandon Li and Rayan A. Rahmani

**[Read the paper (PDF)](paper/main.pdf)** · [LaTeX source](paper/main.tex) · [Citation](CITATION.cff)

With at most seven comparable pairs between two chains, every coefficient of the order polynomial is nonnegative. Eight pairs can produce arbitrarily long runs of negative coefficients. We count all comparable pairs across the chains, including those forced by transitivity.

If we bound the number of such pairs and let the poset grow, its order polynomial eventually has at most two positive real roots, counted with multiplicity. We construct connected examples with two simple roots in (0, 1).

## Reproduce the calculations

From the repository root, run the following command with Python 3.9 or later. The scripts use exact arithmetic and only the standard library.

```sh
sh checks/run_all.sh | diff -u checks/output.txt -
```

No output means the results match the [expected output](checks/output.txt).

| Paper | Calculation | Code |
| --- | --- | --- |
| §3, Table 1 | Eight-pair threshold and agreement of two independent counts on 10,957 inputs | [threshold.py](checks/threshold.py#L207) |
| §4.4 | Rational bounds for the two-root construction | [roots.py](checks/roots.py#L45) |
| §6, Theorem 6.1 | Finite differences for the family starting at 43 elements | [threshold.py](checks/threshold.py#L241) |
| §§3, 6 | Independent checks of the threshold, examples with 43 to 81 elements and the single-comparison formula | [crosscheck.py](checks/crosscheck.py) |

To build the PDF with Tectonic, run `cd paper && tectonic main.tex`.

[Code under MIT and paper under CC BY 4.0](LICENSE)
