# Arithmetic easiness VI: p-adic moments and free convolution

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 46 pages)](163.pdf) | [LaTeX source](163.tex) | [Code and reference files](code163/)

## Can the Bell numbers be moments of a bounded measure?

The Bell numbers are periodic modulo every power of $p$. Yet they cannot be the moments of a bounded measure on any compact subset of $\mathbb C_p$. For the Poisson law with parameter $t$, such a measure exists precisely when $v_p(t)\ge 1/(p-1)$.

We determine the threshold for compact bounded realizations of Poisson moments over the p-adic numbers. We characterize finite-order functionals with D-finite moment series and apply the criterion to free sums and products.

## Reproducing the calculations

Use Python 3.10 or later with the standard library and assertions enabled. From the repository root, run

```sh
cd code163
python3 -B check.py
```

The [runner](code163/check.py) compares the output of 8 programs with their reference files, ignoring whitespace. See the [expected output](code163/checks.txt), the [program notes](code163/README.md) and [Section 12](163.pdf#page=44) for the scope of the calculations.
