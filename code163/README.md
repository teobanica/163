# Arithmetic easiness VI: p-adic moments and free convolution

T. Banica and S. Pineda Montoya

## Computational checks

Use Python 3.10 or later with assertions enabled in this directory. The programs use the standard library only.

    python3 check.py

The runner compares each output with the adjacent text record, ignoring whitespace. See `checks.txt` for the expected summary and Section 12 of `163.pdf` for the scope of each check.

| Program | Reference output |
| --- | --- |
| `padic_check.py` | `padic_check.txt` |
| `padic2_check.py` | `padic2_check.txt` |
| `probability3.py` | `probability3.txt` |
| `rootdigits.py` | `rootdigits.txt` |
| `segments.py` | `segments.txt` |
| `units.py` | `units.txt` |
| `minors.py` | `minors.txt` |
| `kreweras.py` | `kreweras.txt` |

The program `units.py` provides an additional check. Test the critical parameter at 3 and -3 by stripping the denominator factors directly.

The finite tests in segments.py compare the digit costs and leading units with direct rational products. They check the segment maximum recurrence and compare products of transfer matrices with direct projections, including the complete projected vectors. Ranks at fixed depths do not establish an eventual rank.

The two additional checks adapt independent calculations by Claude Opus 5.5. The program `minors.py` uses the two initial rows of the falling factorial recursion to compute the exact finite sizes at powers of 5 and 3. It includes both signs of the critical parameters. Its finite maxima illustrate the proof in Section 5.

The program `kreweras.py` computes moments from the noncrossing partition formula through degree 9, independently of the reduction of words in `probability3.py`. It also gives sample shifted Hankel determinants. The rationality conclusions use the proofs in Sections 9 and 10.
