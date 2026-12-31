"""Finite two-column minor tests adapted from Claude Opus 5.5's independent checks.

For P=x(x-a), a=u/w, let Y_n be w^n times the row of falling factorial moments
on the two initial vectors. Then Y_0=(1,0), Y_1=(0,w), and
Y_{n+1}=(u-wn)Y_n+w^2 t Y_{n-1}. Since w is a unit we can omit w^n and the
unit part of n! from each row without changing the absolute values of minors.
The outputs concern only the indicated finite prefixes.
"""
from fractions import Fraction
from math import inf


# Store p^H times each row modulo p^(2H+1), checking divisibility explicitly.
# Thus every scaled entry is integral and its error has valuation >= 2H+1.
# Errors in the scaled determinants have the same bound. The first two rows
# already give a unit determinant before scaling, so both maxima are exact.
H = 10


def val(x, p):
    if not x:
        return inf
    k = 0
    while x % p == 0:
        k += 1
        x //= p
    return k


def factorial_orders(p, N):
    table = [0]
    for n in range(1, N + 1):
        table.append(table[-1] + val(n, p))
    return table


def scaled(x, exponent, p):
    if exponent < 0:
        x, remainder = divmod(x, p**(-exponent))
        assert not remainder, "Increase H"
    else:
        x *= p**exponent
    return x % p**(2*H + 1)


def rows5(a, sign, N):
    """Integer recurrence in Z[sqrt(5)] with row format A+B sqrt(5), C+D sqrt(5)."""
    u, w = a.numerator, a.denominator
    assert w % 5 and sign in (-1, 1)
    v = factorial_orders(5, N)
    old = (1, 0, 0, 0)
    cur = (0, 0, w, 0)
    rows = [tuple(5**H * x for x in row) for row in (old, cur)]
    for n in range(1, N):
        A, B, C, D = old
        times_root = (5*B, A, 5*D, C)
        old, cur = cur, tuple((u-w*n)*x + sign*w*w*y for x, y in zip(cur, times_root))
        rows.append(tuple(scaled(x, H-v[n+1], 5) for x in cur))
    return rows


def blocks3(u, w, t, N):
    """Group 81 steps of the same falling factorial recursion to save precision."""
    for start in range(1, N, 81):
        stop = min(start + 81, N)
        r, s = (1, 0), (0, 1)
        for n in range(start, stop):
            r, s = s, tuple((u-w*n)*x + w*w*t*y for x, y in zip(s, r))
        d = min(val(x, 3) for x in r+s)
        yield start, stop, d, tuple(x // 3**d for x in r+s)


def rows3(a, t, N):
    u, w = a.numerator, a.denominator
    assert w % 3 and t in (-3, 3)
    v = factorial_orders(3, N)
    blocks = list(blocks3(u, w, t, N))
    # At block entry the stored pair equals (Y_{start-1},Y_start)/3^s
    # modulo 3^B. All steps within the block are integral. We require
    # B+s+H-v[n] >= 2H+1 to store each scaled row at the desired precision.
    B, s = 0, 0
    for start, stop, d, matrix in blocks:
        B = max(B, v[stop] - s + H + 1)
        s += d
    modulus = 3**B
    old, cur = (1, 0), (0, w)
    rows = [(3**H, 0, 0, 0), (0, 0, w * 3**H, 0)]
    s = 0
    for start, stop, d, matrix in blocks:
        r, q = old, cur
        for n in range(start, stop):
            r, q = q, tuple(((u-w*n)*x + w*w*t*y) % modulus for x, y in zip(q, r))
            exponent = H+s-v[n+1]
            assert B + exponent >= 2*H+1
            rows.append((scaled(q[0], exponent, 3), 0, scaled(q[1], exponent, 3), 0))
        # Divide the exact block matrix, not a residue, by its common 3^d.
        # This keeps all B digits for the next pair and increments s by d.
        A, B1, C, D = matrix
        old, cur = (tuple((x*i+y*j) % modulus for i, j in zip(old, cur))
                    for x, y in ((A, B1), (C, D)))
        assert all((3**d * x - y) % modulus == 0 for x, y in zip(old+cur, r+q))
        s += d
    return rows


def order2(x, y, p):
    """Twice the valuation of x+y sqrt(p). The two orders have opposite parity."""
    return min(2*val(x, p), 2*val(y, p)+1)


def row_order(row, p):
    a, b, c, d = row
    return min(order2(a, b, p), order2(c, d, p))


def det_order(pivot, row, p):
    a, b, c, d = pivot
    e, f, g, h = row
    return order2(a*g + p*b*h - c*e - p*d*f, a*h + b*g - c*f - d*e, p)


def prefix_logs(rows, p, K):
    # A row containing a largest entry attains a largest minor with some
    # other row, by expansion of the three-row determinant identity.
    assert len(rows) == p**K+1
    first, second = [], []
    for k in range(1, K+1):
        part = rows[:p**k+1]
        pivot = min(part, key=lambda row: row_order(row, p))
        x = 2*H - row_order(pivot, p)
        y = 4*H - min(det_order(pivot, row, p) for row in part) - x
        assert x >= y >= 0
        if p == 3:
            assert x % 2 == y % 2 == 0
            x, y = x//2, y//2
        first.append(x)
        second.append(y)
    return first, second


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("p=5, N=5^k, k=1..4. Both signs of sqrt(5). Columns: 2 log_5(s1), 2 log_5(s2).")
    for a in map(Fraction, ("1/3", "-1/3", "1/4", "-1/4", "1/2", "1")):
        values = [prefix_logs(rows5(a, sign, 5**4), 5, 4) for sign in (1, -1)]
        assert values[0] == values[1]
        print("a =", a, *values[0])
    print("p=3, N=3^k, k=1..9. Columns: log_3(s1), log_3(s2).")
    for a in map(Fraction, ("-1/13", "1/2")):
        for t in (3, -3):
            values = prefix_logs(rows3(a, t, 3**9), 3, 9)
            print("a =", a, "t =", t, *values)


if __name__ == "__main__":
    main()
