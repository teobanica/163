"""Root segments at critical valuation. Standard library only.

We work with pi^(p-1)=p and t=u*pi^degree. Each nonzero coefficient is
represented by its pi-valuation and residue after division by that power
of pi. Independent products strip rational factors one step at a time.
"""
from fractions import Fraction as F


def residue(a, q):
    return a.numerator * pow(a.denominator, -1, q) % q


def strip(a, p):
    v = 0
    n = a.numerator
    assert n != 0 and a.denominator % p
    while n % p == 0:
        v += 1
        n //= p
    return v, n * pow(a.denominator, -1, p) % p


def unit_product(gap, n, p):
    """Stripped product of h-gap for 1<=h<=n, by complete p-blocks."""
    answer = 1
    while n:
        a = residue(gap-1, p)+1
        blocks, short = divmod(n, p)
        if blocks % 2:
            answer = -answer
        for h in range(1, short+1):
            if h != a:
                answer = answer * (h-a) % p
        n = (n+p-a)//p
        gap = (gap-a)/p + 1
    return answer % p


def distance(roots, i, q):
    return min([q] + [residue(b-roots[i], q) for b in roots if b != roots[i]])


def digit_weight(roots, i, j, p, depth, u):
    """Digit valuation formula, including repeated roots, and unit recurrence."""
    d = len(roots)
    v = 0
    a = j
    for _ in range(depth):
        a, r = divmod(a, p)
        v += d*r
    assert a == 0
    lead = pow(u, j, p)
    for b in roots:
        gap = b-roots[i]
        for k in range(1, depth+1):
            q = p**k
            if 0 < residue(gap, q) <= j % q:
                v -= p-1
        lead = lead * pow(unit_product(gap, j, p), -1, p) % p
    return v, lead


def direct(roots, i, length, p, u):
    v, lead = 0, 1
    data = [(v, lead)]
    for j in range(1, length):
        v += len(roots)
        lead = lead*u % p
        for b in roots:
            cost, residual = strip(roots[i]+j-b, p)
            v -= (p-1)*cost
            lead = lead*pow(residual, -1, p) % p
        data.append((v, lead))
    return data


def rank(matrix, p):
    rows = [line[:] for line in matrix]
    pivots = 0
    for j in range(len(rows)):
        for i in range(pivots, len(rows)):
            if rows[i][j] % p:
                break
        else:
            continue
        rows[i], rows[pivots] = rows[pivots], rows[i]
        row = rows[pivots]
        for other in rows[pivots+1:]:
            scale = other[j]*pow(row[j], -1, p) % p
            for k, value in enumerate(row):
                other[k] = (other[k]-scale*value) % p
        pivots += 1
    return pivots


def multiply(A, B, p):
    return [[sum(x*y for x, y in zip(row, col)) % p
             for col in zip(*B)] for row in A]


def project(directions, k, n, p, levels):
    """Root masses after normalization, and the complete projected vectors."""
    q = p**k
    rows = [residue(a, q) for a in directions]
    target = levels[k]
    matrices = [[0]*len(rows) for _ in rows]
    for i, (D, data) in enumerate(levels[n]):
        projected = [0]*q
        for j, (v, lead) in enumerate(data):
            assert D+v >= 0
            r = (rows[i]+j) % q
            if D+v == 0:
                projected[r] = (projected[r]+lead) % p
            if r in rows:
                h = rows.index(r)
                gap = D+v-target[h][0]
                assert gap >= 0
                if gap == 0:
                    matrices[h][i] = (matrices[h][i]+lead) % p
        for h, (Dh, coarse) in enumerate(target):
            for j, (v, lead) in enumerate(coarse):
                expected = matrices[h][i]*lead % p if Dh+v == 0 else 0
                assert projected[(rows[h]+j) % q] == expected
    return matrices


def experiment(p, choices, top, u, stats):
    roots = list(map(F, choices))
    directions = list(dict.fromkeys(roots))
    roots = directions + [a for a in directions for _ in range(roots.count(a)-1)]
    first = 1
    while len({residue(a, p**first) for a in directions}) < len(directions):
        first += 1
    assert first+2 <= top
    levels = {}
    for n in range(first, top+1):
        levels[n] = []
        for i in range(len(directions)):
            length = distance(roots, i, p**n)
            data = direct(roots, i, length, p, u)
            D = max(-v for v, _ in data)
            for j, pair in enumerate(data):
                assert pair == digit_weight(roots, i, j, p, n, u)
            stats[0] += length
            if n > first:
                q, j = p**(n-1), 0
                costs = []
                while j < length:
                    r = residue(directions[i]+j, q)
                    h = next(a for a, b in enumerate(directions) if residue(b, q) == r)
                    Dh, coarse = levels[n-1][h]
                    costs.append(Dh-data[j][0])
                    j += len(coarse)
                assert j == length and D == max(costs)
                stats[1] += 1
            levels[n].append((D, data))
        assert sum(len(data) for _, data in levels[n]) == p**n
    ranks = []
    for k in range(first, top):
        accumulated = project(directions, k, k+1, p, levels)
        for n in range(k+2, top+1):
            step = project(directions, n-1, n, p, levels)
            accumulated = multiply(accumulated, step, p)
            assert accumulated == project(directions, k, n, p, levels)
            stats[2] += 1
        ranks.append(rank(accumulated, p))
    print("p", p, "roots", ",".join(map(str, roots)), "unit", u,
          "depths", first, top, "ranks from top to successive lower levels", *ranks)
    return ranks


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run without -O.")
    stats = [0, 0, 0]
    for u in (1, 2):
        assert experiment(5, [0, "1/4"], 5, u, stats)[0] == 1
        assert experiment(5, [0, "1/3"], 5, u, stats)[0] == 2
    for data in [(2, [0, 0, "1/3", "2/3"], 9, 1),
                 (2, [0, "1/7", "3/7"], 9, 1),
                 (3, [0, "1/2", "1/2"], 6, 2),
                 (3, [0, "1/4", "3/4"], 6, 1),
                 (5, [0, 0, "1/4", "1/2"], 4, 2),
                 (5, [0, 0, "1/3", "2/3", "2/3"], 4, 1)]:
        experiment(*data, stats)
    print("Exact weight pairs, max recursions, multilevel comparisons:", *stats)
