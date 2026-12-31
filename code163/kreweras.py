"""Noncrossing partition checks adapted from Claude Opus 5.5's referee program.

The calculation uses the Kreweras complement, without an S-transform or word
reduction. Coefficients and small shifted Hankel determinants are exact.
All comparisons concern only moments through degree 9.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, prod

N = 9


def partitions(points):
    if not points:
        yield ()
        return
    first, rest = points[0], points[1:]
    for k in range(len(rest) + 1):
        for chosen in combinations(rest, k):
            remaining = tuple(i for i in rest if i not in chosen)
            for tail in partitions(remaining):
                yield ((first,) + chosen,) + tail


def noncrossing(partition):
    for A, B in combinations(partition, 2):
        for a, c in combinations(A, 2):
            for b, d in combinations(B, 2):
                if a < b < c < d or b < a < d < c:
                    return False
    return True


def complement(partition, n):
    # The primed point i follows i. The cycles of pi^(-1) (0 ... n-1)
    # form the complement when each block of pi is read in increasing order.
    inverse = {}
    for block in partition:
        for i, x in enumerate(block):
            inverse[x] = block[i-1]
    seen, blocks = set(), []
    for i in range(n):
        if i not in seen:
            cycle, j = [], i
            while j not in seen:
                seen.add(j)
                cycle.append(j)
                j = inverse[(j+1) % n]
            assert j == i
            blocks.append(tuple(sorted(cycle)))
    return tuple(blocks)


def sizes(partition):
    return tuple(sorted(map(len, partition)))


def tables():
    # Group equal block-size data after checking every partition individually.
    counts, pairs = {}, {}
    for n in range(1, N+1):
        counts[n], pairs[n] = Counter(), Counter()
        for pi in partitions(tuple(range(n))):
            if not noncrossing(pi):
                continue
            K = complement(pi, n)
            assert len(pi) + len(K) == n + 1
            mixed = [tuple(2*i for i in A) for A in pi]
            mixed += [tuple(2*i+1 for i in B) for B in K]
            assert noncrossing(mixed)
            counts[n][sizes(pi)] += 1
            pairs[n][sizes(pi), sizes(K)] += 1
        assert sum(counts[n].values()) == comb(2*n, n) // (n+1)
        assert all(pairs[n][B, A] == count for (A, B), count in pairs[n].items())
    return counts, pairs


def series(num, den):
    assert den[0] == 1
    out = []
    for n in range(N+1):
        value = Q(num[n]) if n < len(num) else Q(0)
        out.append(value - sum(den[i]*out[n-i] for i in range(1, min(n+1, len(den)))))
    return out


def moments(a, b, c):
    return series([1, a], [1, b, c])


def weight(values, block_sizes):
    return prod(values[i] for i in block_sizes)


def cumulants(m, counts):
    k = [Q(0)]
    for n in range(1, N+1):
        k.append(m[n] - sum(c*weight(k, A) for A, c in counts[n].items() if len(A) > 1))
    return k


def shifted_dets(m):
    # det(m_{i+j+1}) for 0 <= i,j < d. This finite check does not decide rationality.
    out = []
    for d in range(1, 5):
        det = Q(0)
        for perm in permutations(range(d)):
            inversions = sum(perm[i] > perm[j] for i, j in combinations(range(d), 2))
            det += (-1)**inversions * prod(m[i+j+1] for i, j in enumerate(perm))
        out.append(det)
    return out


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    counts, pairs = tables()
    print("Noncrossing partitions in degrees 1..9:", sum(sum(c.values()) for c in counts.values()))

    def product(mx, my):
        # m_n(XY) = sum_pi kappa_pi(X) m_{K(pi)}(Y).
        k = cumulants(mx, counts)
        return [Q(1)] + [sum(c*weight(k, A)*weight(my, B) for (A, B), c in pairs[n].items())
                         for n in range(1, N+1)]

    fib = moments(0, -1, -1)
    xy = product(fib, fib)
    assert xy == series([1, -2, 1], [1, -3, 1])
    print("Fibonacci product in degrees 0..9:", *xy)

    signs = moments(0, 0, -1)
    k = [2*x for x in cumulants(signs, counts)]
    total = [Q(1)] + [sum(c*weight(k, A) for A, c in counts[n].items()) for n in range(1, N+1)]
    assert total == [comb(n, n//2) if n % 2 == 0 else 0 for n in range(N+1)]
    assert product(signs, signs) == [1] + [0]*N
    print("Free sum of symmetric signs in degrees 0..9:", *total)
    print("Free product of symmetric signs in degrees 1..9: all zero")

    # Use the same parameter sets as the independent alternating-word calculation.
    pairs1 = pairs2 = 0
    for b in (-2, 0, 1):
        for c in (-2, 1):
            for e in (-1, 0, 2):
                for f in (3, -1):
                    g = c*f
                    prediction = series([1, 0, -2*g, 0, g*g], [1, -e*b, -2*g+f*b*b+c*e*e, -e*b*g, g*g])
                    assert product(moments(0, b, c), moments(0, e, f)) == prediction
                    pairs1 += 1
            for a in (-3, -1, 1, 2, 3):
                m = a-b
                c2 = c+a*m
                if m and c2:
                    prediction = series([1, c+c2, c*c2], [1, 2*c+b*m, c*c2])
                    assert product(moments(a, b, c), moments(-a, b-2*a, c2)) == prediction
                    pairs2 += 1
    assert (pairs1, pairs2) == (36, 25)
    print("Double zeros and complementary simple zeros at infinity:", pairs1, "and", pairs2, "pairs")

    # An additional rational example of the second family with means -2 and 7.
    xy = product(moments(1, 3, 5), moments(Q(7, 2), Q(-7, 2), Q(147, 4)))
    assert xy == series([1, -28, Q(735, 4)], [1, -14, Q(735, 4)])
    print("Complementary simple zeros with means -2 and 7: verified through degree 9")

    first = shifted_dets(product(moments(0, 2, 3), moments(0, -1, 5)))
    second = shifted_dets(product(moments(1, 1, 1), moments(2, -1, 3)))
    assert first == [-2, -349, -390150, 4228250625]
    assert second == [0, -81, -19683, -52612659]
    print("Shifted determinants for (0,2,3) and (0,-1,5), sizes 1..4:", *first)
    print("Shifted determinants for (1,1,1) and (2,-1,3), sizes 1..4:", *second)


if __name__ == "__main__":
    main()
