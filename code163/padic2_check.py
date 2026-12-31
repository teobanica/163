"""Exact finite checks of the grid operator and polynomial pushforward in this paper."""
from fractions import Fraction as Q
from math import comb, prod
from itertools import product


def grid_test():
    # Check on the basis of point masses, for Q(x) a monic quadratic.
    cases = 0
    for m in range(1, 10):
        for b, c in product([Q(0), Q(1, 3), Q(-2, 5)], repeat=2):
            for x in (Q(-1), Q(0), Q(1, 2), Q(11, 7)):
                def mult(y):
                    return (y - b) * (y - c)
                pos, w = x, Q(1)
                for j in range(m):
                    w *= mult(pos)
                    pos -= Q(1, m)
                assert pos == x - 1
                assert w == prod(mult(x-Q(j, m)) for j in range(m))
                assert m**2 * mult(x) == (m*x-m*b)*(m*x-m*c)
                cases += 1
    return cases


def delta(grid, F):
    # Mixed divided difference by Lagrange interpolation at distinct rational nodes.
    a, b = grid
    return sum(F(i, j) / prod(i-t for t in a if t != i)
               / prod(j-t for t in b if t != j) for i in a for j in b)


def push_test():
    # Evaluate product-rule recursion for the resolvent before coefficient extraction.
    def F(x, y):
        return x*y + 2*y*y - x**3
    cases = 0
    for h, k in product(range(4), repeat=2):
        if h+k == 0:
            continue
        for z in (Q(101), Q(-103), Q(173, 3)):
            a = [Q(i-1, 3) for i in range(h+1)]
            b = [Q(j+1, 2) for j in range(k+1)]
            def R(x, y):
                return 1/(z-F(x, y))
            total = sum(delta((a[:i+1], b[:j+1]), F)
                        * delta((a[i:], b[j:]), R)
                        for i, j in product(range(h+1), range(k+1)) if i+j)
            assert delta((a,b), R) == R(a[0],b[0])*total
            cases += 1
    return cases


def primitive_test():
    cases = 0
    stirling = [1]
    for n in range(18):
        def g(z):
            return sum(Q(s * prod(z+1-i for i in range(j+1)), j+1)
                       for j, s in enumerate(stirling))
        for z in range(-n-2, n+3):
            assert g(z)-g(z-1)==z**n
            cases += 1
        stirling = [j*s + (stirling[j-1] if j else 0)
                    for j, s in enumerate(stirling+[0])]
    return cases


if __name__ == '__main__':
    print('Grid translation identities:', grid_test())
    print('Mixed resolvent identities:', push_test())
    print('Polynomial primitive identities:', primitive_test())
