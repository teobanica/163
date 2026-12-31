"""Finite exact checks for root differences, critical weights and translation."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial
from collections import deque


def valuation(x, p):
    assert x and x.denominator % p
    n = abs(x.numerator)
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def digit(x, p):
    c = x.numerator * pow(x.denominator, -1, p) % p
    return c, (x - c) / p


def strip(a, p):
    assert a.denominator > 1
    seen = {}
    height = []
    x = a
    while x not in seen:
        seen[x] = len(height)
        c, x = digit(x, p)
        height.append(2*c - p + 1)
    s = [0]
    for b in height[seen[x]:]:
        s.append(s[-1] + b)
    return s[-1] == 0 and max(s) - min(s) <= 2


def graph(gaps, p):
    # Store actual digit tails instead of precomputing a common period.
    d = 1 + len(gaps)
    start = tuple((x, True, False) for x in gaps)
    q = deque([start])
    seen = {start}
    edges = []
    while q:
        state = q.popleft()
        for u in range(p):
            nxt = []
            wt = d*u
            for x, bit, positive in state:
                c, y = digit(x, p)
                live = bit if c == u else u > c
                pos = positive or c != 0
                nxt.append((y, live, pos))
                wt -= (p-1)*int(live and pos)
            end = tuple(nxt)
            if end not in seen:
                q.append(end)
                seen.add(end)
            edges.append((state, end, wt))
    # Every state is reachable. Bellman-Ford from a zero-cost auxiliary source.
    dist = dict.fromkeys(seen, 0)
    for _ in range(len(seen)):
        new = dist.copy()
        for a,b,w in edges:
            new[b] = min(new[b], dist[a] + w)
        if new == dist:
            return True
        dist = new
    return False


def full(roots, p):
    return all(graph(tuple(y-x for y in roots if y != x), p) for x in roots)


def direct(roots, p, bound):
    d = len(roots)
    count = 0
    for x in roots:
        denom = Q(1)
        for n in range(1, bound+1):
            for y in roots:
                denom *= x + n - y
            z, ds = n, 0
            while z:
                z, a = divmod(z, p)
                ds += a
            cost = d*ds
            for y in roots:
                if x == y:
                    continue
                gap = y-x
                m = p
                while True:
                    r = gap.numerator * pow(gap.denominator, -1, m) % m
                    if r > n:
                        break
                    if 0 < r <= n % m:
                        cost -= p-1
                    m *= p
            assert cost == d*n-(p-1)*valuation(denom,p)
            count += 1
    return count


def times(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def U(a,t,z,n):
    # Compute in powers using L(x^(k+2))=aL(x^(k+1))+tL((1+x)^k).
    cols = []
    for c in [(Q(1),Q(0)),(Q(0),Q(1))]:
        m = list(c)
        for k in range(n):
            m.append(a*m[-1]+t*sum(comb(k,i)*m[i] for i in range(k+1)))
        b = list(c)
        vals = [Q(0),Q(0)]
        pol = [Q(1)]
        for k in range(n+1):
            if k >= 2:
                b.append((a-k+1)*b[-1]+t*b[-2])
            for i in range(2):
                q = sum(r*m[h+i] for h,r in enumerate(pol))
                if i == 0:
                    assert q == b[k]
                vals[i] += q*z**k/factorial(k)
            pol = [x-k*y for x,y in zip([Q(0)]+pol,pol+[Q(0)])]
        cols.append(vals)
    return [list(z) for z in zip(*cols)]


if __name__ == '__main__':
    total, good, triples, yes, tests = 0,0,0,0,0
    for p in (2,3,5,7):
        gaps = sorted({Q(i,m) for m in range(2,18) if m%p for i in range(1,m)})
        for gap in gaps:
            answer = full([Q(0),gap], p)
            assert answer == strip(gap,p)
            total += 1
            good += int(answer)
            tests += direct([Q(0),gap],p,32)
        m = 7 if p != 7 else 5
        for a,b in combinations(range(1,m),2):
            roots = [Q(0),Q(a,m),Q(b,m)]
            yes += int(full(roots,p))
            assert full(roots,p) == (p == 2 and (a,b) in {(1,3),(1,5),(2,3),(2,6),(4,5),(4,6)})
            triples += 1
            tests += direct(roots,p,32)
        assert full([Q(i,m) for i in range(m)],p)
    assert full([Q(0),-Q(1,3)],5) and not full([Q(0),-Q(1,4)],5)
    print("Critical products checked",tests)
    print("Quadratic graphs and strips agree",total,"full",good)
    print("Triple graphs",triples,"full",yes)
    print("Complete grids checked",4)
    # Both sides of the composition formula have degree <= n in y at fixed z
    # after truncating in powers of y+z+yz. Compare through total degree n
    # by substituting y=r*h, z=s*h and interpolating in h through degree 3*n.
    n, trials = 6, 0
    for a in (Q(1,3),-Q(1,4),Q(0),Q(2)):
        for t in (Q(5),-Q(3,5)):
            for r in range(n+1):
                vals = []
                for h in range(3*n+1):
                    y,z=Q(r*h),Q(h)
                    A=U(a,t,y+z+y*z,n)
                    B=times(U(a,t*(1+z),y,n),U(a,t,z,n))
                    vals.append([u-v for x,w in zip(A,B) for u,v in zip(x,w)])
                for i in range(4):
                    # Interpolate D(h) / h^(n+1), degree at most 2*n-1.
                    assert vals[0][i]==0
                    seq=[vals[h][i]/h**(n+1) for h in range(1,3*n+1)]
                    for _ in range(2*n):
                        seq=[v-u for u,v in zip(seq,seq[1:])]
                    assert not any(seq)
                trials+=1
    print("Quadratic transport through total degree",n,"line tests",trials)
