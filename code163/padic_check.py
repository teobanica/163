"""Finite exact checks for normalized power-weight measures. Standard Python 3."""
from math import factorial, comb

def vp(n, p):
    if n == 0:
        return 10**9
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e

def atoms(p, m, e, k, precision=12):
    mod = p**precision
    mass, val, unit = [1], 0, 1
    for j in range(1, p**k):
        r = vp(j, p)
        val += e - m*r
        unit = unit * pow(j//p**r, -m, mod) % mod
        assert val == j*e-m*sum(j//(p**i) for i in range(1, k+1))
        assert val >= 1
        mass.append(pow(p, val, mod)*unit % mod)
    norm = sum(mass) % mod
    assert norm % p == 1
    mass = [z*pow(norm, -1, mod)%mod for z in mass]
    assert sum(mass) % mod == 1
    assert all((mass[i]*i**m - mass[i-1]*p**e)%mod == 0 for i in range(1,len(mass)))
    exp = min(precision, (e*(p**k) - m*sum((p**k -1)//(p**i) for i in range(1,k+1))))
    assert min(vp(p**e*mass[-1],p),precision) == exp
    if m == 1:
        for d in range(min(9,len(mass))):
            assert (factorial(d)*sum(comb(i,d)*z for i,z in enumerate(mass))-p**(e*d))%p**exp==0
    return [sum(mass[j::p]) % mod for j in range(p)]

if __name__ == "__main__":
    print("p m v(t) | min valuation of consecutive differences on balls mod p")
    print("Residues computed modulo p^12. Valuations are capped at 12.")
    for p in [2, 3, 5, 7]:
        for m in sorted({1,p-1,2*(p-1)}):
            for e in [(m+p-2)//(p-1), (m+p-2)//(p-1)+1]:
                a = [atoms(p,m,e,k) for k in range(1,6)]
                v = [min([12]+[vp(u-v,p) for u,v in zip(x,y)]) for x,y in zip(a,a[1:])]
                print(p,m,e,"|",*v)
    print("PASS: mass, digit valuations, translated-atom recurrence, endpoint defect and m=1 falling moments.")
