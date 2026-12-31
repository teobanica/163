"""Free products by reducing centered alternating words, using integer arithmetic."""
from collections import defaultdict
from math import comb

# M(z)=(1+a*z)/(1+b*z+c*z*z). Then X^2+b*X+c=0, the centered U=X-m satisfies U^2=-(b+2*m)*U-(m*m+b*m+c).
def moments(params, steps, add=False):
    st={(0,0):1}
    def right(st, i, out):
        a,b,c=params[i]
        m=a-b
        for (n,last),coef in st.items():
            out[n,last]+=m*coef
            if not n or last!=i:
                out[n+1,i]+=coef
            else:
                out[n,last]-=(b+2*m)*coef
                out[n-1,1-i if n>1 else 0]-=(m*m+b*m+c)*coef
    result=[1]
    for _ in range(steps):
        if add:
            out=defaultdict(int)
            for i in (0,1):
                right(st,i,out)
            st=out
        else:
            for i in (0,1):
                out=defaultdict(int)
                right(st,i,out)
                st=out
        result.append(st[0,0])
    return result

def check(series, num, den):
    for n in range(len(series)):
        assert sum(d*series[n-j] for j,d in enumerate(den) if j<=n)==(num[n] if n<len(num) else 0)

N=40
r=(0,0,-1)
s=moments([r,r],N,True)
assert s==[comb(i,i//2) if i%2==0 else 0 for i in range(N+1)]
print('Additive symmetric signs through order',N)
check(moments([r,r],N),[1],[1])
print('Product of centered signs through order',N)
pair1=pair2=0
for b in [-2,0,1]:
    for c in [-2,1]:
        for e in [-1,0,2]:
            for f in [3,-1]:
                g=c*f
                check(moments([(0,b,c),(0,e,f)],N),[1,0,-2*g,0,g*g],
                      [1,-e*b,-2*g+f*b*b+c*e*e,-e*b*g,g*g])
                pair1+=1
        for a in [-3,-1,1,2,3]:
            m=a-b
            c2=c+a*m
            if not m or not c2:
                continue
            check(moments([(a,b,c),(-a,b-2*a,c2)],N),
                  [1,c+c2,c*c2],[1,2*c+b*m,c*c2])
            pair2+=1
print('Two double zeros at infinity:',pair1,'pairs through order',N)
print('Complementary simple zeros at infinity:',pair2,'pairs through order',N)
check(moments([(0,-1,-1)]*2,N),[1,-2,1],[1,-3,1])
print('Fibonacci example through order',N)
