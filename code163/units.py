"""Test the critical parameter at 3 and -3 by stripping the denominator factors directly."""


def marks(k):
    q = 3**k
    roots = (0, (-pow(13, -1, q)) % q)
    return roots, (roots[1], q-roots[1])


def rows(k,z):
    # Store val_3(w) and its normalized unit. Here t=3z.
    _, lens = marks(k)
    W = []
    for root, length in zip([0,-1],lens):
        row = [(0,1)]
        for j in range(1,length):
            v,u = row[-1]
            v += 1
            u *= z
            a = (13*j + root)*(13*j + root + 1)
            while a%3 == 0:
                a //= 3
                v -= 1
            row.append((v, (u*a)%3))
        W.append(row)
    return W, [-min(v for v,u in row) for row in W]


def transition(k,z):
    _, D = rows(k,z)
    W, D1 = rows(k+1,z)
    c,_ = marks(k)
    f,_ = marks(k+1)
    A = [[0,0],[0,0]]
    for h, row in enumerate(W):
        for i in range(2):
            for j in range((c[i]-f[h])%3**k,len(row),3**k):
                v,u = row[j]
                assert v+D1[h]-D[i]>=0
                if v+D1[h]-D[i]==0:
                    assert not A[i][h]
                    A[i][h]=u
    return A


def times(A,B):
    return [[sum(a*b for a,b in zip(row,col))%3 for col in zip(*B)] for row in A]


def check_transfer():
    for z in [1,-1]:
        P=[[1,0],[0,1]]
        for k in range(3,10):
            A=transition(k,z)
            if k<=5:
                P=times(P,A)
            else:
                assert A==transition(k-3,z)
        print("VI. Three-step product modulo 3 at t =",3*z,P)
        assert P == [[0,0],[1,(1+z)%3]]


if __name__ == "__main__":
    check_transfer()
