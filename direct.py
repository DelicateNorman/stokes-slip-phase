"""Independent floating Fourier test. No use in the certified inequalities."""
from math import sinh, cosh
from fractions import Fraction as F
from check import matrices,enclose,D


def direct(h,b,e,N,z):
    # Solve for the two Fourier amplitudes independently at every site.
    # Diagonalize the Stokes map before inverting the Robin boundary law.
    diag = []
    for n in range(1,N+1):
        x = n*h
        c,s = cosh(x),sinh(x)
        L = 2*n*s*s/(s*c-x)
        H = 2*n*c*c/(s*c+x)
        diag.append((b*L/(1+b*L),b*H/(1+b*H)))
    a = [1.0]+[0j]*(N+1)
    d = a[:]
    for _ in range(140):
        aa,dd = a[:],d[:]
        for i,(p,q) in enumerate(diag,1):
            x = e/2*(z*a[i-1]+z.conjugate()*a[i+1])
            y = e/2*(d[i-1]+d[i+1])
            aa[i] = (p*(x+y)+q*(x-y))/2
            dd[i] = (p*(x+y)-q*(x-y))/2
        a,d = aa,dd
    assert abs(a[1]*z.conjugate()-d[1].conjugate()) < 1.e-12
    return 1-e*d[1].real


def excursion_counts(order):
    # All strictly positive excursions returning for the first time after 2*order.
    row = {1:(1,1)}
    result = []
    for length in range(1,2*order):
        if length%2:
            result.append(row[1][1])
        out = {}
        for n,(p,m) in row.items():
            for v in (n-1,n+1):
                if v > 0:
                    q,r = out.get(v,(0,0))
                    out[v] = (p+q,m+r+p*v*v)
        row = out
    return result


if __name__ == "__main__":
    e = F(4,5)
    M = matrices(F(1,2),1,e,48)
    for c,s in [(1,0),(F(3,5),F(4,5)),(0,1),(-1,0)]:
        W = enclose(M,e,c,s)
        f = direct(.5,1.,.8,48,complex(c,s))
        assert abs(f-(W.lo+W.hi)/(2*D)) < 1.e-12
    print("4 independent block iterations match truncated central values to 1e-12")
    counts = excursion_counts(10)
    predicted = [1]
    for j in range(1,10):
        predicted.append(predicted[-1]*2*(2*j+1)//j)
    assert counts == predicted
    print("height squared sums",counts)
