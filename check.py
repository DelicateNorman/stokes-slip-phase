"""Integer interval checker. Python 3.9+ and standard library."""
from fractions import Fraction as F
from sys import argv

D = 10**48


def need(ok):
    if not ok:
        raise ValueError("invalid input, insufficient precision or claim unproved")


class I:
    def __init__(self, lo, hi):
        need(type(lo) is int and type(hi) is int and lo <= hi)
        self.lo, self.hi = lo, hi

    def __add__(a,b):
        return I(a.lo+b.lo,a.hi+b.hi)

    def __sub__(a,b):
        return I(a.lo-b.hi,a.hi-b.lo)

    def __mul__(a,b):
        v = (a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return I(min(v)//D,-(-max(v)//D))

    def __truediv__(a,b):
        need(b.lo > 0)
        return a * I((D*D)//b.hi, -(-(D*D)//b.lo))

    def display(a):
        unit = D//10**8
        return (a.lo//unit,-(-a.hi//unit))


def num(q):
    need(type(q) in (int,F))
    r = q*D
    return I(int(r//1),int(-((-r)//1)))


def exp_minus(x):
    need(type(x) in (int,F) and x > 0)
    n = 0
    x = F(x)
    while x > 1:
        x /= 2
        n += 1
    total = term = F(1)
    for j in range(1,43):
        term *= -x/j
        total += term
    y = I(num(total-term).lo,num(total).hi)
    for _ in range(n):
        y = y*y
    return y


def matrices(h,b,e,N):
    need(all(type(x) in (int,F) for x in (h,b,e)))
    need(h > 0 and b > 0 and 0 < e < 1 and type(N) is int and N >= 1)
    one,two = num(1),num(2)
    r,step = one,exp_minus(2*h)
    mats = []
    for n in range(1,N+1):
        r = r*step
        part = r*num(4*n*h)
        high = (one-r*r-part)/((one-r)*(one-r)*num(2*n*b))
        low = (one-r*r+part)/((one+r)*(one+r)*num(2*n*b))
        mats.append((one+(low+high)/two,(low-high)/two))
    return mats


def enclose(mats,e,C,S):
    need(all(type(x) in (int,F) for x in (C,S)))
    need(S >= 0 and C*C+S*S == 1)
    c,s,k = num(C),num(S),num(e*e/4)
    V = R = J = num(0)
    for A,B in reversed(mats):
        a = A-k*V
        w = B+k*(c*R+s*J)
        y = k*(c*J-s*R)
        d = a*a-w*w-y*y
        V,R,J = a/d,w/d,y/d
    truncated = num(1)-num(2)*k*(V+c*R+s*J)
    err = num(e**(2*len(mats)+2)/(2*(1-e*e))).hi
    return truncated+I(-err,err)


def challenge(h,b,e,N,c1,s1,c2,s2):
    need(c1 > c2)
    M = matrices(h,b,e,N)
    u,v = enclose(M,e,c1,s1),enclose(M,e,c2,s2)
    need(u.lo > v.hi)
    print("strict flux reversal certified",u.display(),v.display(),"in units of 1e-8")


def reject(fn,*args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("false acceptance")


def test():
    h,b,e,N = F(1,2),1,F(4,5),48
    M = matrices(h,b,e,N)
    points = [(1,0),(F(3,5),F(4,5)),(0,1),(-1,0)]
    samples = [enclose(M,e,c,s) for c,s in points]
    print("h=1/2 b=1 epsilon=4/5 N=48, normalized wall speed in units of 1e-8")
    for (c,s),w in zip(points,samples):
        print("cos",str(c),"sin",str(s),w.display())
    need(all(a.hi < z.lo for a,z in zip(samples,samples[1:])))
    reject(matrices,0,1,e,N)
    reject(matrices,h,-1,e,N)
    reject(matrices,h,b,1,N)
    reject(matrices,h,b,e,0)
    reject(enclose,M,e,1,1)
    reject(enclose,M,e,0,-1)
    reject(challenge,h,b,e,5,-1,0,1,0)
    reject(challenge,h,b,e,5,1,0,1,0)
    reject(challenge,h,b,e,N,1,0,-1,0)
    reject(challenge,h,b,e,1,1,0,0,1)
    reject(matrices,h,b,0.8,N)
    print("11 negative controls rejected")


if __name__ == "__main__":
    if len(argv) == 1:
        test()
    else:
        need(len(argv) == 9)
        challenge(*map(F,argv[1:4]),int(argv[4]),*map(F,argv[5:]))
