"""Local identities in clusters.md on downscaled grids, not a test of asymptotic thresholds."""
from itertools import product
from math import pi, sqrt, factorial, comb, gcd
from fractions import Fraction as F
from cmath import exp

def e(x):
    return exp(2j*pi*float(x%1))

def inverse():
    # Check the Weyl reduction on a genuinely rectangular grid,
    # with both nonzero diagonal entries and variable linear terms.
    count=0
    for a,b in ((7,19),(9,11),(16,12)):
        for r in range(2,19):
            for c in [F(1,r),F(-2,r),F(0)]:
                vals=[sum(e(F(x*x,14)+c*x*y+F(y*y,22)-F(x,5)+F(4*y,9))
                          for y in range(b)) for x in range(a)]
                first=abs(sum(vals)/(a*b))**2
                second=sum(abs(z/b)**2 for z in vals)/a
                third=1/b
                for j in range(1,b):
                    t=min(c*j%1,-c*j%1)
                    third+=2/b*min(1,1/(2*a*t) if t else 1)
                assert first<=second+1e-10 and second<=third+1e-10
                count+=1
    print("rectangular Weyl reductions",count)

def diff():
    # Full discrete summation by parts, including the endpoints and a fractional carrier.
    count=0
    for m in (8,13,24):
        for P in (1,2,4,7):
            N=2*m+1
            f={i: (1-(i/m)**2)**(P+1)*exp(-pi*(i/m+.2)**2+1j*.17*(i/m)**2)
               for i in range(-m,m+1)}
            a=f.copy()
            for _ in range(P):
                lo,hi=min(a),max(a)
                a={i:a.get(i+1,0)-a.get(i,0) for i in range(lo-1,hi+1)}
            for j in range(N):
                theta=F(j,N)-F(2,7)
                left=sum(z*e(-theta*k) for k,z in f.items())
                right=sum(z*e(-theta*k) for k,z in a.items())
                assert abs((e(theta)-1)**P*left-right)<3e-9
                count+=1
    print("exact support with shifted frequencies",count)

def taylor():
    # Integral rational-period rule on the two offset grids.
    count=0
    for offset in (F(0),F(1,2)):
        for a,b,c in product(range(1,6),repeat=3):
            y=F(4)+offset
            z=F(-2)+offset
            m=2*a*b*c
            def p(x): return x*x/(2*a)-x*y/b+3*x*z/c
            for k in range(-4,4):
                x=k+offset
                assert (p(x+m)-p(x)).denominator==1
                count+=1
    print("axis periods",count)

def rank(A,p):
    A=[list(v) for v in A]
    i=0
    for j in range(len(A[0])):
        t=next((t for t in range(i,len(A)) if A[t][j]%p),None)
        if t is None:continue
        A[t],A[i]=A[i],A[t]
        f=pow(A[i][j],-1,p)
        A[i]=[v*f%p for v in A[i]]
        for t in range(i+1,len(A)):
            c=A[t][j]
            if c%p:A[t]=[(u-c*v)%p for u,v in zip(A[t],A[i])]
        i+=1
    return i

def asymmetric():
    # Fixing later indices gives variable earlier phases, but a fixed middle-axis spectrum.
    p=65537
    sizes=(2,19,3)
    labels=list(product(*(range(t) for t in sizes)))
    r=2
    def row(a,b):
        x,y,z=(i-j for i,j in zip(a,b))
        return pow(3,x*x+z*z+x*z+z*y,p)*(1+x*x+y*x+(2+x*z)*y**r)%p
    A=[[row(a,b) for b in labels] for a in labels]
    actual=rank(A,p)
    bound=(r+1)*sizes[0]*sizes[2]**2
    assert 0<actual<=bound<len(labels)
    print("3 axes, dimension, rank, bound",len(labels),actual,bound)
    # Full phase can have complete frequency support despite one carrier after demodulation.
    N=17
    v=[e(F(k*k,N)) for k in range(N)]
    dft=[sum(v[k]*e(F(-j*k,N)) for k in range(N)) for j in range(N)]
    assert max(abs(abs(a)-sqrt(N)) for a in dft)<1e-10
    assert all(abs(v[k]*e(F(-k*k,N))-1)<1e-10 for k in range(N))
    print("chirped constant nonzero DFT modes before and after demodulation",N,1)

def counter():
    # Bounded weights centered at a half-step annihilate the chirp at modulation 1/2.
    for n in (8,16,32):
        for m in (17,65,129):
            u=[F(2*i+1,2) for i in range(-m,m)]
            weights=[(1-(x/m)**2)**n for x in u]
            phi=(sqrt(5)-1)/2
            a=sum(float(t)*e(phi*float(x*x)/2+float(x)/2) for x,t in zip(u,weights))
            assert abs(a)/float(sum(weights))<1e-11
    print("symmetric half-grid cancellation",9)

if __name__=="__main__":
    assert __debug__
    inverse()
    diff()
    taylor()
    asymmetric()
    counter()
    print("PASS")
