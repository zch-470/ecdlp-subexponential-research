"""An independent exact integral for the moving interval model.

Instead of using quadrature to integrate the pieces, multiply bivariate
polynomials and evaluate their antiderivatives on affine boundaries. The
only numbers represented inexactly are the optional decimal displays.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, sqrt

ZERO = Q(0)
ONE = Q(1)
B = Q(7,5)

# An affine form in the outer variable t and the inner variable s is (1,t,s).
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))

def mul(x,c):
    return tuple(a*c for a in x)

def sub(x,y):
    return add(x,mul(y,-1))

def val(x,t,s=ZERO):
    return x[0]+x[1]*t+x[2]*s

def line_root(x):
    assert x[2]
    return -x[0]/x[2], -x[1]/x[2], ZERO

def polynomial_product(factors):
    poly={(0,0):ONE}
    for f in factors:
        new={}
        for (i,j),c in poly.items():
            for dx,dy,k in ((0,0,f[0]),(1,0,f[1]),(0,1,f[2])):
                if k:
                    index=(i+dx,j+dy)
                    new[index]=new.get(index,ZERO)+c*k
        poly=new
    return poly

def primitive(poly,bound,t):
    # Integral up to the upper radial line s=p+q t, then in t.
    p,q,_=bound
    return sum(c*comb(j+1,k)*p**(j+1-k)*q**k*t**(i+k+1)/((j+1)*(i+k+1))
               for (i,j),c in poly.items() for k in range(j+2))

def piece(t0,t1,e):
    one=(ONE,ZERO,ZERO)
    t=(ZERO,ONE,ZERO)
    s=(ZERO,ZERO,ONE)
    h=mul(one,B)
    x=add(sub(s,h),e)
    y=sub(s,e)
    z=sub(t,s)
    # Raw arguments of the three clipped functions in both absolute-value regions.
    families=[[sub(t,x),add(t,x)],[add(sub(t,h),y),sub(sub(t,h),y)],[z]]
    lines={mul(one,0),h,line_root(x),line_root(y)}
    for family in families:
        for f in family:
            lines.update([line_root(f),line_root(sub(f,one))])
    cuts={t0,t1}
    for a,b in combinations(lines,2):
        d=sub(a,b)
        if not d[1]:
            continue
        r=-d[0]/d[1]
        if t0<r<t1 and 0<=val(a,r)<=B:
            cuts.add(r)
    outer=sorted(cuts)
    volume=ZERO
    cells=0
    for lo,hi in zip(outer,outer[1:]):
        tmid=(lo+hi)/2
        inner=sorted([a for a in lines if 0<=val(a,tmid)<=B],
                     key=lambda a:val(a,tmid))
        for left,right in zip(inner,inner[1:]):
            smid=(val(left,tmid)+val(right,tmid))/2
            raw=[families[0][int(val(x,tmid,smid)<0)],
                 families[1][int(val(y,tmid,smid)<0)],z]
            factors=[]
            for f,m in zip(raw,[Q(1,2),Q(1,2),ONE]):
                value=val(f,tmid,smid)
                clipped=one if value>=1 else f if value>0 else mul(one,0)
                factors.append(sub(one,mul(clipped,m)))
            poly=polynomial_product(factors)
            volume+=(primitive(poly,right,hi)-primitive(poly,right,lo)
                     -primitive(poly,left,hi)+primitive(poly,left,lo))
            cells+=1
    return volume/B, cuts, cells

def verify():
    pts=[ZERO,B/3,11*B/18,7*B/8,1+B]
    lines=[(ZERO,ONE,ZERO),(5*B/12,Q(-1,4),ZERO),
           (7*B/8,-ONE,ZERO),(ZERO,ZERO,ZERO)]
    cuts=set()
    n=0
    J=ZERO
    for i,e in enumerate(lines):
        assert abs(e[1])<=1
        if i:
            assert val(lines[i-1],pts[i])==val(e,pts[i])
        v,knots,k=piece(pts[i],pts[i+1],e)
        print("stage",i+1,"rational integral",v,"cells",k)
        J+=v
        cuts.update(knots)
        n+=k
    print("knots",len(cuts),"cells",n,"sum",J,"normalized",float(J)*sqrt(10/7))
    assert J==Q(4178940032513,4702924800000)
    assert len(cuts)==22
    assert Q(10620600787,10**10)**2<2*J**2/B<Q(10620600788,10**10)**2
    return J

if __name__=="__main__":
    verify()

