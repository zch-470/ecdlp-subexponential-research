"""Direct rational polygon integration for the projection manuscript (P5, P8, P11, P12).

No quadrature, preset radial breakpoints or external dependencies.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial

ZERO=(F(0),F(0),F(0))
ONE=(F(1),F(0),F(0))
TIME=(F(0),F(1),F(0))
RADIUS=(F(0),F(0),F(1))


def scaled(r,A=ONE):
    return tuple(r*c for c in A)


def add(*terms):
    return tuple(map(sum,zip(*terms)))


def sub(A,B):
    return add(A,scaled(-1,B))


def evaluate(A,P):
    return A[0]+A[1]*P[0]+A[2]*P[1]


def clip_polygon(poly,A):
    result=[]
    for P,Q in zip(poly,poly[1:]+poly[:1]):
        p,q=evaluate(A,P),evaluate(A,Q)
        if p>=0:
            result.append(P)
        if p*q<0:
            result.append(tuple(x+p*(y-x)/(p-q) for x,y in zip(P,Q)))
    return result


def pair_max(poly,U,V):
    D=sub(U,V)
    values=[evaluate(D,P) for P in poly]
    if min(values)>=0:
        yield poly,U
    elif max(values)<=0:
        yield poly,V
    else:
        yield clip_polygon(poly,D),U
        yield clip_polygon(poly,scaled(-1,D)),V


def pair_min(poly,U,V):
    for p,M in pair_max(poly,scaled(-1,U),scaled(-1,V)):
        yield p,scaled(-1,M)


def clip_affine(poly,U):
    for p,A in pair_max(poly,U,ZERO):
        yield from pair_min(p,A,ONE)


def sum_term(poly,U):
    for p,A in clip_affine(poly,U):
        yield p,sub(ONE,scaled(F(1,2),A))


def diff_term(poly,U):
    for p,A in clip_affine(poly,U):
        yield p,sub(ONE,A)


def det(X,Y,Z):
    return abs((Y[0]-X[0])*(Z[1]-X[1])-(Y[1]-X[1])*(Z[0]-X[0]))


def mass(poly,A,B,C):
    # Uniform barycentric moments on a triangle are
    # 2! n1! n2! n3! / (2+n1+n2+n3)!.
    total=0
    for i in range(1,len(poly)-1):
        tri=[poly[0],poly[i],poly[i+1]]
        values=[[evaluate(L,P) for P in tri] for L in (A,B,C)]
        term=0
        for j,k,l in product(range(3),repeat=3):
            coefficient=6 if j==k==l else (1 if len({j,k,l})==3 else 2)
            term+=coefficient*values[0][j]*values[1][k]*values[2][l]
        total+=det(*tri)*term/120
    return total


def box(H):
    return [(F(0),F(0)),(1+H,F(0)),(1+H,H),(F(0),H)]


def mobile():
    H=F(7,5)
    total=0
    cells=0
    # Directly resolve e, the absolute values, and the three clippings.
    for p,E0 in pair_min(box(H),TIME,sub(scaled(5*H/12),scaled(F(1,4),TIME))):
        for q,E1 in pair_min(p,E0,sub(scaled(7*H/8),TIME)):
            for s,E in pair_max(q,E1,ZERO):
                X=add(RADIUS,E,scaled(-H))
                Y=sub(RADIUS,E)
                for p1,x in pair_max(s,X,scaled(-1,X)):
                    for p2,y in pair_max(p1,Y,scaled(-1,Y)):
                        for p3,A in sum_term(p2,sub(TIME,x)):
                            for p4,B in sum_term(p3,add(TIME,y,scaled(-H))):
                                for p5,C in diff_term(p4,sub(TIME,RADIUS)):
                                    total+=mass(p5,A,B,C)
                                    cells+=1
    out=total/H
    print('moving integral',out,'cells',cells)
    assert out==F(4178940032513,4702924800000)
    return out


def fixed():
    H=F(4,3)
    J=[]
    for U,V,end in [(TIME,ZERO,F(1)),(ONE,TIME,F(1)),(add(ONE,TIME),add(ONE,TIME),H)]:
        total=0
        poly=clip_polygon(box(H),sub(scaled(end),TIME))
        X=add(U,RADIUS,scaled(-H))
        Y=add(V,RADIUS,scaled(-H))
        D=sub(scaled(F(1,2),add(U,V)),RADIUS)
        for p0,M in pair_min(poly,U,V):
            for p1,W in pair_min(p0,M,D):
                for p2,A in sum_term(p1,X):
                    for p3,B in sum_term(p2,Y):
                        for p4,C in diff_term(p3,W):
                            total+=mass(p4,A,B,C)
        J.append(total/H)
    print('fixed integrals',*J)
    assert J==[F(15,16),F(1662131,2799360),F(16157,155520)]
    return J[0]+J[1]+2*J[2]


def exp_bound(x):
    lower=sum(x**i/factorial(i) for i in range(18))
    return lower,lower+x**18/factorial(18)/(1-x/19)


def constants():
    J=mobile()
    A=fixed()
    assert exp_bound(F('.69'))[1]<2<exp_bound(F('.7'))[0]
    root=F('1.41421356')
    assert root*root<2<F('1.414214')**2
    q=2**125
    u=2*q
    stride=1-F('5.5e-6')
    assert F('.69')*125>86
    assert stride*(1+F(1,25*86**2))<1
    assert stride**2*F(5,14)>F(1,4)
    h_fix=1/(2*(stride**2*F(3,8)-F(1,u*u)))
    h_mov=1/(2*(stride**2*F(5,14)-F(1,u*u)))
    assert h_fix-F(4,3)<F('1.5e-5')
    assert 2+2*h_fix<F('4.6667')
    assert h_mov<F('1.401')
    # Upper endpoint of decreasing functions of q, using N<3q^2 and ln(12)<4 ln(2)
    rho=(4+4*125*F('.7'))/(2**62*root)
    mask=2+254*F('.7')
    spec=64*F(3,8)*rho*mask+F(16,u)+F(5,q*q-1)
    assert spec<F('3e-13')
    delta=(1+2*F('1.414214'))*10**6*F('3e-13')
    assert delta<F('1.15e-6')
    unif=[]
    for h,tolerance in [(h_fix,F('9e-7')),(h_mov,F('9.4e-7'))]:
        shift=2*h*(F(5,6*u*u)+F(1,3*10**6))
        assert shift<tolerance
        unif.append(delta+shift+F(16,u)+F(10,u*u))
    assert unif[0]+F('1.5e-5')<F('1.72e-5')
    assert unif[1]<F('2.2e-6')
    assert 2*(16*rho+F(16,u))<F('1e-12')
    tail=F(150,u)+F('1e-12')
    assert (F('1.065')-tail)**2>F(3,8)*(A+F('4.6667')*F('1.72e-5'))**2
    assert (1+F(1,q*q-1))/stride<F('1.000006')
    assert (2*(h_mov+1))**2*F(5,14)<9
    rest=3*F('2.2e-6')+tail
    assert (F('1.062074')-rest)**2>F('1.000006')**2*F(10,7)*J**2
    print('spectral',float(spec),'fixed/mobile transfer',*map(float,unif))
    print('fixed total',float(F(3,8))**.5*float(A+F('4.6667')*F('1.72e-5'))+float(tail))
    print('mobile total',1.000006*(10/7)**.5*float(J)+float(rest))
    # Use pi>3.14159 for an asymmetric comparison with the first birthday sample free.
    assert (F('1.0621')/F('.8475')+F(1,3*u))**2<F('3.14159')/2


if __name__=='__main__':
    constants()

