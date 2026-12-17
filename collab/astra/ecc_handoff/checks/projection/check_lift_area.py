"""Double difference lifts: rational polygon integration and finite constants."""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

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


def mass(poly,*factors):
    """Integrate any product of affine forms via uniform barycentric moments."""
    total=0
    degree=len(factors)
    for i in range(1,len(poly)-1):
        tri=[poly[0],poly[i],poly[i+1]]
        values=[[evaluate(L,P) for P in tri] for L in factors]
        term=0
        for idx in product(range(3),repeat=degree):
            coeff=prod(factorial(idx.count(j)) for j in range(3))
            term+=coeff*prod(row[j] for row,j in zip(values,idx))
        total+=det(*tri)*term/factorial(2+degree)
    return total


def areas():
    H=F(27,20)
    box=[(F(0),F(0)),(1+H,F(0)),(1+H,H),(F(0),H)]
    single=double=0
    cells=0
    for p,E0 in pair_min(box,TIME,sub(scaled(5*H/12),scaled(F(1,4),TIME))):
        for q,E1 in pair_min(p,E0,sub(scaled(7*H/8),TIME)):
            for s,E in pair_max(q,E1,ZERO):
                X=add(RADIUS,E,scaled(-H))
                Y=sub(RADIUS,E)
                for p1,x in pair_max(s,X,scaled(-1,X)):
                    for p2,y in pair_max(p1,Y,scaled(-1,Y)):
                        for p3,A in sum_term(p2,sub(TIME,x)):
                            for p4,B in sum_term(p3,add(TIME,y,scaled(-H))):
                                for p5,C in diff_term(p4,sub(TIME,RADIUS)):
                                    single+=mass(p5,A,B,C)
                                    near=add(TIME,RADIUS,scaled(-2*H))
                                    for p6,D in diff_term(p5,near):
                                        double+=mass(p6,A,B,C,D)
                                        cells+=1
    old,new=single/H,double/H
    assert old==F(16677610427591,19110297600000)
    assert old-new==1/(192*H)
    assert new==F(16603882427591,19110297600000)
    print('single, double, gain, cells:',old,new,old-new,cells)
    return new


def exp_bound(x):
    lower=sum(x**i/factorial(i) for i in range(18))
    return lower,lower+x**18/factorial(18)/(1-x/19)


def constants():
    J=areas()
    assert exp_bound(F('.69'))[1]<2<exp_bound(F('.7'))[0]
    root=F('1.41421356')
    assert root*root<2<F('1.414214')**2
    q=2**125
    u=2*q
    tau=1-F('5.5e-6')
    assert F('.69')*125>86
    assert tau*(1+F(1,25*86**2))<1
    H=F(27,20)
    alpha=1/(2*H)
    assert tau**2*alpha>F(1,4) and alpha<F(3,8)
    beta=1/(2*(tau**2*alpha-F(1,u*u)))
    assert H<beta<F('1.350015')
    assert (2*(1+beta))**2*alpha<F('2.861')**2
    # Substitute the lower endpoint q only in decreasing functions.
    rho=(4+4*125*F('.7'))/(2**62*root)
    mask=2+254*F('.7')
    spectral=64*F(3,8)*rho*mask+F(16,u)+F(5,q*q-1)
    assert spectral<F('3e-13')
    two_F=2*F('1.414214')*10**6*F('3e-13')
    assert two_F<F('8.5e-7')
    shift=2*beta*(F(5,6*u*u)+F(1,3*10**6))
    assert shift<F('9.1e-7')
    # q sqrt(q+1)/N < q/[2(q-1) sqrt(q+1)] < 0.501/sqrt(q).
    assert F(q,2*(q-1))<F('.501')
    main=F('.501')*(2+2*125*F('.7'))/(2**62*root)
    difference=main+F(2,q+1)+F(6,u*u)+F(2,q*q-1)
    assert difference<F('1.5e-17')
    error=two_F+shift+difference+F(16,u)+F(10,u*u)
    assert error<F('1.8e-6')
    assert 2*(8*rho+F(8,u))<F('1e-12')
    ratio=(1+F(1,q*q-1))/tau
    assert ratio<F('1.000006')
    cost=F('1.000006')**2*(2/H)*J**2
    rest=3*F('1.8e-6')+F('1e-12')+F(150,u)
    assert (F('1.057535942')-rest)**2>cost
    print('beta upper, multiplicative ratio:',float(beta),float(ratio))
    print('spectrum, shift, difference, prefix bound:',
          *[float(z) for z in (two_F,shift,difference,error)])
    print('limiting coefficient and finite upper:',
          float(2/H)**.5*float(J),float(cost)**.5+float(rest))


if __name__=='__main__':
    constants()
