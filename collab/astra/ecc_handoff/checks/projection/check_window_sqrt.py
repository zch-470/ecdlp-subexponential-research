"""Rational polynomial certificate for the two-window integral lower bound."""
from fractions import Fraction as F
from itertools import zip_longest


class Poly(tuple):
    """Coefficients from the constant term upward."""

    def __new__(cls, x):
        coeff = [F(x)] if isinstance(x, (F, int)) else list(map(F, x))
        while coeff and not coeff[-1]:
            coeff.pop()
        return tuple.__new__(cls, coeff)

    def __add__(self, other):
        return Poly(a+b for a,b in zip_longest(self, Poly(other), fillvalue=0))

    __radd__ = __add__

    def __neg__(self):
        return Poly(-a for a in self)

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) - self

    def __mul__(self, other):
        other = Poly(other)
        out = [F(0)] * (len(self) + len(other))
        for i,a in enumerate(self):
            for j,b in enumerate(other):
                out[i+j] += a*b
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, c):
        return self * (1/F(c))

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        return Poly(1) if n == 0 else self * self**(n-1)

    def __call__(self, x):
        if not isinstance(x, Poly):
            x=F(x)
        value=F(0)
        for c in reversed(self):
            value = x*value + c
        return value

    def derivative(self):
        return Poly(i*a for i,a in enumerate(self) if i)

    def primitive(self):
        return Poly([0] + [a/i for i,a in enumerate(self,1)])

    def integral(self, lo, hi):
        q=self.primitive()
        return q(hi)-q(lo)


def main():
    x=Poly([0,1])
    # The early correction integrates 2(h-z)^2 over z in [0,h].
    assert (2*(1-x)**2).integral(0,1)==F(2,3)
    # Multiply each t-integral by 48 beta. For beta<=2 the extra
    # cubic integral starts at beta/2; substitute t=beta/2+u/2.
    early=48*x-48*(x**2).integral(0,1)
    correction=4*(x**3).integral(0,2-x)
    assert correction==(2-x)**4
    # 4 B(t) is the survival probability of beta R+Z.
    # Integrate over t first and then R to obtain (beta+Z-1)^2/(2 beta).
    tail=6*(x**2).integral(x-1,x)
    assert tail==2*(x**3-(x-1)**3)

    # J_0'(L) = integral from L-1 to L of phi(y) dy.
    slopes=[(2*x).integral(0,x),
            (2*x).integral(x-1,1)+x-1,
            Poly(1)]
    assert slopes==[x**2, 1+(x-1)*(2-x), Poly(1)]
    J=[]
    area=[]
    for i,slope in enumerate(slopes):
        initial=0 if not J else J[-1](i)
        so_far=0 if not area else area[-1](i)
        J.append(initial+slope.integral(i,x))
        area.append(so_far+J[-1].integral(i,x))
        assert J[-1].derivative()==slope and J[-1](i)==initial
        assert area[-1].derivative()==J[-1] and area[-1](i)==so_far
    assert J==[x**3/3, -x**3/3+3*x**2/2-x+F(1,6), x-F(1,2)]
    # W-B >= J_0(L)/(4 beta); dL=-2dt.
    P=early+tail+correction+6*area[1]
    Q=early+tail+6*area[2]
    assert P==x**4/2-5*x**3+27*x**2+11*x+2
    assert Q==9*x**2+39*x-14
    assert P(2)==Q(2)

    # F = P(x) x^(-3/2) on [1,2]; Q replaces P on [2,infinity).
    def numerator(p):
        return 2*x*p.derivative()-3*p
    C=5*x**3-20*x**2+14*x+6
    assert 2*numerator(P)==(x-2)*C
    assert numerator(Q)==3*(x-2)*(3*x-7)
    assert C.derivative()==15*x**2-40*x+14
    assert max(C.derivative()(1),C.derivative()(2))<0
    a,b=F(7,5),F(141,100)
    assert C(a)==F(3,25) and C(b)==-F(1179,200000)
    drop=(b-a)*(2-a)*C(a)/4
    assert drop==F(9,50000)
    at_a=P(a)**2/a**3
    assert P(a)>0 and at_a==1248+F(268801,4287500)
    assert 36**2>at_a>1248+F(1,20) and 72*drop<F(1,20)
    c=F(7,3)
    assert Q(c)>0 and Q(c)**2/c**3==F(8748,7)>1248
    assert F(2*1248,48**2)==F(13,12)
    print("J0, both area polynomials and derivatives verified")
    print("near the first minimum: F(7/5)^2 =",at_a,"; drop in F <=",drop)
    print("F(7/3)^2 =",Q(c)**2/c**3,"; Phi^2 > 13/12")


if __name__=="__main__":
    main()

