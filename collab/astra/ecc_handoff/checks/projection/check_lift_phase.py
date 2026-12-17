"""Toy finite fields: the two-lift difference correlation, with no external packages.

We test actual ordered differences at every internal phase, Fourier completion,
and the character decomposition on the norm-one subgroup. Floating point is
used only to check short sums of roots of unity; interval events are exact.
"""
from collections import Counter
from cmath import exp, pi
from math import sqrt


class Field:
    """F_q[T]/(T^2-A-BT), with a primitive T chosen by finite enumeration."""
    def __init__(self,q):
        self.q=q
        self.v=q*q-1
        self.one=(1,0)
        for A in range(1,q):
            for B in range(q):
                self.A,self.B=A,B
                powers=[]
                x=self.one
                for _ in range(self.v):
                    powers.append(x)
                    x=self.mul(x,(0,1))
                if x==self.one and len(set(powers))==self.v:
                    self.powers=powers
                    self.log={x:i for i,x in enumerate(powers)}
                    return
        raise AssertionError("no primitive T")

    def mul(self,x,y):
        a,b=x
        c,d=y
        return ((a*c+self.A*b*d)%self.q,(a*d+b*c+self.B*b*d)%self.q)

    def sub(self,x,y):
        return ((x[0]-y[0])%self.q,(x[1]-y[1])%self.q)

    def exponent(self,k):
        return self.powers[k%self.v]

    def one_minus_exp(self,k):
        return self.log[self.sub(self.one,self.exponent(k))]

    def bose(self):
        return {i for i,x in enumerate(self.powers) if x[1]==1}

    def first_endpoints(self):
        q,v=self.q,self.v
        A=self.bose()
        lookup={(i-j)%v:i for i in A for j in A if i!=j}
        assert len(A)==q and len(lookup)==q*(q-1)
        delta=self.log[self.sub(self.exponent(1),self.exponent(q))]
        for z in range(v):
            assert (z in lookup)==bool(z%(q+1))
            if z in lookup:
                # P(u)=delta (1-u)^q/(1-u^(q-1)).
                logp=delta+q*self.one_minus_exp(z)-self.one_minus_exp((q-1)*z)
                assert lookup[z]==logp%v
        return lookup


def check_characters(field,N,lookup,root):
    q,v=field.q,field.v
    differences={z:(lookup[z]-lookup[(z-N)%v])%v
                 for z in lookup if (z-N)%v in lookup}
    # The two exceptional roots 1,c^{-1} do not contribute.
    ratio={z:(field.one_minus_exp(z)-field.one_minus_exp(z-N))%v
           for z in range(v) if z!=0 and z!=N%v}
    norm={j:(field.one_minus_exp((q-1)*(j-N))-field.one_minus_exp((q-1)*j))%v
          for j in range(q+1) if j!=0 and j!=N%(q+1)}
    for z in range(v):
        assert (z in differences)==(z%(q+1) in norm)
        if z in differences:
            assert differences[z]==(q*ratio[z]+norm[z%(q+1)])%v
    count=0
    tol=1e-8
    for ell in range(1,v):
        ghat=[sum(root[(ell*d-j*y*(q-1))%v] for y,d in norm.items())/(q+1)
              for j in range(q+1)]
        assert sum(map(abs,ghat))<=sqrt(q+1)+tol
        b=q*ell%v
        assert b
        classical=[sum(root[(a*z+b*d)%v] for z,d in ratio.items())
                   for a in range(v)]
        assert max(map(abs,classical))<=2*q+tol
        for k in range(v):
            direct=sum(root[(k*z+ell*d)%v] for z,d in differences.items())
            expanded=sum(g*classical[(k+j*(q-1))%v] for j,g in enumerate(ghat))
            assert abs(direct-expanded)<tol
            assert abs(direct)<=2*q*sqrt(q+1)+tol
            count+=1
    return count


def check_intervals(field,N,lookup,root):
    v=field.v
    A=field.bose()
    positives=range(1,(N+1)//2)
    cases=correlations=0
    # For q=5,7 test every window width. Include off-center integer endpoints.
    widths=range(0,N//2+v+1) if field.q<=7 else sorted(
        {0,1,v-1,v,N//2-1,N//2,N//2+1,N//2+v-1,N//2+v} |
        set(range(N//2+2,N//2+v,11)))
    for m in widths:
        l=(v-m+1)//2+(m%3-1)
        r=l+m
        both=Counter()
        for phase in range(v):
            B=[x for x in range(l,r) if (x-phase)%v in A]
            D={x-y for x in B for y in B if (x-y)%v}
            for z in positives:
                direct=(z in D,z-N in D)
                predicted=[]
                for d in (z,z-N):
                    p=lookup.get(d%v)
                    left=l+max(d,0)
                    predicted.append(p is not None and
                                     (p+phase-left)%v<m-abs(d))
                assert tuple(predicted)==direct
                both[z]+=int(all(direct))
                cases+=1
        for z in positives:
            h,j=m-z,m+z-N
            if not (0<j<=h<v and z%v in lookup and (z-N)%v in lookup):
                continue
            delta=lookup[z%v]-lookup[(z-N)%v]
            cross=h*j/(v*v)
            for ell in range(1,v):
                a=(root[-ell*(l+z)%v]-root[-ell*r%v])/(v*(1-root[-ell%v]))
                b=(root[ell*l%v]-root[ell*(r+z-N)%v])/(v*(1-root[ell]))
                cross+=a*b*root[(ell*delta)%v]
            assert abs(cross-both[z]/v)<1e-9
            correlations+=1
    assert correlations>0
    return cases,correlations


def main():
    counts=[0,0,0]
    for q,moduli in [(5,[64,65,66]),(7,[128,129,130]),(11,[324,325])]:
        field=Field(q)
        lookup=field.first_endpoints()
        root=[exp(2j*pi*k/field.v) for k in range(field.v)]
        for N in moduli:
            assert 2*field.v<N<3*field.v
            checks=(check_characters(field,N,lookup,root),
                    *check_intervals(field,N,lookup,root))
            counts=[x+y for x,y in zip(counts,checks)]
            print('q, N, gamma in F_q, counts:',q,N,N%(q+1)==0,checks)
    print('complete sums, phase cases, interval correlations:',tuple(counts))


if __name__=='__main__':
    main()

