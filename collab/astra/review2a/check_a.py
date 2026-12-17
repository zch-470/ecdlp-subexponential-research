"""Independent checks for Neon's Track 2A §§2.1-2.2, 3.4-3.5.
Run python -B check_a.py [--compare-neon]. Requires numpy and mpmath.
The optional comparison reads Neon's script with no bytecode or file writes.
"""
import os
import sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.dont_write_bytecode=True
from math import comb, isqrt, factorial, log, pi, sqrt, erf, erfc
from pathlib import Path
import runpy
import mpmath as mp
import numpy as np


def moments(limit,d):
    """Integer power sums over [0,limit], including 0^0=1."""
    ans=[]
    for j in range(d+1):
        val=(limit+1)**(j+1)-sum(comb(j+1,k)*v for k,v in enumerate(ans))
        assert val%(j+1)==0
        ans.append(val//(j+1))
    return ans


def taylor_nonnegative(a,b,c,den,P=12):
    # Exact integer implementation for a toy degree chosen by the precise
    # Lagrange bound at the largest retained argument. A tighter radius than
    # the note is used, still with the explicit exponent-tail bound below.
    assert a*c>b*b and b>=0
    K=P+4
    x,y=isqrt(K*den//a),isqrt(K*den//c)
    B=1<<80
    A=int(mp.floor(mp.pi*B))
    upper=(A*(a*x*x+2*b*x*y+c*y*y)+B*den-1)//(B*den)
    d=1
    while upper**d * (1<<(P+20))*K>factorial(d):
        d+=1
    mx,my=moments(x,2*d),moments(y,2*d)
    # Coefficient j represents X^j Y^(2r−j) in the integral numerator Q^r.
    coeff=[1]
    numerator,denominator=0,1
    sign_powers=1
    for r in range(d):
        mass=sum(t*mx[j]*my[2*r-j] for j,t in enumerate(coeff))
        if r:
            numerator*=B*den*r
            denominator*=B*den*r
        numerator+=sign_powers*mass
        sign_powers*=-A
        z=[0]*(len(coeff)+2)
        for j,t in enumerate(coeff):
            z[j]+=c*t
            z[j+1]+=2*b*t
            z[j+2]+=a*t
        coeff=z
    ans=mp.mpf(numerator)/denominator
    if b==0:
        def half(z):
            z=mp.mpf(z)/den
            if z<1:
                return (1+mp.jtheta(3,0,mp.exp(-mp.pi/z))/mp.sqrt(z))/2
            return (1+mp.jtheta(3,0,mp.exp(-mp.pi*z)))/2
        ref=half(a)*half(c)
    else:
        ref=mp.fsum(mp.exp(-mp.pi*(a*i*i+2*b*i*j+c*j*j)/den)
                    for i in range(2*x+8) for j in range(2*y+8))
    err=abs(ans-ref)/ref
    assert err<2**(-P)
    print("Taylor box",x,y,"degree",d-1,"relative",mp.nstr(err,5))


def t1_reference(a,xi,x0,limit):
    return mp.fsum(mp.exp(-mp.pi*a*(j-x0)**2+2*mp.pi*1j*xi*j)
                   for j in range(limit))


def b3c_reference():
    alpha=mp.mpf("0.28")
    # Rational rounding to 49 decimals. g_4 at x_2^*=20 nearly vanishes.
    delta=mp.mpf("0.0002304179583401655578007028664849827893008427454")
    s=mp.ceil(mp.sqrt((100*mp.log(2)+25)/mp.pi)/alpha)
    assert s==20 and abs(delta-(3-mp.sqrt(6))/(2*mp.pi*(s-mp.mpf(".5"))**2))<mp.mpf("1e-49")
    total=mp.mpf(0)
    for y in range(650):
        center=alpha*y
        n=int(mp.nint(center))
        total+=mp.exp(-mp.pi*delta*y*y)*mp.fsum(
            mp.exp(-mp.pi*(x-center)**2) for x in range(max(0,n-10),n+11))
    return [[1,-alpha],[-alpha,alpha*alpha+delta]],total


def compare_source():
    path=Path(__file__).resolve().parents[2]/"neon"/"track2_orthant_algo"/"verify_track2_algo.py"
    source=runpy.run_path(str(path))
    T=source["T1_oscillatory_halfline"]
    for aa,xi,x0 in [("1e-4",".25","-.5"),("1e-5",".5","2000.5")]:
        a,f,x=map(mp.mpf,(aa,xi,x0))
        estimate=T(a,f,x,P_bits=100)
        if x<0:
            ref=t1_reference(a,f,x,1000)
        else:
            # Pair n with 4001−n. The remaining alternating tail is positive.
            ref=mp.fsum((-1)**j*mp.exp(-mp.pi*a*(j-x)**2) for j in range(4002,5500))
        err=abs(estimate-ref)/abs(ref)
        assert err>mp.mpf("1e-15") and err>2**(-100)
        print("Neon T1",aa,xi,x0,"relative",mp.nstr(err,10))
    G,ref=b3c_reference()
    estimate,name=source['solve_2d_orthant_exact'](G,P_bits=100)
    err=abs(estimate-ref)/ref
    print("Neon",name,"estimate",mp.nstr(estimate,25),"ref",mp.nstr(ref,25),"relative",mp.nstr(err,10))
    assert "3c" in name and err>mp.mpf("1e-14") and err>2**(-100)


def rank(T,tol):
    v=np.linalg.svd(T,compute_uv=False)
    return int(np.count_nonzero(v>tol*v[0]))


def qtt():
    phi=(1+sqrt(5))/2
    for n in (4,8,16,32):
        L=n*n
        x,y=np.ogrid[:L,:L]
        for tag,s,c in [('45',1/sqrt(2),1/sqrt(2)),('gold',phi/sqrt(1+phi**2),1/sqrt(1+phi**2)),
                        ('other_sign',1/sqrt(2),-1/sqrt(2))]:
            T=np.exp(-pi*((s*x-c*y)**2+((c*x+s*y)/L)**2))
            # Entire matrix, no elimination by a row threshold.
            i,j=np.ogrid[:L,:L]
            R=T[(i//n)*n+j//n,(i%n)*n+j%n]
            r1=rank(T,1e-6)
            sv=np.linalg.svd(R,compute_uv=False)
            r2,r3=[int(np.count_nonzero(sv>tol*sv[0])) for tol in (1e-6,1e-12)]
            print("QTT",tag,L,"coord",r1,"middle",r2,"at 1e-12",r3)
            if tag=="other_sign":
                assert r1<6
            elif tag=="gold":
                assert r2>=n
            elif n==4:
                assert r3>8


def mordell():
    # Actual discrete derivative. The comparison with the continuous
    # determinant is diagnostic only. t=e^u,d=e^v.
    for L in (16,64,256,1024):
        u=np.linspace(-2*log(L),0.,161)
        t=np.exp(u)
        x=np.arange(1,6*L+1,dtype=float)
        E=np.exp(-pi*t[:,None]*x**2)*x[None,:]
        W=np.zeros_like(E)
        trunc=np.array([erfc(sqrt(pi)*v/L) for v in x])
        full_mass=cut_mass=0.
        for k in range(-8,9):
            sl=slice(max(0,-k),min(len(x),len(x)-k))
            sr=slice(max(0,k),min(len(x),len(x)+k))
            a,b=x[sl],x[sr]
            values=np.exp(-pi*(.5*k*k+.5*((a+b)/L)**2))*(-np.expm1(-2*pi*(1-L**(-2))*a*b))
            W[:,sl]+=E[:,sr]*values
            full_mass+=2*values.sum()
            cut_mass+=2*(values*trunc[sl]*trunc[sr]).sum()
        t1,t2=t[:,None],t[None,:]
        K=2*np.sqrt(t1*t2)*(W@E.T)
        J=(t1*t2)**.25*K
        det=1/L**2+.5*(1+1/L**2)*(t1+t2)+t1*t2
        cont=.5*(1-1/L**2)*np.sqrt(t1*t2)/(2*pi*det**1.5)
        assert np.allclose(J,J.T)
        assert np.max(J/(4*np.exp(-.75*np.abs(u[:,None]-u[None,:]))))<1
        mask=(np.maximum(t1,t2)<=1/16)&(np.abs(u[:,None]-u[None,:])<=.5)
        assert np.min(J[mask])>2**(-12)
        loss=1-cut_mass/full_mass
        assert loss>.1 and abs(K[-1,-1]-cont[-1,-1])>.001
        print("discrete Mordell",L,"ranks",rank(K,1e-4/L),rank(J,1e-6),
              "lower cutoff lost",round(loss,6),"K(0,0)",round(K[-1,-1],7),
              "continuous",round(cont[-1,-1],7))


if __name__=="__main__":
    assert __debug__
    mp.mp.dps=75
    if "--compare-neon" in sys.argv:
        compare_source()
        mp.mp.dps=75
    for params in [(5,2,8,1),(8,7,8,4),(1,0,4,256)]:
        taylor_nonnegative(*params)
    qtt()
    mordell()
    print("PASS")

