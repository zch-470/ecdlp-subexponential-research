"""Fixed Gaussian identities only. Run with mpmath. No external inputs."""
from fractions import Fraction as F
from itertools import product
import mpmath as mp

# Exact two-dimensional phase and half-coset check, with a nondiagonal D.
D2 = ((F(1, 5), F(-2, 11)), (F(-2, 11), F(3, 7)))
a2 = (F(1, 3), F(-2, 7))
g2 = (F(2, 9), F(4, 13))
f2 = (F(-1, 6), F(3, 8))
b2 = (F(2, 5), F(5, 17))
bits = list(product(range(2), repeat=2))
nd = 0
for alpha, rho, m, k in product(bits, bits, product(range(-1, 2), repeat=2), product(range(-1, 2), repeat=2)):
    u = tuple(2*m[i]+alpha[i] for i in range(2))
    p = tuple(u[i]-a2[i] for i in range(2))
    q = tuple(k[i]-sum(D2[j][i]*u[j] for j in range(2))-g2[i]+F(rho[i], 2) for i in range(2))
    qhat = tuple(k[i]+F(rho[i], 2)-sum(2*D2[j][i]*(m[j]+F(alpha[j], 2)) for j in range(2))-g2[i] for i in range(2))
    assert q == qhat
    old = sum((f2[i]+F(rho[i], 2))*(a2[i]+p[i])-b2[i]*q[i] for i in range(2))
    new = sum(f2[i]*(a2[i]+p[i])-b2[i]*qhat[i]+F(rho[i]*alpha[i],2) for i in range(2))
    assert (old-new).denominator == 1
    nd += 1

# Compare a direct one-dimensional child Gram product, the separate Poisson
# sums, and the single half-translate table (G4) on a fixed real metric.
mp.mp.dps = 75
one = mp.mpf(1)
pi = mp.pi
def phase(x):
    return mp.exp(2j*pi*x)
A, a, C, b, c = one*5/7, one*2/9, -one*3/19, one*4/13, one/11
D, B = 4*C, 2*A
col = {}
for ee in (0,1):
    col[ee] = sum(mp.exp(-pi*A*(2*x+ee-a)**2)*phase(C*(2*x+ee)**2+b*(2*x+ee)+c) for x in range(-12,13))
err0 = err1 = mp.mpf(0)
for ee, eta in product((0,1),repeat=2):
    ae, az = (a-ee)/2, (a-eta)/2
    ap, bp = ae+az, ae-az
    be, bz = 2*b+D*ee, 2*b+D*eta
    f0, g0 = (be-bz)/2, (be+bz)/2
    cp = C*(ee**2-eta**2)+b*(ee-eta)
    separate = mp.mpc(0)
    for rho in (0,1):
        f, g = f0+one*rho/2, g0-one*rho/2
        subtotal = mp.mpc(0)
        for u,k in product(range(-14,16), range(-26,27)):
            p, q = u-ap, k-D*u-g
            subtotal += mp.exp(-pi*(B*p*p+q*q/B))*phase(f*p-bp*q)
        separate += phase(cp+f*ap)*subtotal/(2*mp.sqrt(B))
    packed = mp.mpc(0)
    for alpha,rho in product((0,1),repeat=2):
        subtotal = mp.mpc(0)
        for m,k in product(range(-7,8), range(-26,27)):
            p, q = 2*m+alpha-ap, k+one*rho/2-2*D*(m+one*alpha/2)-g0
            subtotal += mp.exp(-pi*(B*p*p+q*q/B))*phase(f0*p-bp*q)
        packed += (-1)**(alpha*rho)*subtotal
    packed *= phase(cp+f0*ap)/(2*mp.sqrt(B))
    direct = col[ee]*mp.conj(col[eta])
    err0 = max(err0,abs(direct-packed))
    err1 = max(err1,abs(separate-packed))
assert err0 < mp.mpf('1e-68') and err1 < mp.mpf('1e-68')
print('2D exact phases:', nd)
print('1D direct vs packed max error:', mp.nstr(err0,8))
print('1D separate vs packed max error:', mp.nstr(err1,8))
