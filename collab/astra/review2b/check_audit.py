"""Astra independent Track 2B audit. Python 3.10+, standard library only.
The precision counterexamples use exact inequalities. Decimal examples and
finite tables illustrate the analytical estimates; no complexity is measured.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt
from random import Random


def pi():
    def atan(n):
        t = D(1)/n
        s = t
        for j in range(1, 3*len(str(D(1)/7))):
            t /= -n*n
            s += t/(2*j+1)
        return s
    return 16*atan(5)-4*atan(239)


def a1():
    # 0.69 < log(2) < 0.70 and 3.14 < pi < 22/7 certify alpha=2.
    assert 8*F(69,100)+4 > 3*F(22,7)
    assert 8*F(7,10)+4 < 6*F(314,100)
    p, alpha, p1 = 8, 2, 17
    assert p1 == (4*p+2)//3+6
    lower = sum(F(628,100)**k/factorial(k) for k in range(26))
    ratio = 2*lower*F(2)**(p-p1)
    assert ratio > 2
    print(f"A1: P=8 alpha=2 P'=17. Certified noise / target > {float(ratio):.6f}")
    for s in (2,8,32):
        # G=2^(-s^2) I_s has condition number 1.  By full Poisson,
        # Theta_G(0) >= det(G)^(-1/2). With h=0 and alpha=1:
        log_theta = F(s**3,2)
        log_kappa_tilde = s*s
        print(f"A1: s={s} log2(theta)>={log_theta} log2(cond_tilde)={log_kappa_tilde}")
    # Check a simple rational envelope allowing the full tilted theta.
    # e^(pi*alpha) <= 2^((P+6)/3+5) if alpha <= (P+6)*ln(2)/(3pi)+1.
    for p in range(1,10001):
        noise = 3 * F(2)**(((p+6+2)//3)+5+p-((4*p+2)//3+12))
        assert noise + F(2,64) <= F(1,4)
    print("A1: 10000 repaired rounding envelopes passed.")


def encode(n, clauses):
    # Base 10, two items per truth choice and slack digits 1,2 per clause.
    a = []
    for i in range(1,n+1):
        for sign in (1,-1):
            a.append(10**(i-1) + sum(c.count(i*sign)*10**(n+j)
                                      for j,c in enumerate(clauses)))
    for j in range(len(clauses)):
        a.extend([10**(n+j), 2*10**(n+j)])
    b = sum(10**i for i in range(n)) + 4*sum(10**(n+j) for j in range(len(clauses)))
    return a,b


def a2():
    rng = Random(172024)
    tests = 0
    for n in (1,2,3):
        for m in (1,2,3):
            for _ in range(12):
                clauses = [tuple(rng.choice((-1,1))*rng.randint(1,n) for _ in range(3))
                           for _ in range(m)]
                a,b = encode(n,clauses)
                sat = sum(all(any(bits[abs(t)-1] == int(t > 0) for t in c)
                              for c in clauses) for bits in product((0,1),repeat=n))
                counts = Counter({0:1})
                for w in a:
                    counts.update({x+w:r for x,r in counts.items()})
                assert sat == counts[b] and len(a) == 2*n+2*m
                tests += 1
    print(f"A2: {tests} parsimonious formula -> positive subset-sum checks passed.")
    with localcontext() as ctx:
        ctx.prec = 125
        p = pi()
        # Replicate the s=5, tau=2 test's actual adversarial error at T=14.
        a, target, tau = [2,3,5,7,10], 14, 2
        s = len(a)
        counter = Counter()
        for t in range(1,3):
            for x in product(range(4),repeat=s):
                u = sum(a[i]*x[i] for i in range(s))-target*t
                e4 = 8*u*u+sum((2*z-t)**2 for z in x)+4*s*t*t-5*s
                counter[e4] += 1
        val = sum(n*(-p*tau*e/4).exp() for e,n in counter.items())
        noisy = val + 2*(p*tau*5*s/4).exp()*D(2)**-72
        assert noisy-1 > D('0.000025')
        print(f"A2: actual scaled error on T=14, (+,-) noise = {noisy-1:.8e}")
        # New one-call variant uses lambda=2s, tau=s, alpha=s.
        ncases = 0
        for a in ([1,1], [1,3], [1,2,3], [2,3,5,7]):
            s = len(a)
            assert s >= 2
            tau, lam = s, 2*s
            for target in range(1,sum(a)+1):
                exact = sum(sum(z*w for z,w in zip(x,a)) == target
                            for x in product((0,1),repeat=s))
                ctr = Counter()
                for t in range(3):
                    for x in product(range(5),repeat=s):
                        if t == 0 and not any(x):
                            continue
                        err = sum(z*w for z,w in zip(x,a))-target*t
                        e4 = 4*lam*err**2+sum((2*z-t)**2 for z in x)+4*s*t*t-5*s
                        assert e4 >= 0
                        ctr[e4] += 1
                signal = sum(n*(-p*tau*e/4).exp() for e,n in ctr.items())
                bound = 2*(p*tau*5*s/4).exp()*D(2)**(-7*s*s-20)
                assert abs(signal-exact)+bound < D('0.01')
                ncases += 1
        print(f"A2: {ncases} numerical one-call subset-sum examples passed.")


def a3():
    # On x=(t,-t,0), theta >= (2 epsilon)^(-1/2) by Poisson.  This uses
    # only the full lattice in the error normalization, not orthant points.
    M = 100
    theta_lower = 7*M*(M+1)  # smaller than sqrt(50)*M*(M+1)
    assert 7*7 < 50
    noise_lower = F(theta_lower,2**11)
    assert noise_lower > 34
    print(f"A3: (1,1), b=L=100. Certified allowed scaled noise > {float(noise_lower):.6f}")
    # The same objection persists after making epsilon rational.
    assert F(16*M*(M+1),2**11) > 78
    with localcontext() as ctx:
        ctx.prec = 100
        p = pi()
        adv = (3*p).exp()*D(2)**-29
        assert adv > D('4e-7')
        print(f"A3: script +/-2^-29 after e^(3pi) scaling = {adv:.8e}")
        cases = [
            ([[1,1]], [100], 100, 101),
            ([[3,5,7]], [29], 29, 6),
            ([[1,-1,0],[1,1,1]], [0,9], 9, 5),
            ([[1,1,0,0],[0,0,1,1],[1,0,1,0]], [5,4,6], 6, 4),
            ([[1,1]], [-9], 4, 0),
            ([[2,3]], [0], 0, 1),
        ]
        for A, b, L, expected in cases:
            s = len(A[0])
            # Each instance has trivial nonnegative kernel.
            d = 1024*(s+1)*(L+1)**(s+2)
            R = s*(2*d).bit_length()
            alpha = R + 8
            P = 6*alpha + R + 6
            solutions = [x for x in product(range(L+1),repeat=s)
                         if all(sum(t*u for t,u in zip(row,x)) == z for row,z in zip(A,b))]
            signal = sum((-p*sum(t*t for t in x)/d).exp() for x in solutions)
            assert len(solutions) == expected
            # Bound the omitted t=0, t=1 non-solutions, t>=2 and oracle noise
            # with e^(-pi) < 1/8 and e^pi < 32.
            rest = (F(2)**R*(F(8)**-alpha + F(8)**(-2*alpha) + 2*F(8)**(-3*alpha))
                    + F(2)**(R+1+5*alpha-P))
            assert abs(signal-expected)+D(rest.numerator)/rest.denominator < D('0.005')
        print(f"A3: {len(cases)} repaired rational single-call extraction examples passed.")


def a4():
    checks = tuples = 0
    for K in [1,3,8,17,25,42]:
        T = 2*isqrt(K)+4
        for b in [1,3,5,11,17]:
            # Exponents at <=K. Give a reflection-invariant upper radius wide
            # enough for every necessary term, including K < 4b^2 toy checks.
            V = (2*T+1)**2 + (T+1)**2 + (K+b*(T+1))**2
            ang = Counter()
            theta = []
            for l in range(-T,T+1):
                tl = l*(l-1)//2
                if tl > K:
                    continue
                theta.append((tl,l,(-1)**(l % 2)))
                for nu in range(-T,T+1):
                    base = tl+nu*(nu+1)//2
                    if base > K:
                        continue
                    room = V-(2*l-1)**2-nu*nu
                    if room < 0:
                        continue
                    for w in range(-isqrt(room),isqrt(room)+1):
                        k = w-b*l
                        # Involutive unimodular replacement for the k<0 arm.
                        y = b*l-w-1
                        assert b*l-y-1 == w and (y >= 0) == (k < 0)
                        chi = int(nu >= 0) - int(y >= 0)
                        if not chi:
                            continue
                        deg = base+nu*k
                        assert deg >= 0
                        if deg <= K:
                            ang[deg,w] += chi*(-1)**((l+nu)%2)
                            tuples += 1
            # Check theta(Z)*angular = Lambda(t)*theta(Z^b) as Laurent
            # polynomials through K, independently of the pairing proof.
            left = Counter()
            for (i,w),value in ang.items():
                for j,l,c in theta:
                    if i+j <= K:
                        left[i+j,w+l] += c*value
            lam = [1]+[0]*K
            for j in range(1,K+1):
                for _ in range(3):
                    for i in range(K,j-1,-1):
                        lam[i] -= lam[i-j]
            right = Counter()
            for j,l,c in theta:
                for i in range(K-j+1):
                    right[i+j,b*l] += c*lam[i]
            assert left == right
            checks += 1
    # Bound the exact dyadic interpolation geometry of the modified A4 proof.
    for j in range(1,257):
        r = F(1,2**j)
        assert (1-r/4)**2 * (1+r+r*r/2) >= 1
        assert (1-15*r/64)/(1-9*r/64) <= 1-3*r/32
    print(f"A4: {checks} exact Laurent identities, {tuples} retained angles, 256 disk bounds passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    a1()
    a2()
    a3()
    a4()
    print("PASS. All negative tests are counterexamples to the specified claims.")

