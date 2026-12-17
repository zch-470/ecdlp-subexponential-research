"""
Exploration script 3: Test whether the weight-1 modular forms h_mu(tau) in
eta(tau)^3 * theta_1(b*z, tau) / theta_1(z, tau) are positive-definite (imaginary
quadratic / CM) binary theta series, or genuinely real-quadratic indefinite theta series!

Key test: For a single binary positive-definite theta series of discriminant -d < 0,
every prime p with a(p) != 0 must satisfy Kronecker(-d, p) != -1 (in fact split/ramify
in Q(sqrt(-d))). Even for a linear combination of M positive-definite theta series,
we can check:
1. Express c(D, mu) directly via the indefinite form 4D = (b^2-1)X^2 - Y^2.
2. Check for b = 3, 5, 7, 9, 11 whether there exists ANY imaginary quadratic -d < 0
   such that every prime factor of D (with odd multiplicity) splits in Q(sqrt(-d))!
3. Check the EXACT Hecke / character structure of h_mu(tau).
"""
from test_theta_expansions import H_b_tate_eq126
import math

def factor_odd_part(n):
    """Return set of odd primes dividing n to an odd power (squarefree part)."""
    res = set()
    d = 2
    while d * d <= n:
        cnt = 0
        while n % d == 0:
            n //= d
            cnt += 1
        if cnt % 2 == 1:
            res.add(d)
        d += 1
    if n > 1:
        res.add(n)
    return res

def kronecker_sym(a, p):
    """Legendre symbol (a / p) for odd prime p."""
    if p == 2:
        return 0
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1

def check_real_vs_imag(b, max_t):
    m = (b * b - 1) // 2
    two_m = 2 * m
    half_bm1 = (b - 1) // 2
    H = H_b_tate_eq126(b, max_t)

    by_mu = {}
    for e, zd in H.items():
        for w, c in zd.items():
            r = w - half_bm1
            D = 4 * m * e + (b * b - 1) // 4 - r * r
            mu = r % two_m
            by_mu.setdefault(mu, {})[D] = c

    print(f"\n================ b = {b}, 2m = {two_m}, b^2-1 = {b*b-1} ================")
    # Check mu = 0 and mu = 1 and mu = (b-1)//2
    for mu in [0, 1, half_bm1]:
        d_dict = by_mu.get(mu, {})
        r_min = mu if mu <= m else mu - two_m
        D_max = 4 * m * max_t + (b * b - 1) // 4 - r_min * r_min
        Ds = [D for D in sorted(d_dict) if D <= D_max]
        # Collect all primes p > 2*b dividing some D with odd multiplicity!
        odd_primes = set()
        for D in Ds:
            for p in factor_odd_part(D):
                if p > 2 and (b * b - 1) % p != 0:
                    odd_primes.add(p)
        # Test real quadratic d_real = b^2 - 1:
        real_bad = [p for p in sorted(odd_primes) if kronecker_sym(b * b - 1, p) == -1]
        # Test ALL imaginary discriminants -d (1 <= d <= 500):
        good_imag = []
        for d in range(1, 500):
            # skip if d is not squarefree
            sq = False
            for q in range(2, int(math.isqrt(d)) + 1):
                if d % (q * q) == 0:
                    sq = True
                    break
            if sq:
                continue
            bad = [p for p in odd_primes if kronecker_sym(-d, p) == -1 and d % p != 0]
            if not bad:
                good_imag.append(-d)
        # Also test ALL real discriminants +d (2 <= d <= 500):
        good_real = []
        for d in range(2, 500):
            sq = False
            for q in range(2, int(math.isqrt(d)) + 1):
                if d % (q * q) == 0:
                    sq = True
                    break
            if sq:
                continue
            bad = [p for p in odd_primes if kronecker_sym(d, p) == -1 and d % p != 0]
            if not bad:
                good_real.append(d)
        print(f"  mu={mu}: #Ds={len(Ds)}, #odd_primes={len(odd_primes)}, sample primes={sorted(odd_primes)[:10]}")
        print(f"    (b^2-1)/p == -1 exceptions: {real_bad[:10]}")
        print(f"    Compatible REAL Q(sqrt(+d)) (d<=500): {good_real}")
        print(f"    Compatible IMAG Q(sqrt(-d)) (d<=500): {good_imag}")
        # Check the first few D values and their signs!
        if len(Ds) > 0:
            g = math.gcd(*Ds)
            print(f"    gcd of Ds = {g}; D/g with coeffs: " +
                  ", ".join(f"{D//g}:{d_dict[D]:+d}" for D in Ds[:12]))

if __name__ == "__main__":
    for b, max_t in [(3, 45), (5, 35), (7, 30), (9, 25), (11, 20)]:
        check_real_vs_imag(b, max_t)
