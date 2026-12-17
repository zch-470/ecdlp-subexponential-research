"""
Exploration script 6: Check ALL residue classes mu mod (b^2-1) for:
  - b = 3 (b^2-1 = 2*2^2)
  - b = 7 (b^2-1 = 3*4^2)
  - b = 17 (b^2-1 = 2*12^2)
  - b = 9 (b^2-1 = 5*4^2)
to see if b = T_m(2) or T_m(3) makes h_mu(tau) CM (positive-definite!) for ALL mu,
OR whether the character conductor grows with b so general Pell b is STILL non-CM!
"""
from test_theta_expansions import H_b_tate_eq126
from test_real_vs_imag import factor_odd_part, kronecker_sym
import math

def test_all_mu(b, max_t):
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

    # Squarefree list
    sqfree = []
    for d in range(1, 200):
        if all(d % (q * q) != 0 for q in range(2, int(math.isqrt(d)) + 1)):
            sqfree.append(d)

    print(f"\n=== ALL mu check for b = {b} (b^2-1 = {b*b-1}, K = {max_t}) ===")
    non_cm_mus = []
    cm_summary = {}
    for mu in range(m + 1):  # by symmetry mu <-> -mu
        d_dict = by_mu.get(mu, {})
        if not d_dict:
            continue
        r_min = mu
        D_max = 4 * m * max_t + (b * b - 1) // 4 - r_min * r_min
        Ds = [D for D in sorted(d_dict) if D <= D_max]
        odd_primes = set()
        for D in Ds:
            for p in factor_odd_part(D):
                if p > 2 and (b * b - 1) % p != 0:
                    odd_primes.add(p)
        if not odd_primes:
            continue
        good_imag = []
        for d in sqfree:
            if all(kronecker_sym(-d, p) != -1 or d % p == 0 for p in odd_primes):
                good_imag.append(-d)
        if not good_imag:
            non_cm_mus.append((mu, len(odd_primes), sorted(odd_primes)[:8]))
        else:
            cm_summary[mu] = (good_imag[:5], len(odd_primes))
    print(f"  Non-CM mu count: {len(non_cm_mus)}")
    for item in non_cm_mus[:10]:
        print(f"    NON-CM mu={item[0]}: #primes={item[1]}, primes={item[2]}")
    if not non_cm_mus:
        # Check if there is a COMMON imaginary quadratic field across all mu!
        common = set(sqfree)
        for mu, (gi, np) in cm_summary.items():
            # recompute full set for intersection
            pass
        print(f"  ALL mu have compatible imaginary fields! Sample: {list(cm_summary.items())[:10]}")

if __name__ == "__main__":
    test_all_mu(3, 50)
    test_all_mu(7, 45)
    test_all_mu(9, 40)
    test_all_mu(17, 25)
