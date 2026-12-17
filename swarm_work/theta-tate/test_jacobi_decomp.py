"""
Exploration script 2: Inspect the Eichler-Zagier theta decomposition of
Phi_b(z, tau) = eta(tau)^3 * theta_1(b*z, tau) / theta_1(z, tau)
              = t^{1/8} * Z^{-(b-1)/2} * Lambda(t) * H_b(Z, t).
Here weight k = 3/2, index m = (b^2 - 1) / 2.
For each residue class mu mod 2m = b^2 - 1, extract the weight-1 modular form h_mu(tau)
as a series in q_D = t^{1/(4m)} (indexed by discriminant D = 4*m*n - r^2)!
"""
from test_theta_expansions import H_b_tate_eq126, T

def inspect_jacobi_components(b, max_t):
    m = (b * b - 1) // 2
    two_m = 2 * m  # = b^2 - 1
    half_bm1 = (b - 1) // 2
    H = H_b_tate_eq126(b, max_t)
    # In Phi_b = t^{1/8} Z^{-(b-1)/2} * H:
    # A term c * t^e * Z^w corresponds to n = e + 1/8, r = w - (b-1)/2.
    # Discriminant D = 4*m*n - r^2 = 4*m*e + m/2 - r^2.
    # Notice 4*m*n = 4*m*e + (b^2 - 1)/4 = integer! (since b is odd, 8 | b^2 - 1, so m/2 = (b^2-1)/4 is an integer!)
    print(f"\n================ b = {b}, m = {m}, 2m = {two_m} ================")
    # Check that coefficient of (e, w) depends ONLY on (r mod 2m, D)!
    by_mu = {}
    min_D = 10**9
    for e, zd in H.items():
        for w, c in zd.items():
            r = w - half_bm1
            D = 4 * m * e + (b * b - 1) // 4 - r * r
            if D < min_D:
                min_D = D
            mu = r % two_m
            if mu not in by_mu:
                by_mu[mu] = {}
            if D in by_mu[mu]:
                assert by_mu[mu][D] == c, f"Not a Jacobi form?! mu={mu}, D={D}, {by_mu[mu][D]} vs {c}"
            else:
                by_mu[mu][D] = c
    print(f"Verified exact Jacobi theta-decomposition! min discriminant D = {min_D} (theory (b-1)/2 = {half_bm1}? Wait: D = 4m*n - r^2 = {2*(b-1)}?)")
    # Wait: 4*m*(1/8) - ((b-1)/2)^2 = (b^2-1)/4 - (b-1)^2/4 = (b-1)/2! Let's check!
    # Print h_mu for small mu:
    for mu in range(min(two_m, 14)):
        d_dict = by_mu.get(mu, {})
        # Only print D values that are guaranteed complete (from e <= max_t at smallest |r| in class mu)
        r_min = mu if mu <= m else mu - two_m
        D_max_complete = 4 * m * max_t + (b * b - 1) // 4 - r_min * r_min
        items = [(D, c) for D, c in sorted(d_dict.items()) if D <= min(D_max_complete, 4 * m * 8)]
        # Also check if D is always a sum of squares or quadratic form!
        print(f"  mu={mu:2d} (r_min={r_min:3d}): " + ", ".join(f"D={D}:{c:+d}" for D, c in items[:12]))

    # Check if |c| is bounded or grows!
    all_c = [abs(c) for d in by_mu.values() for c in d.values()]
    print(f"  max |c(D, mu)| observed = {max(all_c)}, distinct values = {sorted(set(all_c))[:15]}")

    # Check if Phi_b(z, tau) at D <= 500 has ONLY specific D values (like squares or norms in Q(sqrt(-d)))!
    for mu in range(min(two_m, 6)):
        d_dict = by_mu.get(mu, {})
        r_min = mu if mu <= m else mu - two_m
        D_max_complete = 4 * m * max_t + (b * b - 1) // 4 - r_min * r_min
        Ds = [D for D in sorted(d_dict) if D <= D_max_complete]
        # Factor out gcd of Ds?
        print(f"  mu={mu} non-zero D list (up to {D_max_complete}): {Ds[:20]}")

if __name__ == "__main__":
    for b, max_t in [(3, 40), (5, 35), (7, 25)]:
        inspect_jacobi_components(b, max_t)
