#!/usr/bin/env python3
"""Independent 80-digit complex-analytic check of §5.2–§5.3 (including MIXED GCD!).

Directly evaluates on a non-rectangular torus C/(Z*omega + Z*omega'):
- Weierstrass sigma(z), eta_omega, eta_omega' (checking Legendre relation = 2*pi*i)
- nu_r, mu_0, xi, b, D, g, r1, D1, eta, t
- G = sum_{i mod M} g_i from §4.3 line 305 (directly from sigma, sigma', eta_{M u_P})
- Eq. (13): g_i = xi^{-i^2} (-1)^i Psi'(i u_P)
- §5.3 Gauss sum factorization:
    G == ((M/r)/D1) * Gamma * R_{A1 + B1}
  where R_{A1 + B1} = sum_{k mod r1} zeta1^{-k^2} (-1)^k Psi'(k * g * u_P) (or 1 if r1 == 1)!
Tests compatible, incompatible, r1=1, g=1, AND MIXED GCD (g=3, r1=3, D1=5, M=135)!
"""
from math import gcd
from mpmath import mp

mp.dps = 80
pi = mp.pi
ii = mp.j


def weierstrass_sigma_setup(omega, omegap):
    """Exact Weierstrass sigma(z) and quasi-periods eta_omega, eta_omegap on Z*omega + Z*omegap."""
    tau = omegap / omega
    assert mp.im(tau) > 0
    q = mp.exp(pi * ii * tau)
    # theta_1(u, q) has periods pi and pi*tau; theta_1'(0) = jtheta(1, 0, q, 1)
    t1p0 = mp.jtheta(1, 0, q, 1)
    t1ppp0 = mp.jtheta(1, 0, q, 3)
    # Standard formula: eta_omega * omega = -(pi^2 / 3) * t1'''(0) / t1'(0)
    # Verify via sigma(z) = (omega / (pi * t1'(0))) * exp(eta_omega * z^2 / (2 * omega)) * t1(pi * z / omega, q)
    # Check Taylor expansion of sigma(z) = z + 0*z^3 + O(z^5):
    # t1(u) = t1'(0) * u + (t1'''(0)/6) * u^3 + ...
    # exp(c * u^2) * (u + (t1'''(0)/(6 t1'(0))) u^3) = u + (c + t1'''(0)/(6 t1'(0))) u^3 + ...
    # Vanishing of z^3 term requires: eta_omega * omega / (2 pi^2) = -t1'''(0) / (6 t1'(0))
    # => eta_omega = -(pi^2 / (3 * omega)) * t1'''(0) / t1'(0)!
    eta_w = -(pi * pi / (3 * omega)) * (t1ppp0 / t1p0)
    eta_wp = (eta_w * omegap - 2 * pi * ii) / omega
    # Verify Legendre relation: eta_w * omegap - eta_wp * omega == 2 * pi * i
    assert abs((eta_w * omegap - eta_wp * omega) - 2 * pi * ii) < mp.mpf('1e-70')

    def sigma(z, deriv=0):
        u = pi * z / omega
        # Reduce u mod pi*tau and pi for numerical stability? Here |Im(z)| is small since z = i * omega / r!
        pref = omega / (pi * t1p0)
        ex = mp.exp(eta_w * z * z / (2 * omega))
        t1 = mp.jtheta(1, u, q)
        if deriv == 0:
            return pref * ex * t1
        t1p = mp.jtheta(1, u, q, 1)
        return pref * ex * ((eta_w * z / omega) * t1 + (pi / omega) * t1p)

    # Sanity checks: sigma(0)=0, sigma'(0)=1, sigma(z+omega) = -exp(eta_w*(z+omega/2)) sigma(z)
    assert abs(sigma(0)) < mp.mpf('1e-75')
    assert abs(sigma(0, 1) - 1) < mp.mpf('1e-75')
    z0 = mp.mpc('0.17', '0.31')
    lhs = sigma(z0 + omega)
    rhs = -mp.exp(eta_w * (z0 + omega / 2)) * sigma(z0)
    assert abs(lhs - rhs) < mp.mpf('1e-70')
    lhs2 = sigma(z0 + omegap)
    rhs2 = -mp.exp(eta_wp * (z0 + omegap / 2)) * sigma(z0)
    assert abs(lhs2 - rhs2) < mp.mpf('1e-70')

    return sigma, eta_w, eta_wp


def main():
    omega = mp.mpc('1.37', '-0.29')
    omegap = omega * mp.mpc('0.23', '0.89')
    sigma, eta_w, eta_wp = weierstrass_sigma_setup(omega, omegap)

    def Psi_deriv(z):
        # Psi(z) = exp(-eta_w * z^2 / (2 * omega)) * sigma(z)
        ex = mp.exp(-eta_w * z * z / (2 * omega))
        return ex * (sigma(z, 1) - (eta_w * z / omega) * sigma(z))

    # Test cases: (M, r, a_twist_list) covering compatible, g=1, r1=1, and MIXED GCD!
    cases = [
        (9, 3, [0, 1, 2, 3]),            # D=1 (compat) and D=3 (r1=1, D1=1)
        (15, 3, [0, 1, 3, 5]),           # D=5 (g=1, r1=3, D1=5)
        (27, 3, [0, 1, 2, 3]),           # D=9 (g=3, r1=1, D1=3!)
        (45, 9, [0, 1, 3, 5]),           # D=5 (g=1, r1=9, D1=5)
        (135, 9, [0, 1, 3, 5, 9, 15]),   # a=1 => D=15 => MIXED GCD: g=3, r1=3, D1=5!
    ]

    max_err = mp.mpf(0)
    total = 0
    for M, r, twists in cases:
        uP = omega / r
        eta_MuP = (M // r) * eta_w
        # §5.2: nu_r = -exp(eta_w * uP / 2) / sigma(uP)^r
        # Cross-check with §2.1 definition using rho(r e) and chi_{r e}(e)!
        rho_r = -mp.exp(eta_w * omega / 2) / (sigma(uP) ** (r * r))
        chi_r = mp.exp(eta_w * uP) / (sigma(uP) ** (2 * r))
        nu_r_21 = rho_r * (chi_r ** (-(r - 1) // 2))
        nu_r_52 = -mp.exp(eta_w * uP / 2) / (sigma(uP) ** r)
        assert abs(nu_r_21 - nu_r_52) / abs(nu_r_52) < mp.mpf('1e-70')

        mu0 = -mp.exp(eta_w * uP / (2 * r)) / sigma(uP)
        assert abs(mu0 ** r - nu_r_52) / abs(nu_r_52) < mp.mpf('1e-70')

        for a in twists:
            xi = mp.exp(2 * pi * ii * a / M)
            mu = xi * mu0
            theta = xi ** r  # = b^{-1}
            # Exact order D of theta = exp(2*pi*i * a*r / M)
            D = M // gcd(M, a * r)
            g = gcd(D, r)
            r1 = r // g
            D1 = D // g
            eta = theta ** g
            t = pow(r1, -1, D1) if D1 > 1 else 0

            # Compute G directly from §4.3 line 305!
            g_vals_43 = []
            g_vals_13 = []
            for i in range(M):
                v43 = ((mu * sigma(uP)) ** (-i * i)) * (sigma(i * uP, 1) - (i * eta_MuP / M) * sigma(i * uP))
                v13 = (xi ** (-i * i)) * ((-1) ** i) * Psi_deriv(i * uP)
                err13 = abs(v43 - v13) / max(1, abs(v13))
                assert err13 < mp.mpf('1e-65'), err13
                max_err = max(max_err, err13)
                g_vals_43.append(v43)
                g_vals_13.append(v13)
            G = mp.fsum(g_vals_43)

            # Compute RHS of §5.3 Gauss sum splitting!
            Gamma = mp.fsum(eta ** (-r1 * l * l) for l in range(D1))
            # Verify |Gamma|^2 == D1
            assert abs(abs(Gamma) ** 2 - D1) < mp.mpf('1e-65')
            zeta1 = (xi ** (g * g)) * (eta ** (-t))
            assert abs(zeta1 ** r1 - 1) < mp.mpf('1e-65')
            if r1 == 1:
                R_sub = mp.mpc(1)
            else:
                R_sub = mp.fsum((zeta1 ** (-k * k)) * ((-1) ** k) * Psi_deriv(k * g * uP) for k in range(r1))
            G_split = ((M // r) // D1) * Gamma * R_sub
            err_split = abs(G - G_split) / max(mp.mpf('1e-50'), abs(G_split))
            assert err_split < mp.mpf('1e-50'), (M, r, a, G, G_split, err_split)
            assert abs(G) > mp.mpf('1e-40'), (M, r, a, D, g, r1, D1, abs(G))
            max_err = max(max_err, err_split)
            total += 1
            if (g > 1 and r1 > 1 and D1 > 1) or abs(G) < mp.mpf('1e-10'):
                print(f"  (M={M}, r={r}, a={a}): D={D}, g={g}, r1={r1}, D1={D1}, |G|={mp.nstr(abs(G), 10)}, rel_err={mp.nstr(err_split, 6)} OK")

    print(f"Complex §5.2–§5.3 verification PASSED: {total} cases, worst rel error = {mp.nstr(max_err, 6)}")


if __name__ == "__main__":
    main()
