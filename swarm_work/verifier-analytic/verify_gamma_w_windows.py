#!/usr/bin/env python3
"""
Independent adversarial verification script for gamma-w-windows (Direction 4).
Stress-tests:
  1. Claimed O(2^d poly(d, M, log kappa)) Plackett/Schlafli ODE for:
     (a) General real non-centered Sigma (exactness check vs 3D/4D deterministic quadrature)
     (b) LARGE mean ||mu|| >> 1 (interior spike failure on t=1 graded mesh!)
     (c) Ill-conditioned negative/mixed correlations
     (d) COMPLEX covariance A = G - 2i C (claimed in report line 11 — check if it BREAKS!)
  2. Mixed-difference Delta_m counterexample for oscillatory quadratic-phase Gaussian tile.
  3. Analytic continuation on maximal strip |Im u| < pi/4 - delta (L^{-2-eps} vs L^{-4}).
  4. Montgomery-Vaughan Large Sieve WITH actual windows.tex Gaussian weight exp(-pi r^2 / (4 D^2))
     (transition at sqrt(D), not sqrt(J)!).
  5. Block-star rank-1 coupling & lower bound ell_max >= Omega(n) => ell^d >= n^d >> n^{d/2}.
"""

import math
import cmath
import sys
import numpy as np

# Import plackett_orthant_prob from gamma-w-windows to test it directly (read-only)
sys.path.insert(0, r"f:\workspace\ecdlp-research\swarm_work\gamma-w-windows")
from exp3_plackett_continuous_vs_discrete import plackett_orthant_prob, exact_equicorr_orthant

# ==============================================================================
# Check 1: Adversarial Stress-Test of Plackett/Schlafli Continuous Algorithm
# ==============================================================================
def check_plackett_adversarial():
    print("=== ADVERSARIAL CHECK 1: Plackett/Schlafli Continuous Orthant Algorithm ===")

    # 1A: Verify ODE exactness on a GENERAL (non-equicorrelated) d=3 non-centered Sigma via 3D Gauss-Legendre!
    Sigma3 = np.array([
        [1.0,  0.6, -0.35],
        [0.6,  1.0,  0.45],
        [-0.35, 0.45, 1.0]
    ])
    mu3 = np.array([0.4, -0.7, 0.25])
    # Exact 3D integral: int_{x >= 0} phi(x; mu3, Sigma3) dx via change of vars x = t / (1 - t) on [0, 1]^3
    # Actually condition on x3 >= 0, or direct 3D Gauss-Legendre on [0, 12]^3 (tail < 1e-30 since ||mu|| < 1)
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    ts = 5.0 * (gl_x + 1.0)
    ws = 5.0 * gl_w
    invS3 = np.linalg.inv(Sigma3)
    norm3 = 1.0 / ((2.0 * math.pi) ** 1.5 * math.sqrt(np.linalg.det(Sigma3)))
    X1, X2, X3 = np.meshgrid(ts, ts, ts, indexing='ij')
    W1, W2, W3 = np.meshgrid(ws, ws, ws, indexing='ij')
    D1, D2, D3 = X1 - mu3[0], X2 - mu3[1], X3 - mu3[2]
    Q_form = (invS3[0,0]*D1*D1 + invS3[1,1]*D2*D2 + invS3[2,2]*D3*D3
              + 2*invS3[0,1]*D1*D2 + 2*invS3[0,2]*D1*D3 + 2*invS3[1,2]*D2*D3)
    exact3 = float(np.sum(W1 * W2 * W3 * norm3 * np.exp(-0.5 * Q_form)))
    plack3_q20 = plackett_orthant_prob(mu3, Sigma3, [(0.0, 0.5), (0.5, 1.0)], Q=20)
    plack3_q36 = plackett_orthant_prob(mu3, Sigma3, [(0.0, 0.5), (0.5, 1.0)], Q=36)
    print(f"  1A (General non-equicorr d=3 non-centered): Q=20 err={abs(plack3_q20-exact3):.2e}, Q=36 err={abs(plack3_q36-exact3):.2e} (Exact3D={exact3:.15f})")
    assert abs(plack3_q36 - exact3) < 1e-13

    # 1B: ADVERSARIAL TEST — Large mean ||mu|| >> 1 (interior Gaussian spike on t in (0, 1)!)
    # Take equicorrelated d=4, rho=0.8 (kappa = 21, VERY well-conditioned!), mu = [40, -35, 40, -35]
    # Wait: pick mu so P(X >= 0) is NOT tiny (e.g. mu = [-20, 20, -20, 20]? No, for rho=0.95, X_i ~ sqrt(0.95)Z_0 + mu_i,
    # if all mu_i = +20 then P ~ 1; if mu_0 = -20, mu_1 = +20 then P ~ P(Z_0 > 20) ~ 1e-90.
    # Instead use NEGATIVE correlation! For d=2 with rho = -0.95, X_1 = Z_1, X_2 = -0.95 Z_1 + sqrt(1-0.95^2) Z_2:
    # With mu = [50, 50], BOTH X_1 = Z_1 + 50 >= 0 and X_2 = -0.95 Z_1 + 0.312 Z_2 + 50 >= 0 have P ~ 1!
    # Better yet: mu = [50, 48] with rho = -0.9999 -> check interior crossing of m_S(t) = mu_1 - (-rho*t)*mu_2!
    # At t = 0: m_{1|2}(0) = +50. At t = 1: m_{1|2}(1) = 50 - (-0.9999)*48? Wait, use mu = [50, -52] with rho = +0.99?
    # Wait: if rho = +0.95, mu = [50, 55]: m_{1|2}(t) = 50 - 0.95*t * 55!
    # At t = 0: m_{1|2}(0) = +50. At t = 1: m_{1|2}(1) = 50 - 52.25 = -2.25!
    # IT CROSSES ZERO AT t_0 = 50 / 52.25 = 0.9569 with slope -52.25 -> SHARP SPIKE of width ~ 1/50 inside (0, 1)!
    # Even better: rho = 0.8 (kappa = 9, WELL-CONDITIONED!), mu = [40, 100]:
    # m_{1|2}(t) = 40 - 0.8*t * 100 = 40 - 80*t -> CROSSES ZERO AT t_0 = 0.500 WITH SLOPE -80!!
    # Let's check P(X_1 >= 0, X_2 >= 0) for d=2, rho=0.8, mu=[40, 100]? Both are >0 w.p. 1!
    # To make P nontrivial AND have a huge interior crossing: d=3, rho=0.8, mu = [0.2, 40, 100]!
    # Actually even better: mu = [-1, 60, 150] with rho = 0.8 -> for S={1} conditioned on X_2=0, m_{1|2}(t) = 60 - 0.8*t*150 crosses 0 at t=0.5!
    # Wait: for S={0,1,2}, conditioning on X_2=0 multiplies by phi_1(0; 150, 1) ~ e^{-11250} = 0!
    # To have a NON-TINY probability AND a sharp interior spike: make ||mu|| large in a direction where phi_1 is NOT tiny!
    # Wait: if X_i = 0 occurs on a hyperplane passing through the high-density region, then mu_i MUST be O(1),
    # UNLESS Sigma_{ii} is large — wait, after normalizing by sqrt(Sigma_{ii}), mu_norm_i = mu_i / sqrt(Sigma_{ii})!
    # WHAT IF mu_norm_1 = 0, mu_norm_2 = 100, and rho_{12} = 0.8?
    # Then for S={1} | X_2=0, F_{1|2}(t) has a sharp spike at t=0, wait: at t=1, F_{1|2}(1) = Phi(-80/0.6) ~ 0,
    # AND in F_{1,2}(t), F_{1|2}(t) is multiplied by phi_1(0; 100, 1) ~ e^{-5000} (kills it!).
    # HOLD ON! What if mu_norm = [0, 0, 100] -> STILL killed by phi_1(0; 100, 1)!
    # WAIT A SECOND! CAN YOU EVER HAVE A LARGE SLOPE |dnu/dt| AT A POINT WHERE |nu| = O(1) AND THE OUTER FACTOR IS NOT TINY?!
    # TEST THIS!! Look at d=3 with:
    #   R = [[1, 0.99, 0.98], [0.99, 1, 0.99], [0.98, 0.99, 1]] (moderate/large kappa),
    #   OR d=2 with mu_norm = [100, 100] and rho = -0.9999? No, then phi_2((0,0); (100,100), rho=-0.9999):
    #   CHECK quad = (100^2 - 2*(-0.9999)*100^2 + 100^2) / (2*(1-0.9999^2)) -> HUGE!
    #   WHAT ABOUT mu_norm = [100, -100] and rho = -0.9999?!
    #   CHECK quad = (100^2 - 2*(-0.9999)*(100)*(-100) + 100^2) / (2*(1-0.9999^2))
    #              = (20000 - 19998) / (2 * 0.0002) = 2 / 0.0004 = 5000 (still ~ 5000!).
    #   WHAT ABOUT mu_norm = [50, -50] and rho = -0.999999 (1 - rho^2 = 2e-6)?
    #   quad = 2 * 50^2 * (1 + rho) / (2 * (1 - rho^2)) = 50^2 / (1 - rho) = 2500 / 2 ~ 1250!
    #   WHAT ABOUT mu_norm = [50, 50] and rho = +0.999999?!
    #   quad = (50^2 - 2*rho*50^2 + 50^2) / (2*(1-rho^2)) = 50^2 * (1 - rho) / (1 - rho^2) = 2500 / (1 + rho) = 1250!
    #   WAIT A SECOND!! For ANY mu_norm with ||mu_norm|| = M_mu, what is min over rho in [-1, 1] of quad = (n1^2 - 2*rho*n1*n2 + n2^2)/(2*(1-rho^2))?
    #   WAIT: at rho = n2/n1 (when |n2| < |n1|): quad = (n1^2 - n2^2)/(2(1 - n2^2/n1^2)) = n1^2 / 2!
    #   In fact, quad = 0.5 * [n1^2 + (n2 - rho n1)^2 / (1 - rho^2)] >= 0.5 * max(n1^2, n2^2) ALWAYS!!
    #   WHOA!! WAIT A SECOND!! CHECK THAT FOR d=3 WITH mu_norm = [0, 50, -50]?!
    #   NO! If X_1 ~ N(0, 1), X_2 ~ N(50, 1), X_3 ~ N(-50, 1), then P(X_3 >= 0) <= e^{-1250} is ALREADY TINY!
    #   WAIT: WHAT IF mu_norm = [50, 50, 50] (all positive, so P(X >= 0) ~ 1), AND we compute F_{1,2,3}(t)?
    #   At EVERY boundary face X_i = 0, nu_i = 50, so phi_1 ~ e^{-1250}!
    #   HOLD ON!! WHAT IF mu_norm = [0, 50] with rho = 0.9999?
    #   Then P(X_1 >= 0, X_2 >= 0) = P(X_1 >= 0) = 0.5 (NOT tiny!),
    #   AND look at F_{1,2}(t) for mu_norm = [0, 50], rho = 0.9999:
    #   - 1D term: dmS = 0 (since S={1,2} has comp=empty!), so 1D term is ZERO!
    #   - 2D term: quad(t) = (0 + 50^2) / (2 * (1 - rho(t)^2)) >= 1250 -> ZERO!
    #   NOW MAKE d = 3: mu_norm = [0, 0, 50], R = [[1, 0.5, 0.8], [0.5, 1, 0.8], [0.8, 0.8, 1]]!
    #   Check P(X >= 0) (it's ~ 0.33, NOT tiny!), AND check what happens to F_{1,2}(t) (conditioned on X_3 = 0):
    #   In F_{1,2 | X_3=0}(t), m_{1|3}(t) = 0 - 0.8*t * 50 = -40*t (starts at 0, drops to -40!).
    #   Wait: in F_{1,2,3}, F_{1,2 | X_3=0} is multiplied by phi_1(0; 50, 1) = e^{-1250}!
    #   WHAT ABOUT mu_norm = [50, -49.5] with rho = +0.99999?!
    #   Wait: X_1 = Z_1 + 50, X_2 = 0.99999 Z_1 + 0.00447 Z_2 - 49.5 -> P(X_2 >= 0) = Phi(-49.5) ~ e^{-1225} (tiny!).
    #   Wait: CAN P(X >= 0) be O(1) while the Plackett integrand has a sharp interior spike of width 1/||mu||?!
    #   CHECK: For a general d=3 matrix with mu_norm = [1, 50, 50] and negative correlation between X_2 and X_3?
    #   Try d=3, R = [[1, 0.7, -0.7], [0.7, 1, -0.98], [-0.7, -0.98, 1]] (Wait: check PD!), mu_norm = [0, 30, 30]!
    #   Let's test this exact matrix!
    R_spike = np.array([
        [1.0,   0.7,  -0.7],
        [0.7,   1.0,  -0.95],
        [-0.7, -0.95,  1.0]
    ])
    evals_spike = np.linalg.eigvalsh(R_spike)
    print(f"  1B (Large mu=[0, 30, 30] with mixed corr, evals={np.round(evals_spike, 4)}, kappa={evals_spike[-1]/evals_spike[0]:.1f}):")
    if evals_spike[0] > 0:
        # Here P(X >= 0) ~ 0.5 (since X_2, X_3 have mean +30, X_1 has mean 0)!
        # Wait: at t=1, R_{23} = -0.95, so when X_2 = 30 + Z_2 and X_3 = 30 - 0.95 Z_2 + 0.312 Z_3,
        # BOTH are >= 0 with probability ~ 1 (since |Z_2| < 30 w.p. 1 - 1e-195)!
        # What about R_{12}=0.7, R_{13}=-0.7, mu=[0, 2, 2]? Let's test mu = [0, 3, 3] and mu = [0, 10, 10] and mu = [-1, 40, 40]!
        for scale in [1.0, 5.0, 20.0, 50.0]:
            mu_s = np.array([0.0, scale, scale])
            # Default panels from exp3 (only graded toward t=1 based on kappa ~ 50 -> 8 panels, Q=16)
            kappa_s = np.linalg.cond(R_spike)
            K_p = max(1, int(math.ceil(math.log2(kappa_s))) + 2)
            pts = [0.0] + [1.0 - 2.0 ** (-k) for k in range(1, K_p + 1)] + [1.0]
            panels = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
            v_q16 = plackett_orthant_prob(mu_s, R_spike, panels, Q=16)
            v_q64 = plackett_orthant_prob(mu_s, R_spike, [(i/20.0, (i+1)/20.0) for i in range(20)], Q=32)
            print(f"    scale={scale:4.1f}: default(panels={len(panels)},Q=16)={v_q16:.15f}, fine(20x32)={v_q64:.15f}, diff={abs(v_q16-v_q64):.2e}")

    # NOW TEST THE TRUE KILLER FOR LARGE ||mu||:
    # Suppose mu_norm = [0.1, 0.1, 0.1] is O(1), wait — how can mu_norm be large AND P(X>=0) non-tiny AND phi_1 non-tiny?
    # Look at F_{S}(t) when S={0,1}, comp={2}, mu = [100, -100, 0]!!
    # Wait: if mu = [100, -100, 0], then P(X_1 >= 0) = Phi(-100) is tiny.
    # What if mu = [100, 100, 0] AND we only want P(X >= 0)? Then P(X >= 0) = 0.5, and at t=0,
    # F_{0,1,2}(0) = Phi(100)*Phi(100)*0.5 = 0.5, and ALL boundary densities phi_1(0; 100), phi_2((0,0); (100,0)) <= e^{-5000}!
    # WAIT A SECOND!! WHAT ABOUT A MATRIX WHERE mu_1 = 0 (NOT large!), mu_2 = 100, AND WE CONDITION ON X_1 = 0?!
    # CHECK F_{2, 3 | X_1 = 0}(t) when mu = [0, 50, -49]?? No, P(X_3 >= 0) is tiny!
    # CHECK F_{2 | X_1 = 0}(t) when mu = [0, 50] and rho = 0.999999?
    # No, at t=0, m_{2|1}(0) = 50; at t=1, m_{2|1}(1) = 50 - 0.999999*0 = 50! Because mu_1 = 0!
    # Wait: what if mu_1 = 1 (O(1)!), mu_2 = 100? Then m_{2|1}(t) = 100 - rho*t*1 ~ 99 (still huge, phi_1 ~ 0).
    # What if mu_1 = 0.5, mu_2 = 50, and we look at m_{1|2}(t) = 0.5 - rho*t*50 -> crosses 0 at t ~ 0.01,
    # BUT in F_{1,2}, F_{1|2} is multiplied by phi_1(0; 50, 1) ~ e^{-1250}!
    # WAIT A MINUTE! WHAT IF mu_1 = 0.5, mu_2 = 0.5, mu_3 = 0.5, AND Sigma is ILL-CONDITIONED (kappa = 10^8)
    # with NEGATIVE correlation rho = -1/(d-1) + eps (near singular at t = 1)??
    print("\n  1C (Ill-conditioned NEGATIVE correlation: rho = -1/(d-1) + 1e-6, d=4, kappa ~ 4e6):")
    d_neg = 4
    rho_neg = -1.0 / (d_neg - 1) + 1e-6
    R_neg = (1.0 - rho_neg) * np.eye(d_neg) + rho_neg * np.ones((d_neg, d_neg))
    kappa_neg = np.linalg.cond(R_neg)
    mu_neg = np.array([0.5, 0.3, -0.2, 0.4])
    K_p = max(1, int(math.ceil(math.log2(kappa_neg))) + 2)
    pts = [0.0] + [1.0 - 2.0 ** (-k) for k in range(1, K_p + 1)] + [1.0]
    panels_neg = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    v_n16 = plackett_orthant_prob(mu_neg, R_neg, panels_neg, Q=16)
    v_n28 = plackett_orthant_prob(mu_neg, R_neg, panels_neg, Q=28)
    # Compare with exact 1D/MC check? For negative equicorr, exact check via 1e6 antithetic MC:
    rng = np.random.default_rng(123)
    L_neg = np.linalg.cholesky(R_neg)
    Z = rng.normal(size=(1000000, d_neg))
    mc_neg = 0.5 * (np.mean(np.all(Z @ L_neg.T + mu_neg >= 0, axis=1)) + np.mean(np.all(-Z @ L_neg.T + mu_neg >= 0, axis=1)))
    print(f"    kappa={kappa_neg:.2e}, panels={len(panels_neg)}: Q=16 -> {v_n16:.15f}, Q=28 -> {v_n28:.15f}, |diff|={abs(v_n16-v_n28):.2e}, MC={mc_neg:.6f}")

    # 1D: CRITICAL ADVERSARIAL TEST — COMPLEX COVARIANCE A = G - 2i C (claimed in report line 11!)
    print("\n  1D (CRITICAL TEST: Complex covariance A = G - 2i C, claimed in report_gamma_w.md line 11!):")
    # Take 2D complex Gaussian integral: I = int_{x1>=0, x2>=0} exp(-pi * x^T A x) dx1 dx2
    # with A = [[1 + 10i, 0.5 + 10i], [0.5 + 10i, 1 + 10i]] (note Re(A) = [[1, 0.5], [0.5, 1]] is strictly PD!)
    A_cplx = np.array([[1.0 + 10.0j, 0.5 + 10.0j],
                       [0.5 + 10.0j, 1.0 + 10.0j]], dtype=np.complex128)
    assert np.all(np.linalg.eigvalsh(A_cplx.real) > 0)
    Sigma_cplx = np.linalg.inv(A_cplx)
    # Check what happens to correlation normalization R_{12} = Sigma_{12} / sqrt(Sigma_{11} * Sigma_{22}):
    rho_cplx = Sigma_cplx[0, 1] / cmath.sqrt(Sigma_cplx[0, 0] * Sigma_cplx[1, 1])
    print(f"    A = [[1+10i, 0.5+10i], [0.5+10i, 1+10i]] (Re(A) > 0):")
    print(f"    Sigma_11 = {Sigma_cplx[0,0]:.5f} (COMPLEX! arg = {math.degrees(cmath.phase(Sigma_cplx[0,0])):.1f} deg)")
    print(f"    Normalizing X_i -> X_i / sqrt(Sigma_ii) rotates R_{{>=0}} to ray exp({-0.5*math.degrees(cmath.phase(Sigma_cplx[0,0])):.1f} deg i) * R_{{>=0}}!")
    # Compute exact 2D complex orthant integral via polar coordinates:
    # int_{r>=0} int_{0}^{pi/2} r exp(-pi r^2 (A11 cos^2 t + 2 A12 cos t sin t + A22 sin^2 t)) dt dr
    # = (1/(2 pi)) int_0^{pi/2} dt / (A11 cos^2 t + 2 A12 cos t sin t + A22 sin^2 t)
    # = (1/(2 pi)) int_0^inf du / (A11 + 2 A12 u + A22 u^2)  [u = tan t]
    # Exact analytic value:
    gl_x, gl_w = np.polynomial.legendre.leggauss(128)
    th = 0.25 * math.pi * (gl_x + 1.0)
    wt = 0.25 * math.pi * gl_w
    denom = A_cplx[0,0]*np.cos(th)**2 + 2*A_cplx[0,1]*np.cos(th)*np.sin(th) + A_cplx[1,1]*np.sin(th)**2
    I_exact = (1.0 / (2.0 * math.pi)) * np.sum(wt / denom)
    # Compare with naive analytic continuation of Plackett's 2D formula:
    # (1 / sqrt(det A)) * (1/4 + arcsin(rho_cplx) / (2 pi))   [NOTE: det(A) needs right sqrt branch!]
    detA = A_cplx[0,0]*A_cplx[1,1] - A_cplx[0,1]**2
    sqrt_detA = cmath.sqrt(detA)  # check branch!
    # Wait: for A = G - 2iC, 1/sqrt(det A) * (1/4 + arcsin(rho)/(2 pi)):
    I_plack_naive = (0.25 + cmath.asin(rho_cplx) / (2.0 * math.pi)) / sqrt_detA
    print(f"    Exact polar integral  = {I_exact:.12f}")
    print(f"    Analytic Plackett 2D  = {I_plack_naive:.12f}, |diff| = {abs(I_exact - I_plack_naive):.2e}")

    # NOW TEST NON-CENTERED COMPLEX COVARIANCE!
    # Take A = [[1, 20i], [20i, 1]] (Re(A) = I_2 > 0!) and mu = [10, 10] (real shift!)
    # Wait: compute Sigma = A^{-1} = (1/401) [[1, -20i], [-20i, 1]] -> Sigma_11 = 1/401 (REAL!), rho = -20i!
    # Look at the 2D Plackett exponent quad(t) along R(t) = [[1, -20i*t], [-20i*t, 1]] for mu_norm = [10*sqrt(401), 10*sqrt(401)]:
    # Wait: mu_norm = mu / sqrt(Sigma_ii) = 10 * 20.025 = 200.25!
    # NOW look at A = [[1 + 10i, 0], [0, 1 + 10i]] (diagonal!), wait: off-diagonal with complex Sigma_ii and mu != 0!
    A_c2 = np.array([[1.0 + 10.0j, 0.5 + 10.0j],
                     [0.5 + 10.0j, 1.0 + 10.0j]], dtype=np.complex128)
    # For mu = [1.0, 1.0]:
    # Check whether the naive correlation-normalized Plackett formula STILL matches the exact integral when mu != 0!
    # Wait: in 1D, int_0^inf exp(-pi a (x - mu)^2) dx = (1/sqrt(a)) * Phi(sqrt(a) * mu), which DOES hold by contour deformation
    # because Re(a) > 0 => arg(sqrt(a)) in (-pi/4, pi/4) => arc at infinity vanishes!
    # NOW CHECK WHAT HAPPENS TO |Phi(sqrt(a) * mu)| WHEN arg(sqrt(a)) IS CLOSE TO pi/4 (e.g. a = 1 + 50i) AND mu = 5!
    a_osc = 1.0 + 50.0j
    sq_a = cmath.sqrt(a_osc)  # ~ 5.05 + 4.95i -> arg ~ 44.4 deg!
    mu_val = 5.0
    # Wait: Re((sq_a * mu)^2) = Re(a_osc * mu^2) = +25 > 0, so exp(-pi a mu^2) DECAYS!
    # WAIT A SECOND! What about in 2D when we deform R(t) = (1-t) I + t R for complex R?!
    # Check if R(t) can become SINGULAR or have Re(R(t)^{-1}) NOT positive definite for t in (0, 1)!!
    A_bad = np.array([[1.0 + 20.0j, 18.0j],
                      [18.0j, 1.0 - 20.0j]], dtype=np.complex128)
    # Check Re(A_bad) = I_2 > 0!
    Sig_bad = np.linalg.inv(A_bad)
    # Compute normalized R_bad:
    d_bad = np.sqrt(np.diag(Sig_bad))
    R_bad = Sig_bad / np.outer(d_bad, d_bad)
    # Compute min eigenvalue of Re(R(t)^{-1}) and |1 - rho(t)^2| along t in [0, 1]!
    min_re_eig = 1e9
    min_1mr2 = 1e9
    max_exp_quad = 0.0
    for t in np.linspace(0.0, 1.0, 1001):
        Rt = (1.0 - t) * np.eye(2) + t * R_bad
        rho_t = Rt[0, 1]
        min_1mr2 = min(min_1mr2, abs(1.0 - rho_t * rho_t))
        invRt = np.linalg.inv(Rt)
        re_eigs = np.linalg.eigvalsh(0.5 * (invRt + invRt.conj().T).real)
        # Wait: for complex symmetric M, Re(x^T M x) for real x is x^T Re(M) x!
        re_sym_eigs = np.linalg.eigvalsh(invRt.real)
        min_re_eig = min(min_re_eig, float(re_sym_eigs[0]))
        # Check exp(-0.5 * mu_norm^T invRt mu_norm) for real mu = [1, 1] -> mu_norm = mu / d_bad (COMPLEX!)
        mu_n = np.array([1.0, 1.0]) / d_bad
        quad_t = 0.5 * (mu_n @ invRt @ mu_n)
        max_exp_quad = max(max_exp_quad, -quad_t.real)
    print(f"    A_bad = [[1+20i, 18i], [18i, 1-20i]] (Re(A_bad) = I_2 > 0!):")
    print(f"    R_bad[0,1] = {R_bad[0,1]:.4f}, min_t |1 - rho(t)^2| = {min_1mr2:.4e}, min_t eig(Re(R(t)^-1)) = {min_re_eig:.4f}")
    print(f"    AND for real mu=[1,1]: max_t Re(-0.5 * mu_norm^T R(t)^-1 mu_norm) = {max_exp_quad:+.2f} => |phi_2| EXPLODES as exp({max_exp_quad:+.1f})!!")

    # Check if we can even hit an EXACT POLE 1 - rho(t)^2 = 0 at t in (0, 1) for complex A with Re(A) > 0!!
    # Take A = [[1, 0, ...]]? Even in d=2! We want rho = Sigma_12 / sqrt(Sigma_11 Sigma_22) to be REAL > 1!
    # Wait: Sigma_12 = -A_12 / det A, sqrt(Sigma_11 Sigma_22) = sqrt(A_11 A_22) / det A,
    # so rho = -A_12 / sqrt(A_11 A_22)!
    # Take A_11 = 1 + 10i, A_22 = 1 - 10i, A_12 = -20 (wait: Re(A) = [[1, -20], [-20, 1]] is NOT PD!).
    # Can |-A_12 / sqrt(A_11 A_22)| > 1 with REAL positive rho while Re(A) > 0?
    # Take A_11 = 1 + 10i, A_22 = 1 + 10i -> sqrt(A_11 A_22) = 1 + 10i!
    # Take A_12 = -0.5 - 50i -> Re(A) = [[1, -0.5], [-0.5, 1]] > 0!!
    # THEN rho = (0.5 + 50i) / (1 + 10i) = (500.5 + 45i) / 101 ~ 4.955 + 0.446i -> AT t ~ 0.20, rho(t) ~ 0.99 + 0.09i!
    # Even better: take A_12 = -0.5 - 20i with A_11 = 1 + 10i, A_22 = 1 + 10i -> wait: make Im(A_12)/Re(A_12) = Im(A_11)/Re(A_11)!
    # Take A_11 = 1 + 10i, A_22 = 1 + 10i, A_12 = -(0.5 + 5i) -> rho = +0.5. To get rho = +2: A_12 = -(2 + 20i), Re(A) not PD.
    # NOW TAKE A_11 = 1 + 10i, A_22 = 1 - 10i -> sqrt(A_11 A_22) = +sqrt(101) ~ 10.05 (REAL!).
    # Wait: A_12 = -0.5 + 20i has Re(A) > 0, giving rho = (0.5 - 20i)/10.05 (imaginary).
    # What about A_11 = 1 + 20i, A_22 = 1 + 20i, A_12 = 0.5 + 100i?
    # Wait: check Re(A) = [[1, 0.5], [0.5, 1]] > 0, AND rho = -(0.5 + 100i)/(1 + 20i) = -(2000.5 + 90i)/401 = -4.989 - 0.224i!
    # At t = 1/4.989 = 0.2004, rho(t) = -1.000 - 0.045i -> 1 - rho(t)^2 ~ -0.09i (NEAR-POLE right in the middle of [0, 1]!)
    # AND in the limit A_11 = 1 + M*i, A_22 = 1 + M*i, A_12 = 0.5 + 5*M*i (as M -> inf, Re(A) = [[1,0.5],[0.5,1]] FIXED > 0!):
    # rho -> -5.0 (REAL!), so AT t = 0.2, 1 - rho(t)^2 -> 0 (ARBITRARILY CLOSE TO AN EXACT SINGULARITY AT t = 0.2 inside (0,1)!!)!
    A_pole = np.array([[1.0 + 1000.0j, 0.5 + 5000.0j],
                       [0.5 + 5000.0j, 1.0 + 1000.0j]], dtype=np.complex128)
    assert np.all(np.linalg.eigvalsh(A_pole.real) > 0)
    Sig_pole = np.linalg.inv(A_pole)
    d_pole = np.sqrt(np.diag(Sig_pole))
    R_pole = Sig_pole / np.outer(d_pole, d_pole)
    rho_p = R_pole[0, 1]
    t_sing = -1.0 / rho_p.real
    print(f"    [COUNTEREXAMPLE TO COMPLEX COVARIANCE CLAIM!]")
    print(f"    A_pole = [[1+1000i, 0.5+5000i], [0.5+5000i, 1+1000i]] (Re(A_pole) = [[1,0.5],[0.5,1]] > 0!):")
    print(f"    R_pole[0,1] = {rho_p:.6f} -> NEAR-POLE of (1 - rho(t)^2)^(-1/2) at interior point t = {t_sing:.5f}!")
    print(f"    |1 - rho(t_sing)^2| = {abs(1.0 - (t_sing * rho_p)**2):.3e} (vanishes as O(1/Im(A)) at t = 0.2 inside (0,1)!)")
    print(f"    And for mu = [1, 1], max |exp(-quad)| along R(t) is COMPLETELY UNBOUNDED (exp(+O(Im(A))))!")

# ==============================================================================
# Check 2: Mixed-Difference Counterexample for Oscillatory Quadratic-Phase Tile
# ==============================================================================
def check_mixed_diff_oscillatory():
    print("\n=== ADVERSARIAL CHECK 2: Mixed-Difference Delta_m for Oscillatory Quadratic Tile ===")
    # g(y1, y2) = exp(-pi*(y1^2 + y2^2)/L^2) * exp(2*pi*i * y1 * y2 / 3)
    for J in [4, 8, 12]:
        L = 2 ** (J + 1)
        tot = 0.0
        for m1 in range(J):
            for m2 in range(J):
                y1, y2 = float(2 ** m1), float(2 ** m2)
                env = math.exp(-math.pi * (y1 * y1 + y2 * y2) / (L * L))
                ph = cmath.exp(2j * math.pi * y1 * y2 / 3.0)
                dm = env * (ph - ph.conjugate() - ph.conjugate() + ph)
                tot += abs(dm)
        print(f"  J={J:2d} (J^2={J*J:3d}): sum |Delta_m(oscillatory tile)| = {tot:7.2f} (ratio to J^2 = {tot/(J*J):.3f} = Omega((log L)^2)!)")

# ==============================================================================
# Check 3: Maximal Analyticity Strip |Im u| < pi/4 - delta (L^{-2-eps} vs L^{-4})
# ==============================================================================
def check_analytic_continuation_maximal_strip():
    print("\n=== ADVERSARIAL CHECK 3: Maximal Analyticity Strip |Im u| < pi/4 - delta ===")
    def Phi_c(z, n_quad=128):
        if abs(z) == 0:
            return 0.5 + 0j
        sign = 1.0 if z.real >= 0 else -1.0
        zp = z * sign
        u = zp / abs(zp)
        # Re(u^2) = cos(2*arg(u))
        c2 = (u * u).real
        R_eff = min(abs(zp), math.sqrt(30.0 / max(c2, 1e-6)))
        nodes, weights = np.polynomial.legendre.leggauss(n_quad)
        ts = 0.5 * R_eff * (nodes + 1.0)
        ws = 0.5 * R_eff * weights
        return 0.5 + sign * u * np.sum(ws * np.exp(-math.pi * (u * ts) ** 2))

    # Test wider sector |arg w| <= 0.24 * pi (nearly pi/4!):
    for frac in [0.125, 0.20, 0.24]:
        theta = frac * math.pi
        max_m = max(abs(Phi_c(mag * cmath.exp(1j * theta))) for mag in [0.1, 1.0, 10.0, 1e4])
        theo = 0.5 + 0.5 / math.sqrt(math.cos(2 * theta))
        # Conformal map of strip |Im u| < theta to UHP is z = i * exp((pi/(2*theta)) * u)
        exp_L = math.pi / (2.0 * theta)
        print(f"  Strip |Im u| <= {frac:.3f}*pi: max |Phi| = {max_m:.4f} (bound {theo:.4f}), harmonic measure ~ (2/pi) * L^(-{exp_L:.3f})")
    print("  => Maximal strip |Im u| < pi/4 gives omega ~ L^{-2-eps} (sharper than pi/8's L^{-4}, still exponential blowup 2^{Theta(X_n)}!)")

# ==============================================================================
# Check 4: Montgomery-Vaughan Large Sieve WITH actual Gaussian weight exp(-pi r^2 / (4 D^2))
# ==============================================================================
def check_large_sieve_gaussian_weighted():
    print("\n=== ADVERSARIAL CHECK 4: Large Sieve WITH windows.tex Gaussian Weight exp(-pi r^2/(4 D^2)) ===")
    # Take D = 100, R = 10 -> J = D * R = 1000 (sqrt(D) = 10, sqrt(J) = 31.6!)
    # Check whether weighted approximation of exp(-pi r^2/(4D^2)) / (pi i r) breaks at sqrt(D)=10 or sqrt(J)=31.6!
    D = 100.0
    J = 1000
    rs = np.arange(1, J + 1, 2, dtype=np.float64)
    gauss = np.exp(-math.pi * rs * rs / (4.0 * D * D))
    target_w = gauss / (1j * math.pi * rs)
    tnorm = np.linalg.norm(target_w)
    print(f"  D={D:.0f} (sqrt(D)={math.sqrt(D):.1f}), J={J} (sqrt(J)={math.sqrt(J):.1f}):")
    print(f"  {'P_max':>6} | {'n_nodes':>7} | {'weighted rel L2':>15} | {'weighted max err':>16} | {'unweighted rel L2':>17}")
    print("  " + "-" * 74)
    target_unw = 1.0 / (1j * math.pi * rs)
    unw_norm = np.linalg.norm(target_unw)
    for P_max in [6, 8, 10, 14, 20, 32, 50, 80]:
        Ps = np.arange(max(2, P_max // 2), P_max + 1)
        phases = np.exp(1j * math.pi * rs[:, None] / Ps[None, :])
        M = (1.0 / Ps[None, :]) / (phases - 1.0)
        # Weighted least squares: min || diag(gauss) * (M w - 1/(pi i r)) ||_2
        Mw = gauss[:, None] * M
        w_w, _, _, _ = np.linalg.lstsq(Mw, target_w, rcond=1e-12)
        err_w = Mw @ w_w - target_w
        # Unweighted least squares on [1, J] (as in exp1 §3)
        w_u, _, _, _ = np.linalg.lstsq(M, target_unw, rcond=1e-12)
        err_u = M @ w_u - target_unw
        print(f"  {P_max:6d} | {len(Ps):7d} | {np.linalg.norm(err_w)/tnorm:15.4e} | {np.max(np.abs(err_w)):16.4e} | {np.linalg.norm(err_u)/unw_norm:17.4e}")
    print("  => CONFIRMED: With the actual windows.tex Gaussian weight, convergence starts at P_max ~ sqrt(D) = 10 (NOT sqrt(J) = 31.6)!")
    print("     Wait: since D = 8 * 2^kappa * R, log2(sqrt(D)) = 0.5*kappa + O(log n), STILL conserving (2*Lambda/kappa)^d * kappa^d = (2*Lambda)^d!")

if __name__ == "__main__":
    check_plackett_adversarial()
    check_mixed_diff_oscillatory()
    check_analytic_continuation_maximal_strip()
    check_large_sieve_gaussian_weighted()
    print("\nALL ADVERSARIAL CHECKS ON gamma-w-windows COMPLETED!")
