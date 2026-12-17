#!/usr/bin/env python3
"""
Test 1: Can the truncation indicator 1_{[0, K]}(u) on {0, ..., 2K} be approximated
in L_inf by M << K complex exponentials sum_{r=1}^M c_r mu_r^u?
Checks:
  (a) Hankel singular values of 1_{[0, K]} and AAK / Kung ESPRIT / Prony L_inf errors.
  (b) Linear-algebraic / Chebyshev lower bound on L_1 norm of weights for |mu_r| <= 1.
  (c) Complex exponential sum with |mu_r| <= 1 vs arbitrary mu_r in C (tracking max |c_r mu_r^u|).
"""

import numpy as np

def test_step_hankel_and_kung():
    print("=== Test 1A: Exact Hankel singular values & unconditional L_inf bound + Kung/ESPRIT ===")
    for K in [20, 50, 100]:
        f = np.array([1.0 if u <= K else 0.0 for u in range(2 * K + 1)])
        # Build (K+1) x (K+1) Hankel matrix H[i, j] = f[i + j]
        idx = np.arange(K + 1)
        H = f[idx[:, None] + idx[None, :]]
        U, s, Vt = np.linalg.svd(H)
        # Verify exact closed-form singular values: sigma_k(H) = 1 / (2 * sin((2k-1)*pi / (2*(2K+3))))
        ks = np.arange(1, K + 2)
        s_exact = 1.0 / (2.0 * np.sin((2 * ks - 1) * np.pi / (2.0 * (2 * K + 3))))
        assert np.allclose(s, s_exact, rtol=1e-11), "Exact singular value formula mismatch!"
        assert s[-1] > 0.5, f"Expected smallest singular value > 0.5, got {s[-1]}"
        # Unconditional Eckart-Young-Mirsky lower bound for ANY M <= K complex exponentials:
        # ||E||_2 <= ||E||_F <= (K+1)*||f - f_tilde||_inf  =>  ||f - f_tilde||_inf >= sigma_{M+1}(H)/(K+1) > 1/(2*(K+1))!
        print(f"\nK = {K}: exact sigma_k verified (max rel err < 1e-11), "
              f"sigma_{{K+1}}={s[-1]:.6f} > 0.5 => unconditional ||f - f_tilde||_inf > {s[-1]/(K+1):.4e} for ALL M <= K")
        print(f"  top singular values: {np.round(s[:6], 3)}; s[K//2]/(K+1)={s[K//2]/(K+1):.4e}")
        # For each rank M, extract poles mu_r via Kung's / ESPRIT shift-invariance on U[:, :M]
        # and solve least-squares for c_r to approximate f on {0, ..., 2K}
        for M in [4, 8, 16, K // 2, int(0.8 * K)]:
            if M >= K:
                continue
            Um = U[:, :M]
            # Shift-invariance: Um[:-1] * Z ~ Um[1:]
            Z, _, _, _ = np.linalg.lstsq(Um[:-1, :], Um[1:, :], rcond=None)
            mus = np.linalg.eigvals(Z)
            u_grid = np.arange(2 * K + 1, dtype=np.float64)
            V = np.zeros((2 * K + 1, M), dtype=np.complex128)
            for r in range(M):
                if abs(mus[r]) <= 1.0:
                    V[:, r] = mus[r] ** u_grid
                else:
                    V[:, r] = (mus[r] ** (u_grid - 2 * K))
            c_scaled, _, _, _ = np.linalg.lstsq(V, f, rcond=None)
            approx = V @ c_scaled
            linf_err = np.max(np.abs(approx - f))
            ey_lb = s[M] / (K + 1)
            assert linf_err >= ey_lb - 1e-12
            l1_terms = np.sum(np.abs(c_scaled))
            print(f"  M={M:3d} (M/K={M/K:.2f}): Kung/ESPRIT L_inf={linf_err:.4e} (uncond LB={ey_lb:.4e}), "
                  f"max|mu|={np.max(np.abs(mus)):.4f}, sum|c_r|*max|mu^u|={l1_terms:.3e}")

def test_damped_only_lp_lower_bound():
    """
    Test approximating 1_{[0, K]} on {0, ..., 2K} using ONLY damped/unit-disk exponentials
    |mu_r| <= 1 (required so that real Gaussian part G(z) + alpha_r E(z) stays PD
    or does not grow exponentially on [0, 2K]).
    Check both uniform unit circle frequencies (Fourier) and real damped exponentials.
    """
    print("\n=== Test 1B: Best L2/Linf error with M real damped exponentials mu in (0, 1] ===")
    for K in [20, 50, 100]:
        f = np.array([1.0 if u <= K else 0.0 for u in range(2 * K + 1)])
        u_grid = np.arange(2 * K + 1, dtype=np.float64)
        for M in [4, 8, 12, 16]:
            # Try Chebyshev-spaced real nodes in (0, 1)
            j = np.arange(1, M + 1)
            # Map Chebyshev nodes to (0.01, 0.999)
            mus = 0.5 * (1.0 + np.cos((2 * j - 1) * np.pi / (2 * M)))
            V = mus[None, :] ** u_grid[:, None]
            # Regularized least squares with different penalties on ||c||_2
            for reg in [1e-12, 1e-6, 1e-2]:
                A = V.T @ V + reg * np.eye(M)
                c = np.linalg.solve(A, V.T @ f)
                err = np.max(np.abs(V @ c - f))
                l1 = np.sum(np.abs(c))
                if reg == 1e-12:
                    print(f"  K={K:3d}, M={M:2d} (reg=1e-12): Linf err={err:.4f}, sum|c_r|={l1:.3e}")

def test_shifted_fourier_vs_complex_poles():
    """
    What if we shift to t = u - K - 0.5 in [-K-0.5, K-0.5] and use Zolotarev / complex
    frequencies? Check the exact transition width of M optimal frequencies on the unit circle.
    """
    print("\n=== Test 1C: Unit-circle exponentials (trigonometric poly of degree M/2) ===")
    for K in [20, 50, 100]:
        f = np.array([1.0 if u <= K else 0.0 for u in range(2 * K + 1)])
        u_grid = np.arange(2 * K + 1, dtype=np.float64)
        # Period Np = 2K + 2
        Np = 2 * K + 2
        for M in [4, 10, 20, K // 2, K, 2 * K]:
            if M > Np:
                continue
            # Use lowest M frequencies k = -M//2 .. M//2
            ks = np.arange(-(M // 2), -(M // 2) + M)
            V = np.exp(2j * np.pi * u_grid[:, None] * ks[None, :] / Np)
            c, _, _, _ = np.linalg.lstsq(V, f, rcond=None)
            err = np.max(np.abs(V @ c - f))
            print(f"  K={K:3d}, M={M:3d} (M/K={M/K:.2f}): Linf err={err:.4f}, sum|c|={np.sum(np.abs(c)):.2f}")

if __name__ == "__main__":
    test_step_hankel_and_kung()
    test_damped_only_lp_lower_bound()
    test_shifted_fourier_vs_complex_poles()
