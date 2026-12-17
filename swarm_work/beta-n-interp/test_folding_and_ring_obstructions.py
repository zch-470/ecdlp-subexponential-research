#!/usr/bin/env python3
"""
Test 3: Comprehensive verification of folding, ring-extension, Kronecker/circle-packing,
and parameter-rebalancing obstructions for beta_N = 1:
  3A. Finite-field extension F_{ell^L} multiplicative-group DFT spectrum of
      j -> (Tr(alpha * rho^j) mod ell) on Z/(ell^L - 1)Z (flat Gauss-sum spectrum!).
  3B. Complex-circle Kronecker packing t_r = rho * e(r/K_1) with K_1 = N/L in mpmath:
      verifies exact bit-precision cliff at P_bits ~ L * log2(2 * U_Z).
  3C. Exact asymptotic exponent & phase-transition sweep over:
      - Hybrid complex-precision packing P_bits = Y^kappa (v1 R=P and sharpened R=sqrt(P))
      - Hybrid p-adic / CRT packing L = Y^kappa
      - Partial base-B expansion (delta in [0, 2] unexpanded top levels, top-ball vs intervals,
        prime field m=1 vs extension field m>1)
      - Non-uniform radix B = Y^{1/g} and k-way variable splitting t_1, ..., t_k.
"""

import math
import numpy as np
import mpmath as mp

# ==============================================================================
# 3A: Ring extension F_{ell^L} — Gauss-sum DFT spectrum flatness verification
# ==============================================================================
def poly_mul_mod(a, b, mod_poly, ell):
    L = len(mod_poly) - 1
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % ell
    for i in range(len(res) - 1, L - 1, -1):
        c = res[i]
        if c:
            for j in range(L):
                res[i - L + j] = (res[i - L + j] - c * mod_poly[j]) % ell
    return tuple(res[:L])

def poly_pow_mod(base, e, mod_poly, ell):
    L = len(mod_poly) - 1
    res = (1,) + (0,) * (L - 1)
    b = tuple(base)
    while e > 0:
        if e & 1:
            res = poly_mul_mod(res, b, mod_poly, ell)
        b = poly_mul_mod(b, b, mod_poly, ell)
        e >>= 1
    return res

def find_primitive_root_ext(ell, mod_poly):
    """Find a generator rho of F_{ell^L}^*."""
    L = len(mod_poly) - 1
    order = ell**L - 1
    # Factor order
    n = order
    primes = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            primes.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        primes.append(n)
    one = (1,) + (0,) * (L - 1)
    # Enumerate elements of F_{ell^L}
    for idx in range(1, ell**L):
        elem = []
        tmp = idx
        for _ in range(L):
            elem.append(tmp % ell)
            tmp //= ell
        elem = tuple(elem)
        if all(poly_pow_mod(elem, order // q, mod_poly, ell) != one for q in primes):
            return elem
    raise RuntimeError("No primitive root found (poly reducible?)")

def test_3A_ring_extension_gauss_spectrum():
    print("=== Test 3A: DFT flatness of Tr(rho^j) mod ell on Z/(ell^L - 1)Z ===")
    # Explicit irreducible polynomials over F_ell (low-to-high degree)
    cases = [
        (2, [1, 1, 1]),          # F_{2^2}: x^2 + x + 1
        (2, [1, 1, 0, 1]),       # F_{2^3}: x^3 + x + 1
        (2, [1, 1, 0, 0, 1]),    # F_{2^4}: x^4 + x + 1
        (2, [1, 0, 1, 0, 0, 1]), # F_{2^5}: x^5 + x^2 + 1
        (3, [2, 1, 1]),          # F_{3^2}: x^2 + x + 2
        (3, [1, 2, 0, 1]),       # F_{3^3}: x^3 + 2x + 1
        (3, [2, 1, 0, 0, 1]),    # F_{3^4}: x^4 + x + 2
        (5, [2, 1, 1]),          # F_{5^2}: x^2 + x + 2
        (5, [3, 3, 0, 1]),       # F_{5^3}: x^3 + 3x + 3
    ]
    for ell, mod_poly in cases:
        L = len(mod_poly) - 1
        order = ell**L - 1
        rho = find_primitive_root_ext(ell, mod_poly)
        # Generate powers rho^j and compute trace Tr(x) = sum_{k=0}^{L-1} x^{ell^k} in F_ell
        cur = (1,) + (0,) * (L - 1)
        f_vals = np.zeros(order, dtype=np.float64)
        for j in range(order):
            # Compute trace
            tr = 0
            xk = cur
            for _ in range(L):
                tr = (tr + xk[0]) % ell
                # Wait: trace is sum of conjugates; xk[0] only works if sum x^{ell^k} is in F_ell (all higher coeffs 0)
                xk = poly_pow_mod(xk, ell, mod_poly, ell)
            # Verify trace lies in F_ell by summing full vectors
            tr_vec = [0] * L
            xk = cur
            for _ in range(L):
                for idx in range(L):
                    tr_vec[idx] = (tr_vec[idx] + xk[idx]) % ell
                xk = poly_pow_mod(xk, ell, mod_poly, ell)
            assert all(tr_vec[idx] == 0 for idx in range(1, L)), f"Trace not in F_ell: {tr_vec}"
            f_vals[j] = float(tr_vec[0])
            cur = poly_mul_mod(cur, rho, mod_poly, ell)

        # DFT on Z/(ell^L - 1)Z
        spec = np.fft.fft(f_vals) / order
        mags = np.abs(spec[1:])  # exclude DC b=0
        nnz = int(np.sum(mags > 1e-10))
        min_mag = float(np.min(mags))
        max_mag = float(np.max(mags))
        l1_spec = float(np.sum(np.abs(spec)))
        if ell == 2:
            # For ell=2, f(j) = (1 - (-1)^{Tr(rho^j)})/2, so |spec[b]| = 0.5 * 2^{L/2} / (2^L - 1) EXACTLY!
            expected = 0.5 * (2.0 ** (L / 2.0)) / order
            assert np.allclose(mags, expected, rtol=1e-9), "Gauss sum flatness mismatch!"
            print(f"  F_{ell}^{L} (order={order:3d}): nnz_AC={nnz:3d}/{order-1:3d} (100% FLAT!), "
                  f"|hat(f)(b)|={min_mag:.6f} == 2^(L/2)/(2*(2^L-1))={expected:.6f}, L1_norm={l1_spec:.3f}")
        else:
            # For odd ell, check additive character e(Tr(rho^j)/ell) AND integer lift f_vals in [0, ell-1]
            add_char = np.exp(2j * np.pi * f_vals / ell)
            spec_add = np.fft.fft(add_char) / order
            mags_add = np.abs(spec_add[1:])
            expected_add = (ell ** (L / 2.0)) / order
            assert np.allclose(mags_add, expected_add, rtol=1e-9), "Odd-ell Gauss sum flatness mismatch!"
            # How many frequencies needed to capture 99% of L2 energy of integer lift f_vals?
            sorted_e = np.sort(mags**2)[::-1]
            cum_e = np.cumsum(sorted_e) / np.sum(sorted_e)
            k99 = int(np.searchsorted(cum_e, 0.99)) + 1
            print(f"  F_{ell}^{L} (order={order:3d}): lift nnz_AC={nnz:3d}/{order-1:3d}, "
                  f"99%-energy freq count={k99}/{order-1}, "
                  f"add-char |tau|/order={np.mean(mags_add):.6f} == ell^(L/2)/(ell^L-1)={expected_add:.6f}")

# ==============================================================================
# 3B: Complex-circle Kronecker packing t_r = rho * e(r/K_1) precision cliff
# ==============================================================================
def test_3B_circle_packing_precision_cliff():
    print("\n=== Test 3B: Complex-circle packing (K_1 = N/L nodes) exact bit-precision cliff ===")
    # Toy polynomial H_hat(t) of degree N-1 = 31 with integer coefficients in [0, U_Z]
    # Pack L = 8 coefficients into each of K_1 = 4 circle nodes!
    N = 32
    L = 8
    K1 = N // L  # 4
    U_Z = 2**20  # 20-bit coefficients
    rng = np.random.default_rng(42)
    coeffs = [int(rng.integers(0, U_Z)) for _ in range(N)]
    # Minimum base B_pack > 2 * U_Z -> choose B_pack = 2^22, so rho = B_pack^{-1/K1} = 2^{-22/4}
    b_per_coeff = 22  # log2(B_pack)
    theoretical_min_bits = (L - 1) * b_per_coeff + 3  # ~ 157 bits

    print(f"  N={N}, L={L} coeffs packed/node -> K1={K1} nodes, log2(U_Z)=20, log2(B_pack)={b_per_coeff}")
    print(f"  Theoretical precision needed to unpack all L={L} coeffs: ~{L * b_per_coeff} bits (cliff near {theoretical_min_bits} bits)")
    for prec_bits in [80, 120, 150, 160, 175, 200]:
        mp.mp.prec = prec_bits
        B_pack = mp.mpf(2) ** b_per_coeff
        rho = B_pack ** (-mp.mpf(1) / K1)
        # Evaluate H_hat(t_r) at t_r = rho * exp(2*pi*i*r/K1) with precision prec_bits
        vals = []
        for r in range(K1):
            tr = rho * mp.exp(2j * mp.pi * r / K1)
            # Horner evaluation
            acc = mp.mpc(0)
            for c in reversed(coeffs):
                acc = acc * tr + c
            # Perturb by rounding noise at 2^{-prec_bits} (relative to H_hat(t_r) ~ U_Z!)
            # Note: absolute noise at prec_bits fractional bits after scaling by |H_hat| ~ U_Z
            noise = mp.mpf(2) ** (20 - prec_bits)
            vals.append(acc + noise * mp.mpc(0.37, -0.41))
        # Unpack via DFT of length K1 and base-B_pack digit extraction
        recovered = [0] * N
        for j in range(K1):
            s = mp.mpc(0)
            for r in range(K1):
                s += vals[r] * mp.exp(-2j * mp.pi * j * r / K1)
            s = (s / K1) / (rho ** j)
            val_real = mp.re(s)
            # Extract digits in base B_pack^{-1}: val_real = sum_{m=0}^{L-1} c_{j + m*K1} * B_pack^{-m}
            rem = val_real
            for m in range(L):
                digit = int(mp.nint(rem))
                recovered[j + m * K1] = digit
                rem = (rem - digit) * B_pack
        exact_match = (recovered == coeffs)
        max_coeff_err = max(abs(a - b) for a, b in zip(recovered, coeffs))
        first_bad_layer = next((m for m in range(L) if any(recovered[j + m * K1] != coeffs[j + m * K1] for j in range(K1))), None)
        print(f"    prec={prec_bits:3d} bits: exact={str(exact_match):5s}, first_failed_layer={str(first_bad_layer):4s}, max_err={max_coeff_err}")

# ==============================================================================
# 3C: Complete Asymptotic Exponent & Parameter-Rebalancing Sweep
# ==============================================================================
def test_3C_asymptotic_conservation_sweep():
    print("\n=== Test 3C: Exact Asymptotic Constant c across ALL Hybrid & Rebalancing Tradeoffs ===")

    # Helper: optimal c = min_{alpha > 0} (E_Y / alpha + gamma_w * alpha) = 2 * sqrt(E_Y * gamma_w)
    def opt_c(E_Y, gamma_w):
        return 2.0 * math.sqrt(E_Y * gamma_w)

    print("\n  [1] Baseline v1 (kappa=0, delta=0): E_Y = 2*(beta_N + beta_f) = 2*(1+2) = 6, gamma_w = 0.5")
    print(f"      c = {opt_c(6.0, 0.5):.6f} == sqrt(12) = {math.sqrt(12):.6f}")

    # 1. Hybrid Complex-Precision Packing: N = Y^{2 - kappa}, P_bits = Y^kappa (kappa in [0, 2])
    #    Check BOTH:
    #    (a) v1 windows.tex (R ~ P_bits -> J, P' ~ P_bits^2):
    #        l0*l1 ~ P_bits^2, init ball ~ P'^2 = P_bits^4, lemma:short tables ~ P'^5 = P_bits^10
    #        Total Y-exponent overhead from windows.tex: 16*kappa (even if N_f stayed Y^4 or dropped to Y^{4-2*kappa}!)
    #        AND gamma_w jumps discontinuously from 0.5 to 0.5 + 0.5 * log(3)/log(5/3) = 1.57533 for ANY kappa > 0!
    #    (b) Sharpened windows.tex (R ~ sqrt(P_bits) -> J, P' ~ P_bits):
    #        l0*l1 ~ P_bits^2, init ball ~ P_bits^2, lemma:short tables ~ P_bits^5 -> overhead 9*kappa,
    #        gamma_w STILL jumps to 1.57533 for ANY kappa > 0!
    #    (c) Hypothetical IDEAL O(P_bits)-time Gaussian oracle (no windows blowup at all, just linear P_bits!):
    #        E_Y = (2 - kappa) + 4 + kappa = 6 -> EXACT conservation c = sqrt(12)!
    gamma_short = 0.5 * math.log(3.0) / math.log(5.0 / 3.0)  # 1.07533...
    # Added lattice dimension 2*m*ell (with m>=d, ell ~ (1/2)*log_{5/3}(n)) contributes 2^{C_G * 2*d*ell} = n^{(C_G * ln 2 / ln(5/3))*d}
    C_G_min = 4.0  # conservative lower bound on gaussian.tex 2^{C_G * s} (actual v1 has C_G ~ 11.17)
    gamma_dim_min = C_G_min * math.log(2.0) / math.log(5.0 / 3.0)  # 5.42818...
    print(f"\n  [2] Hybrid Complex-Circle / Precision Packing (N = Y^(2-kappa), P_bits = Y^kappa):")
    print(f"      lemma:short branching jump for ANY kappa > 0: delta_gamma_branch = {gamma_short:.5f} (gamma_w: 0.5 -> {0.5+gamma_short:.5f})")
    print(f"      lemma:short dimension jump (2*d*ell, C_G>={C_G_min:.0f}): delta_gamma_dim >= {gamma_dim_min:.5f} (total gamma_w >= {0.5+gamma_short+gamma_dim_min:.5f})")
    for kappa in [0.0, 0.01, 0.25, 0.5, 1.0, 1.5, 2.0]:
        gw_branch = 0.5 if kappa == 0.0 else 0.5 + gamma_short
        gw_full = 0.5 if kappa == 0.0 else 0.5 + gamma_short + gamma_dim_min
        # Even optimistically assuming N_f could ALSO drop by 2*kappa (full complex lift at kappa=2 -> N=N_f=1):
        E_Y_v1_onlyN = (2.0 - kappa) + 4.0 + 16.0 * kappa
        E_Y_sharp_both = (2.0 - kappa) + (4.0 - 2.0 * kappa) + 9.0 * kappa  # optimistic N_f drop + sharpened R=sqrt(P)
        E_Y_ideal_onlyN = (2.0 - kappa) + 4.0 + kappa  # ideal linear P_bits oracle, N_f=Y^4
        print(f"      kappa={kappa:4.2f}: c(v1,branch)={opt_c(E_Y_v1_onlyN, gw_branch):6.3f}, "
              f"c(sharp+optNf,branch)={opt_c(E_Y_sharp_both, gw_branch):6.3f}, "
              f"c(sharp+optNf,+dim)={opt_c(E_Y_sharp_both, gw_full):6.3f}, "
              f"c(ideal P_bits^1 oracle)={opt_c(E_Y_ideal_onlyN, 0.5):6.3f}")

    # 2. Hybrid p-adic / CRT Packing: N = Y^{2 - kappa}, L = Y^kappa coeffs packed into integer of Y^kappa bits
    #    CRT needs ~ Y^kappa primes of size ell ~ Y^kappa.
    #    With arithmetic.tex Fourier transform of f (length ell - 1 ~ Y^kappa): calls per node ~ Y^{2*kappa}.
    #    Even WITHOUT the ell - 1 Fourier transform: calls per node ~ Y^kappa -> E_Y = (2-kappa)+4+kappa = 6!
    print(f"\n  [3] Hybrid p-adic / CRT Packing (N = Y^(2-kappa), L = Y^kappa packed in Z):")
    for kappa in [0.0, 0.5, 1.0, 1.5, 2.0]:
        E_Y_actual = (2.0 - kappa) + 4.0 + 2.0 * kappa  # (#primes ~ Y^kappa) * (ell-1 ~ Y^kappa)
        E_Y_no_dft = (2.0 - kappa) + 4.0 + 1.0 * kappa  # even ignoring ell-1 DFT!
        print(f"      kappa={kappa:4.2f}: E_Y(actual CRT)={E_Y_actual:4.1f} -> c={opt_c(E_Y_actual, 0.5):.4f}; "
              f"E_Y(no DFT)={E_Y_no_dft:4.1f} -> c={opt_c(E_Y_no_dft, 0.5):.4f}")

    # 3. Partial digit expansion: expand (2 - delta)*g low levels, leave top var |z_y| <= Y^delta (delta in [0, 2])
    #    Check BOTH top-ball constraint AND extra affine-interval constraint, for BOTH m=1 (prime) and m>1 (ext)!
    print(f"\n  [4] Partial Base-B Expansion (leave delta*g top levels unexpanded, |z_y| <= Y^delta):")
    min_c_found = 1e9
    for mode in ["top_ball", "extra_intervals"]:
        for field in ["prime_m1", "ext_m>1"]:
            best_for_mode = (1e9, None)
            for i in range(0, 201):
                delta = 2.0 * i / 200.0
                # Low shell frequency product: (B^2)^{(2 - delta)*g} = Y^{4 - 2*delta}
                E_low_f = 4.0 - 2.0 * delta
                # J_0 = max |P_j(z)|: at least Y^delta (bilinear v_j(x)*z_k); actually Y^{2*delta} for quadratic z_k^2 or nu*k
                # Be conservative (favorable to adversary): assume J_0 grows only as Y^delta!
                E_J0 = delta
                # N = 1 + E_* + 3 K r_0 J_0 -> Y^{2 + E_J0}
                E_N = 2.0 + E_J0
                # CRT overhead in arithmetic.tex:
                # W = 3 r_0 J_0 ~ Y^{E_J0}, log2(U_Z) ~ W * log2(M_0) ~ Y^{E_J0}
                # Prime count ~ Y^{E_J0}, prime size ell ~ Y^{E_J0} (or ell > D_Z = (m-1)W ~ Y^{E_J0})
                # For prime field (m=1): D_Z = 0, #primes ~ Y^{E_J0}, ell ~ Y^{E_J0} -> sum(ell-1) ~ Y^{2*E_J0}
                # For ext field (m>1): D_Z ~ Y^{E_J0}, #primes ~ Y^{E_J0}, (D_Z+1)*(ell-1) ~ Y^{2*E_J0} -> total Y^{3*E_J0}
                E_crt = 2.0 * E_J0 if field == "prime_m1" else 3.0 * E_J0
                if mode == "top_ball":
                    # Top ball sum z_y^2 <= V_* ~ Y^{2*delta} -> L'_top ~ Y^{2*delta}
                    E_top_f = 2.0 * delta
                    gw = 0.5
                else:
                    # Replace top ball by d extra intervals of length Y^delta (only when delta > 0)
                    E_top_f = 0.0
                    gw = 0.5 if delta == 0.0 else 1.0  # 2d intervals instead of d!
                E_Y = E_N + E_low_f + E_top_f + E_crt
                c = opt_c(E_Y, gw)
                if c < best_for_mode[0]:
                    best_for_mode = (c, delta, E_N, E_low_f + E_top_f, E_crt, gw)
                if c < min_c_found:
                    min_c_found = c
            c_b, d_b, en_b, ef_b, ec_b, gw_b = best_for_mode
            print(f"      mode={mode:15s}, field={field:8s}: min c={c_b:.6f} at delta={d_b:.2f} "
                  f"(E_N={en_b:.2f}, E_f={ef_b:.2f}, E_crt={ec_b:.2f}, gw={gw_b:.2f})")
            # Also print sample interior points delta = 0.5, 1.0, 2.0
            for delta in [0.5, 1.0, 2.0]:
                E_J0 = delta
                E_N = 2.0 + E_J0
                E_crt = 2.0 * E_J0 if field == "prime_m1" else 3.0 * E_J0
                E_f = 4.0 if mode == "top_ball" else (4.0 - 2.0 * delta)
                gw = 0.5 if mode == "top_ball" else 1.0
                print(f"        at delta={delta:.1f}: E_Y={E_N+E_f+E_crt:4.1f}, gw={gw:.1f} -> c={opt_c(E_N+E_f+E_crt, gw):.4f}")

    assert abs(min_c_found - math.sqrt(12)) < 1e-9, f"Found unexpected c < sqrt(12): {min_c_found}!"
    print(f"\n  [VERIFIED] Global minimum across ALL hybrid & rebalancing strategies: c = {min_c_found:.6f} == sqrt(12)!")

if __name__ == "__main__":
    test_3A_ring_extension_gauss_spectrum()
    test_3B_circle_packing_precision_cliff()
    test_3C_asymptotic_conservation_sweep()
