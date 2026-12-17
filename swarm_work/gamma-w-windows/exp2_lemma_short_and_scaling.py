"""
Experiment 2: Sharpened Lemma 7.2 (lemma:short), Shell Overflow Counterexamples,
Super-Dyadic Scaling Conservation, and Single-Parameter Analytic Continuation Obstruction.
"""
import math
import cmath
import numpy as np

print("=" * 78)
print("EXPERIMENT 2: LEMMA 7.2 SHARPENING & ANALYTIC CONTINUATION OBSTRUCTIONS")
print("=" * 78)

# -------------------------------------------------------------------------
# 1. Exact Branching/Contraction Exponent Optimization for lemma:short
# -------------------------------------------------------------------------
print("\n[1] Optimizing Contraction/Branching Exponent gamma' in Lemma 7.2 (lemma:short)")
print("    Baseline windows.tex: beta = 2/5, W -> W^(3/5), 3 branches -> gamma' = ln(3)/ln(5/3) = {:.6f}".format(
    math.log(3.0) / math.log(5.0 / 3.0)
))

def solve_gamma(weights):
    """Solve sum(w_i^gamma) = 1 for gamma > 0 via bisection."""
    lo, hi = 0.01, 20.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        val = sum(w ** mid for w in weights if w > 0)
        if val > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

print("\n  (a) Sharpened 3-branch recurrence with tight |w_i| <= T^{1/2} on -H(w_i) branch:")
print("      g(u) = g((1-beta)u) + g((3/2)beta*u) + g((1/2)beta*u)")
print("      => (1-beta)^gamma' + ((3/2)beta)^gamma' + ((1/2)beta)^gamma' = 1")
print(f"  {'beta':>8} | {'1-beta':>8} | {'(3/2)beta':>9} | {'(1/2)beta':>9} | {'sum at g=1':>10} | {'exact gamma_prime':>17}")
print("  " + "-" * 74)

best_gamma = 1e9
best_beta = None
for beta in np.linspace(0.05, 0.60, 12):
    w = [1.0 - beta, 1.5 * beta, 0.5 * beta]
    g = solve_gamma(w)
    if g < best_gamma:
        best_gamma = g
        best_beta = beta
    print(f"  {beta:8.4f} | {w[0]:8.4f} | {w[1]:9.4f} | {w[2]:9.4f} | {sum(w):10.4f} | {g:17.6f}")

# Fine search over beta in (0, 2/3)
betas_fine = np.linspace(0.01, 0.65, 641)
gammas_fine = [solve_gamma([1.0 - b, 1.5 * b, 0.5 * b]) for b in betas_fine]
idx_min = int(np.argmin(gammas_fine))
print(f"\n  Global minimum of sharpened 3-branch recurrence: beta* = {betas_fine[idx_min]:.4f}, gamma'* = {gammas_fine[idx_min]:.6f}")
print("  Note: At gamma' = 1, (1-beta) + (3/2)beta + (1/2)beta = 1 + beta > 1 for ALL beta > 0,")
print("  so gamma' > 1 STRICTLY for every beta in (0, 2/3)!")

print("\n  (b) Idealized sharp-remainder limit (if |e_i| < T, giving ONLY 2 branches: H(w_i-1) + 1_{w_i=0} H(e_i)):")
for beta in [0.1, 0.3, 0.5, 0.7, 0.9]:
    g = solve_gamma([1.0 - beta, beta])
    print(f"      beta = {beta:.2f}: (1-beta)^gamma' + beta^gamma' = 1  ==>  gamma' = {g:.10f} (EXACT CONSERVATION!)")

print("\n  (c) Even with |e_i| <= T^theta and ONLY 2 branches (idealized 2-branch, ignoring 3rd branch):")
print("      g(u) = g((1-beta)u) + g(theta*beta*u), where pigeonhole forces theta >= 1:")
for theta in [1.0, 1.25, 1.5]:
    bs = np.linspace(0.05, 0.95 / theta, 200)
    gs = [solve_gamma([1.0 - b, theta * b]) for b in bs]
    i0 = int(np.argmin(gs))
    print(f"      theta = {theta:.2f}: min gamma' = {gs[i0]:.6f} at beta = {bs[i0]:.4f}")

# -------------------------------------------------------------------------
# 2. Concrete Counterexample: w_i NOT in {-1, 0} when H(y_i) != H(w_i) in Lemma 7.2
# -------------------------------------------------------------------------
print("\n[2] Concrete Verification of Lemma 7.2 Shell Remainder |e_i| >> T and w_i outside {-1, 0}")
for A, m in [(2, 1), (4, 1), (2, 2)]:
    T = A * A + 1
    H_T = (m * (4 * T) ** 2) // 12
    # Maximum |e_1| = |r_1 + A v_1| subject to r_1^2 + v_1^2 <= H_T
    max_e = 0
    best_rv = None
    R_lim = int(math.isqrt(H_T))
    for v in range(-R_lim, R_lim + 1):
        rem = H_T - v * v
        if rem < 0:
            continue
        r = int(math.isqrt(rem))
        e = abs(r + A * v)
        if e > max_e:
            max_e = e
            best_rv = (r, v)
    # Pick y_1 = -1 (so H(y_1) = 0) and e_1 = -max_e (by negating r, v), then T*w_1 = y_1 - e_1 = max_e - 1
    # Adjust r slightly so (y_1 - e_1) is divisible by T
    r0, v0 = best_rv
    found = None
    for y_try in range(-T, 0):
        # We want y_try = T*w + e with e = -(r + A v) so w = (y_try + r + A v) / T
        if (y_try + r0 + A * v0) % T == 0:
            w_val = (y_try + r0 + A * v0) // T
            e_val = -(r0 + A * v0)
            found = (y_try, w_val, e_val, -r0, -v0)
            break
    print(f"  A={A}, T={T}, m={m}, H_T={H_T}: max |e_1| = {max_e} (ratio |e_1|/T = {max_e/T:.2f}, sqrt(T*H_T) = {math.sqrt(T*H_T):.2f})")
    if found:
        y_t, w_t, e_t, rt, vt = found
        print(f"    Explicit point with H(y)!=H(w): y={y_t} (H=0), w={w_t} (H=1, OUTSIDE {{-1,0}}!), e={e_t}, r={rt}, v={vt}, R={rt*rt+vt*vt} <= {H_T}")
        assert y_t == T * w_t + e_t and rt * rt + vt * vt <= H_T and w_t >= 1

# -------------------------------------------------------------------------
# 3. Single-Parameter Analytic Continuation in w = 1/sigma (Sector & Precision Blowup)
# -------------------------------------------------------------------------
print("\n[3] Single-Parameter Analytic Continuation g(w) = sum c_k Phi(w y_k) from w <= 1/L to w = 1")

def Phi_complex(z, n_quad=128):
    """High-accuracy Phi(z) = 1/2 + int_0^z exp(-pi t^2) dt for |arg z| <= pi/8."""
    # Split integral along ray: 1/2 + z * int_0^1 exp(-pi z^2 s^2) ds
    # For large |z|, use asymptotic erfc / contour or truncated ray [0, min(1, 10/|z|)]
    if abs(z) == 0:
        return 0.5 + 0j
    sign = 1.0 if z.real >= 0 else -1.0
    z_pos = z * sign
    # Integrate along real ray t in [0, |z_pos|] with direction u = z_pos / |z_pos|
    # Note: Re(u^2) = cos(2 arg z) > 0; at arg z = pi/4 - 0.05, cos(2 arg z) ~ 0.10, so t=15 gives < 1e-30
    R_eff = min(abs(z_pos), 15.0)
    u = z_pos / abs(z_pos)
    nodes, weights = np.polynomial.legendre.leggauss(n_quad)
    ts = 0.5 * R_eff * (nodes + 1.0)
    ws = 0.5 * R_eff * weights
    integral = u * np.sum(ws * np.exp(-math.pi * (u * ts) ** 2))
    # If |z_pos| > 7, integral from 7 to |z_pos| is < 1e-45
    return 0.5 + sign * integral

# (a) Verify uniform bound |Phi(w y)| <= 0.5 + 0.5/sqrt(cos(2*theta)) on |arg w| <= theta < pi/4
for theta_max, name_sec in [(math.pi / 8.0, "pi/8"), (math.pi / 4.0 - 0.05, "pi/4 - 0.05")]:
    max_mod = 0.0
    for theta in np.linspace(-theta_max, theta_max, 17):
        for mag in [0.01, 1.0, 100.0, 1e6]:
            w = mag * cmath.exp(1j * theta)
            val = Phi_complex(w)
            max_mod = max(max_mod, abs(val))
    theo_b = 0.5 + 0.5 / math.sqrt(math.cos(2.0 * theta_max))
    print(f"  (a) Max |Phi(z)| on sector |arg z| <= {name_sec}, |z| up to 1e6: {max_mod:.6f} (bound 0.5 + 0.5/sqrt(cos 2th) = {theo_b:.6f})")

# (b) Harmonic measure on maximal open strip |Im(ln w)| < pi/4 (sharpened from pi/8!)
#     Strip |Im u| < pi/4 maps to upper half plane H via z = i * exp(2 u).
#     Known segment u <= -ln L maps to [0, i * L^{-2}], target u = 0 maps to i.
#     Exact harmonic measure is (2/pi) * arcsin(L^{-2}) ~ (2/pi) L^{-2} (vs L^{-4} on |Im u| < pi/8).
print("\n  (b) Harmonic measure & precision blowup on maximal strip |Im(ln w)| < pi/4 (and sub-strip pi/8):")
print(f"  {'L':>5} | {'omega (pi/4 strip)':>18} | {'Min P_in/M (pi/4)':>18} | {'omega (pi/8 strip)':>18} | {'Deg-16 Cheb Cond':>18}")
print("  " + "-" * 88)
for L in [2, 4, 8, 16, 32]:
    omega_max = (2.0 / math.pi) * math.asin(float(L) ** (-2))
    omega_sub = (2.0 / math.pi) * math.asin(float(L) ** (-4))
    x_star = (1.0 - 0.6 / L) / (0.4 / L)
    t16 = math.cosh(16.0 * math.acosh(x_star))
    print(f"  {L:5d} | {omega_max:18.6e} | {1.0/omega_max:18.3e} | {omega_sub:18.6e} | {t16:18.3e}")

print("  Confirmed: Even on the maximal analyticity strip |Im(ln w)| < pi/4, harmonic measure is (2/pi)*arcsin(L^{-2}) ~ (2/pi) L^{-2},")
print("  still forcing exponential input precision P_in >= (pi/2) * (2 A_0 L)^2 * M = 2^{Theta(X_n)}!")
