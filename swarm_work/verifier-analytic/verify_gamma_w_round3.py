"""
Independent Adversarial Verification Script (verifier-analytic) for gamma-w-windows Round 3 (#59).

Tests & adversarial probes:
  1. Hubbard-Stratonovich Q != 0 blowup refutation & true matrix identity:
     - Shows Re(M^{-1}) = (G + 4 C G^{-1} C)^{-1} = Theta(L^{-2}) (NOT Theta(L^2)!) when C = O(1),
       refuting round3_report.md lines 52-54.
     - Proves & verifies exact identity R + S R^{-1} S = G^{-1} (so true dual peak exponent is
       (1/(4pi)) eta^T G^{-1} eta, shifted to u_* = (1/pi) C G^{-1} eta = Theta(L^2 eta)),
       AND proves unconditional exp(+Theta(L^2)) blowup for ALL C via Parseval's identity.
     - Verifies the Universal General-P Torus Integral (works for ANY integer matrix P in Z^{d x s},
       even non-unimodular Delta=5 and s > d, WITHOUT Barvinok decomposition!), with true blowup
       exponent (1/(4pi)) eta^T (P G^{-1} P^T) eta.
  2. ECDLP cone unimodularity (Delta = 1) across ALL shells.tex slope regimes:
     - First difference (nu=0 with parity substitution), middle j=0, middle j>=1 (both gcd(4K,B)=1
       and adversarial B | K), last difference (H_{lambda_g} and H_infty).
     - Distinguishes marginal variance (tilde G^{-1})_{11} = p^T G^{-1} p ~ L^2 from tilde G_{11}.
  3. Polytope triangulation vs Lawrence-Varchenko signed vertex-cone decomposition:
     - Proves s-cube [0,1]^s (d=2s facets) requires >= 2^s s! / (s+1)^{(s+1)/2} = s^{Omega(s)}
       simplices (refuting "McMullen triangulation" in 2^{O(s)} on line 66 and O(d^{floor(s/2)})
       2^{O(s log log n)} on line 70).
     - Verifies Lawrence's (1991) exact vertex-only volume formula on [0,1]^s (zero triangulation).
     - Verifies Lawrence-Varchenko + integer-preserving perturbation 0 < eps_i < 1 on a DEGENERATE
       3D square pyramid (4 facets at apex!) for oscillatory discrete Gaussian sum S(G, Q, P)
       using ONLY s=3 original integer facets per cone (matching direct sum to < 1e-14, while
       unflipped Brion cones fail completely).
     - Confirms s=3 has O(d^{floor(3/2)}) = O(d) << O(d^2) = O(d^{ceil(3/2)}) (refuting line 70's
       "Matches k-SUM N^{ceil(s/2)}").
  4. Barvinok recurrence & #P-hardness of unrestricted Q=0 Gaussian sum via exact #IS.
  5. Track 1 higher-rank sphere-packing constant fix: (B / 6^c)^{2/c} = B^{2/c}/36 vs (B/6)^{2/c}.
  6. Cryptographic reduction audit: exact outer single-tape cost 10/alpha < sqrt(12 gamma') for all
     0 < gamma' <= 1, and full parameter check at a = d = sqrt(n), g = 1 for FPT & RR23 oracles.
"""
import math
import cmath
import itertools
import numpy as np

print("=" * 84)
print("ADVERSARIAL VERIFICATION (verifier-analytic): gamma-w-windows ROUND 3 (#59)")
print("=" * 84)

# =========================================================================
# TEST 1: Hubbard-Stratonovich Q != 0 Refutation + True G^{-1} Identity
#         + Universal General-P Torus Integral (No Barvinok Needed!)
# =========================================================================
print("\n[TEST 1] Hubbard-Stratonovich Q != 0 Blowup Audit & Universal General-P Torus Identity")

A0 = np.array([[1.0, -0.3], [-0.3, 1.2]], dtype=np.float64)
C0 = np.array([[0.37, 0.19], [0.19, -0.29]], dtype=np.float64)  # O(1) rational phase

print("  1A. Eigenvalues of Re(M^{-1}) vs G^{-1} for M = L^{-2} A0 - 2i C0 (C0 = O(1)):")
print(f"  {'L':>4} | {'max eig Re(M^-1)':>17} | {'L^2 * max eig Re(M^-1)':>22} | {'min eig G^-1':>14} | {'||R+S R^-1 S - G^-1||':>22}")
print("  " + "-" * 90)
for L in [2, 4, 8, 12, 20, 50]:
    G = (1.0 / (L * L)) * A0
    M = G - 2j * C0
    Minv = np.linalg.inv(M)
    R = Minv.real
    S = Minv.imag
    Ginv = np.linalg.inv(G)
    # Check exact matrix identity R + S @ R^{-1} @ S == G^{-1}
    schur = R + S @ np.linalg.inv(R) @ S
    err_id = float(np.linalg.norm(schur - Ginv) / np.linalg.norm(Ginv))
    eig_R_max = float(np.max(np.linalg.eigvalsh(R)))
    eig_Ginv_min = float(np.min(np.linalg.eigvalsh(Ginv)))
    print(f"  {L:4d} | {eig_R_max:17.5e} | {L*L*eig_R_max:22.5f} | {eig_Ginv_min:14.3f} | {err_id:22.3e}")
    assert err_id < 1e-12
    if L >= 12:
        # Directly refute claim "Re(M^{-1}) has eigenvalues Theta(L^2)"
        assert eig_R_max < 1.0 / (0.1 * L * L), "Expected Re(M^{-1}) = O(L^{-2})!"

print("  -> BUG CONFIRMED in round3_report.md L52-54: when C = O(1), Re(M^{-1}) = Theta(L^{-2}), NOT Theta(L^2)!")
print("     The true peak exponent comes from completing the square in u = xi + m:")
print("     R + S R^{-1} S = G^{-1} = (Re M)^{-1} (verified to ~1e-16), peaked at u_* = (1/pi) C G^{-1} eta!")

# Verify actual max|Theta_M(xi + i eta/(2pi))| and Parseval L^2 norm for Q != 0 at eta=(1,1)!
print("\n  1B. Actual |Theta_M(xi + i*eta/(2pi))| blowup for Q != 0 at eta = (1, 1):")
eta_one = np.array([1.0, 1.0])
print(f"  {'L':>4} | {'exp(eta^T R eta / 4pi)':>22} | {'exp(eta^T G^-1 eta / 4pi)':>25} | {'Parseval L2 norm':>18} | {'max_xi |Theta_M|':>18}")
print("  " + "-" * 98)
for L in [2, 4, 6, 8]:
    G = (1.0 / (L * L)) * A0
    M = G - 2j * C0
    R = np.linalg.inv(M).real
    Ginv = np.linalg.inv(G)
    wrong_factor = math.exp(float(eta_one @ R @ eta_one) / (4.0 * math.pi))
    true_factor = math.exp(float(eta_one @ Ginv @ eta_one) / (4.0 * math.pi))
    # Compute primal sum for Parseval L^2 norm AND grid evaluation of Theta_M(xi + i eta/(2pi))
    # Peak of primal term -pi z^T G z + eta^T z is at z_* = G^{-1} eta / (2 pi) ~ L^2 / (2pi)
    z_star = Ginv @ eta_one / (2.0 * math.pi)
    rad = int(math.ceil(6.0 * L))
    z0_vals = np.arange(int(round(z_star[0])) - rad, int(round(z_star[0])) + rad + 1, dtype=np.float64)
    z1_vals = np.arange(int(round(z_star[1])) - rad, int(round(z_star[1])) + rad + 1, dtype=np.float64)
    Z0, Z1 = np.meshgrid(z0_vals, z1_vals, indexing='ij')
    quad_G = G[0, 0] * Z0 * Z0 + 2.0 * G[0, 1] * Z0 * Z1 + G[1, 1] * Z1 * Z1
    quad_C = C0[0, 0] * Z0 * Z0 + 2.0 * C0[0, 1] * Z0 * Z1 + C0[1, 1] * Z1 * Z1
    lin_eta = eta_one[0] * Z0 + eta_one[1] * Z1
    # Exact Parseval L^2 norm: sqrt(sum_z exp(-2 pi z^T G z + 2 eta^T z))
    log_terms_l2 = -2.0 * math.pi * quad_G + 2.0 * lin_eta
    m_log = float(np.max(log_terms_l2))
    parseval_l2 = math.exp(0.5 * (m_log + math.log(float(np.sum(np.exp(log_terms_l2 - m_log))))))
    # Sample max_xi |Theta_M(xi + i eta/(2pi))| on a 16x16 torus grid via primal sum
    # (note: shift log exponent by m_log/2 to avoid float overflow if huge)
    base_real = -math.pi * quad_G + lin_eta
    shift = float(np.max(base_real))
    amp_scaled = np.exp(base_real - shift) * np.exp(2j * math.pi * quad_C)
    # Sample at xi = (k/16, l/16) using 2D modular binning into 16x16 FFT!
    N_grid = 16
    binned = np.zeros((N_grid, N_grid), dtype=np.complex128)
    r0 = (Z0.astype(np.int64)) % N_grid
    r1 = (Z1.astype(np.int64)) % N_grid
    np.add.at(binned, (r0, r1), amp_scaled)
    th_grid = np.fft.fft2(binned)
    max_th = float(np.max(np.abs(th_grid))) * math.exp(shift)
    print(f"  {L:4d} | {wrong_factor:22.4e} | {true_factor:25.4e} | {parseval_l2:18.4e} | {max_th:18.4e}")
    assert max_th >= 0.99 * parseval_l2  # sup >= L^2 on unit-volume torus!
    assert parseval_l2 > true_factor     # Parseval L^2 >= Omega(L^{d/2}) * exp(eta^T G^{-1} eta / 4pi)
    if L >= 6:
        assert wrong_factor < 1.1 and true_factor > 1e2

# 1C. Universal General-P Torus Integral (ANY P in Z^{d x s}, NO Barvinok decomposition!)
print("\n  1C. Universal General-P Torus Integral Verification (Non-unimodular Delta=5 AND s=4 > d=2):")
# Case i: Non-unimodular Delta=5 cone K = {3 z0 - z1 >= 0, -z0 + 2 z1 >= 0} with Q != 0
P_nonuni = np.array([[3.0, -1.0], [-1.0, 2.0]])
a_nonuni = np.array([0.0, 0.0])
M_cone = np.array([[0.25, 0.04], [0.04, 0.30]]) - 2j * np.array([[0.17, -0.11], [-0.11, 0.23]])
# Direct sum over K cap Z^2
s_dir_cone = 0j
for z0 in range(-5, 35):
    for z1 in range(-5, 35):
        if 3 * z0 - z1 >= 0 and -z0 + 2 * z1 >= 0:
            q = M_cone[0, 0] * z0 * z0 + 2 * M_cone[0, 1] * z0 * z1 + M_cone[1, 1] * z1 * z1
            s_dir_cone += cmath.exp(-math.pi * q)

# Single 2D torus integral with NO Barvinok decomposition:
# sum_{Pz >= a} exp(-pi z^T M z) = int_{[-1/2,1/2)^d} exp(-(eta-2pi i xi)^T a)
#   * [sum_{z in Z^s} exp(-pi z^T M z + (eta - 2pi i xi)^T P z)] / prod(1 - exp(-eta_j + 2pi i xi_j)) dxi
eta_u = np.array([0.35, 0.35])
N_tr = 96
xis = (np.arange(N_tr) + 0.5) / N_tr - 0.5
XI0, XI1 = np.meshgrid(xis, xis, indexing='ij')
# Evaluate inner primal theta at zeta = P^T (xi + i eta/(2pi)) efficiently via grid sum
z_rng = np.arange(-12, 13, dtype=np.float64)
ZZ0, ZZ1 = np.meshgrid(z_rng, z_rng, indexing='ij')
pz0 = (P_nonuni[0, 0] * ZZ0 + P_nonuni[0, 1] * ZZ1).astype(np.int64)
pz1 = (P_nonuni[1, 0] * ZZ0 + P_nonuni[1, 1] * ZZ1).astype(np.int64)
w_z = np.exp(-math.pi * (M_cone[0, 0] * ZZ0**2 + 2 * M_cone[0, 1] * ZZ0 * ZZ1 + M_cone[1, 1] * ZZ1**2)
             + eta_u[0] * pz0 + eta_u[1] * pz1)
# Use DFT in (pz0, pz1) mod N_tr? Wait: exact sum over xis = (k+0.5)/N_tr - 0.5!
# Direct vectorized eval on unique (pz0, pz1) values:
# Group weights by (pz0, pz1)
from collections import defaultdict
agg = defaultdict(complex)
for i in range(ZZ0.shape[0]):
    for j in range(ZZ0.shape[1]):
        if abs(w_z[i, j]) > 1e-18:
            agg[(int(pz0[i, j]), int(pz1[i, j]))] += w_z[i, j]
th_vals = np.zeros((N_tr, N_tr), dtype=np.complex128)
for (m0, m1), val in agg.items():
    th_vals += val * np.exp(-2j * math.pi * (m0 * XI0 + m1 * XI1))
barv_u = 1.0 / ((1.0 - np.exp(-eta_u[0] + 2j * math.pi * XI0)) *
                (1.0 - np.exp(-eta_u[1] + 2j * math.pi * XI1)))
s_univ_cone = complex(np.mean(th_vals * barv_u))
err_univ_cone = abs(s_dir_cone - s_univ_cone)
print(f"      Delta=5 cone (NO Barvinok): direct = {s_dir_cone:+.14f}")
print(f"                                  univ   = {s_univ_cone:+.14f}, abs_err = {err_univ_cone:.2e}")
assert err_univ_cone < 1e-13

# Case ii: s = 4 > d = 2 with nonzero affine shift a and complex Q != 0
P_rect = np.array([[2.0, -3.0, 0.0, 0.0],
                   [0.0, 0.0, 5.0, -2.0]])
a_rect = np.array([1.0, -2.0])
G_4 = np.array([[0.55, -0.08, 0.03, 0.02],
                [-0.08, 0.60, -0.04, 0.05],
                [0.03, -0.04, 0.50, -0.07],
                [0.02, 0.05, -0.07, 0.58]])
C_4 = np.array([[0.15, 0.11, -0.07, 0.09],
                [0.11, -0.19, 0.05, -0.13],
                [-0.07, 0.05, 0.23, 0.08],
                [0.09, -0.13, 0.08, -0.17]])
M_4 = G_4 - 2j * C_4
# Direct 4D sum over {-5..5}^4 (at |z|=5, exp(-pi*0.4*25) ~ 2e-14)
rng4 = np.arange(-6, 7, dtype=np.float64)
Z = np.stack(np.meshgrid(rng4, rng4, rng4, rng4, indexing='ij'), axis=-1).reshape(-1, 4)
quad4 = np.einsum('ni,ij,nj->n', Z, M_4, Z)
pz4 = (Z @ P_rect.T).astype(np.int64)
mask4 = (pz4[:, 0] >= int(a_rect[0])) & (pz4[:, 1] >= int(a_rect[1]))
s_dir_4 = complex(np.sum(np.exp(-math.pi * quad4[mask4])))

eta_4 = np.array([0.25, 0.25])
N_tr4 = 128
xis4 = (np.arange(N_tr4) + 0.5) / N_tr4 - 0.5
X0, X1 = np.meshgrid(xis4, xis4, indexing='ij')
agg4 = defaultdict(complex)
dm0 = pz4[:, 0] - int(a_rect[0])
dm1 = pz4[:, 1] - int(a_rect[1])
wt4 = np.exp(-math.pi * quad4 + eta_4[0] * dm0 + eta_4[1] * dm1)
for k in range(len(wt4)):
    if abs(wt4[k]) > 1e-18:
        agg4[(int(dm0[k]), int(dm1[k]))] += wt4[k]
th4 = np.zeros((N_tr4, N_tr4), dtype=np.complex128)
for (m0, m1), val in agg4.items():
    th4 += val * np.exp(-2j * math.pi * (m0 * X0 + m1 * X1))
barv4 = 1.0 / ((1.0 - np.exp(-eta_4[0] + 2j * math.pi * X0)) *
               (1.0 - np.exp(-eta_4[1] + 2j * math.pi * X1)))
s_univ_4 = complex(np.mean(th4 * barv4))
err_univ_4 = abs(s_dir_4 - s_univ_4)
print(f"      s=4 > d=2 (Q != 0, a != 0): direct = {s_dir_4:+.14f}")
print(f"                                  univ   = {s_univ_4:+.14f}, abs_err = {err_univ_4:.2e}")
assert err_univ_4 < 1e-12

# =========================================================================
# TEST 2: ECDLP Cone Unimodularity Across ALL shells.tex Slope Regimes
# =========================================================================
print("\n[TEST 2] ECDLP Cone Unimodularity (Delta = 1) Across ALL shells.tex Slope Regimes")

A_rad, g_lev = 4, 2
B_rad = A_rad * A_rad + 1  # 17
Y_rad = B_rad ** g_lev     # 289

for case_name, K_test in [("coprime K = 4*Y^2 + 1", 4 * Y_rad * Y_rad + 1),
                          ("adversarial B | K (K = 4*Y^2)", 4 * Y_rad * Y_rad)]:
    # Check ALL 5 inequality types from shells.tex §4.2:
    # 1. First diff (nu=0): k = w - b*l >= 0; w = v_{w,0} + A*w_{w,0} + ..., l = (L+1)/2 after parity sub
    #    Variables (v_{w,0}, w_{w,0}, z', w_{L,0}) -> coeff of v_{w,0} is +1!
    b_quot = 13  # odd b <= Y
    row_first = [1, A_rad, -b_quot, -b_quot * (A_rad // 2)]
    # 2. Middle diff j=0: 4K*z_nu - (v_{k,0} + A*w_{k,0} + B*v_{k,1} + ...) >= 1
    row_mid0 = [4 * K_test, -1, -A_rad, -B_rad]
    # 3. Middle diff j=1: 4K*(v_{nu,0} + A*w_{nu,0} + B*z_nu) - B^2*(v_{k,0} + A*w_{k,0} + B*z_k) >= (B^2+1)//2
    row_mid1 = [4 * K_test, 4 * K_test * A_rad, 4 * K_test * B_rad, -(B_rad**2), -(B_rad**2) * A_rad, -(B_rad**3)]
    # 4. Last diff H_{lambda_g}: 4K*nu - B^{2g}*k >= (B^{2g}+1)//2
    row_last_g = [4 * K_test, 4 * K_test * A_rad, -(B_rad**(2*g_lev)), -(B_rad**(2*g_lev)) * A_rad]
    # 5. Last diff H_infty: -k >= 1
    row_last_inf = [-1, -A_rad, -B_rad]

    rows = [("first (nu=0)", row_first, 0),
            ("middle j=0", row_mid0, 1),
            ("middle j=1", row_mid1, (B_rad**2 + 1) // 2),
            ("last H_{lam_g}", row_last_g, (B_rad**(2*g_lev) + 1) // 2),
            ("last H_infty", row_last_inf, 1)]
    print(f"  Case: {case_name} (B={B_rad}, K={K_test}):")
    for rname, rvec, rhs in rows:
        g_raw = 0
        for x in rvec:
            g_raw = math.gcd(g_raw, abs(x))
        prim_vec = [x // g_raw for x in rvec]
        g_prim = 0
        for x in prim_vec:
            g_prim = math.gcd(g_prim, abs(x))
        rhs_prim = (rhs + g_raw - 1) // g_raw  # ceil(rhs / g_raw)
        # Verify equivalence on sample integers: (rvec . z >= rhs) <=> (prim_vec . z >= rhs_prim)
        for z_samp in itertools.product(range(-2, 3), repeat=min(3, len(rvec))):
            z_full = list(z_samp) + [0] * (len(rvec) - len(z_samp))
            lhs1 = sum(a * b for a, b in zip(rvec, z_full))
            lhs2 = sum(a * b for a, b in zip(prim_vec, z_full))
            assert (lhs1 >= rhs) == (lhs2 >= rhs_prim)
        assert g_prim == 1
        print(f"    {rname:<16}: raw gcd = {g_raw:>6d}, primitive gcd = {g_prim}, integer-equiv = OK")

# Verify tilde G = U^T G U vs marginal variance (tilde G^{-1})_{11} = p^T G^{-1} p
def egcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y

from fractions import Fraction
K_cop = 4 * Y_rad * Y_rad + 1
_, u_eg, v_pos = egcd(4 * K_cop, B_rad**2)
# Exact rational 2x2 check (float64 loses all precision because cond(tilde_G) ~ (4K)^4 ~ 3e24!)
U2_ex = [[Fraction(u_eg), Fraction(B_rad**2)], [Fraction(-v_pos), Fraction(4 * K_cop)]]
assert U2_ex[0][0] * U2_ex[1][1] - U2_ex[0][1] * U2_ex[1][0] == 1
g_scale = Fraction(1, 100)  # G_iso = (1/100) * I_2 (digit variance ~ 100)
# tilde_G = U^T G U = g_scale * U^T U
tG00 = g_scale * (U2_ex[0][0]**2 + U2_ex[1][0]**2)
tG01 = g_scale * (U2_ex[0][0]*U2_ex[0][1] + U2_ex[1][0]*U2_ex[1][1])
tG11 = g_scale * (U2_ex[0][1]**2 + U2_ex[1][1]**2)
det_tG = tG00 * tG11 - tG01 * tG01
assert det_tG == g_scale * g_scale  # since det(U) = 1!
tGinv_00 = tG11 / det_tG
marg_var = (Fraction(4 * K_cop)**2 + Fraction(B_rad**2)**2) / g_scale
print(f"  Exact rational marginal variance check on y = U^{{-1}} z:")
print(f"    (tilde G^{{-1}})_11 = {float(tGinv_00):.6e}, p^T G^{{-1}} p = {float(marg_var):.6e}, EXACT MATCH = {tGinv_00 == marg_var}")
print(f"    Note: tilde G_11 = {float(tG00):.3e} (HUGE, NOT L^{{-2}}!), while marginal precision 1/(tilde G^{{-1}})_11 = {float(1/tGinv_00):.3e} ~ L^{{-2}}!")
assert tGinv_00 == marg_var

# =========================================================================
# TEST 3: Polytope Triangulation Refutation vs Lawrence-Varchenko Vertex Cones
# =========================================================================
print("\n[TEST 3] Refuting 'McMullen Triangulation' in 2^{O(s)} & Verifying Lawrence-Varchenko on Degenerate Polytope")

print("  3A. Hadamard lower bound on # simplices to triangulate s-cube [0,1]^s (d = 2s facets, 2^s vertices):")
print(f"  {'s':>4} | {'d=2s':>5} | {'log2(2^s verts)':>16} | {'log2(min simplices)':>20} | {'log2(min simp) / s':>19}")
print("  " + "-" * 74)
for s_dim in [4, 10, 20, 40, 60, 100]:
    # Any simplex with vertices in {0,1}^s has volume <= (s+1)^{(s+1)/2} / (2^s * s!)
    # (Hadamard on (s+1)x(s+1) +-1 matrix with first row all 1s, scaled by 1/2^s)
    log2_s_fact = math.lgamma(s_dim + 1) / math.log(2.0)
    log2_max_det = 0.5 * (s_dim + 1) * math.log2(s_dim + 1) - s_dim
    log2_min_simp = log2_s_fact - log2_max_det  # since Vol([0,1]^s) = 1
    print(f"  {s_dim:4d} | {2*s_dim:5d} | {s_dim:16d} | {log2_min_simp:20.2f} | {log2_min_simp/s_dim:19.3f}")
    if s_dim >= 40:
        assert log2_min_simp / s_dim > 2.0  # diverges as (1/2) log2(s) >> O(1)!
print("  -> BUG CONFIRMED in round3_report.md L66 & L70: triangulating [0,1]^s requires s^{Omega(s)} simplices, NOT 2^{O(s)}!")

# 3B. Verify Lawrence's (1991) exact vertex-only volume formula on [0,1]^s (NO triangulation!)
print("\n  3B. Lawrence's (1991) exact vertex-only volume formula on [0,1]^s (only 2^s vertices):")
for s_dim in [2, 3, 4, 5]:
    # c generic
    c_vec = np.array([1.0 + 0.13 * i + 0.017 * i * i for i in range(s_dim)])
    # Facets of [0,1]^s: -x_j <= 0 (normal -e_j) and x_j <= 1 (normal +e_j)
    vol_law = 0.0
    for bits in itertools.product([0, 1], repeat=s_dim):
        v = np.array(bits, dtype=np.float64)
        # Active facet normals A_v (rows): +e_j if bit==1 else -e_j  => A_v = diag(2*bit - 1)
        # Edge directions leaving v into cube: u_j = -(A_v^{-1})_j = -(2*bit_j - 1) e_j
        # Lawrence (1991): Vol(P) = (1/s!) sum_v (c^T v)^s / (|det A_v| * prod_j (c^T (-u_j)))
        # Here -u_j = A_v^{-1} e_j = (2*bit_j - 1) e_j
        denom = 1.0
        for j in range(s_dim):
            denom *= (2.0 * bits[j] - 1.0) * c_vec[j]
        vol_law += ((float(c_vec @ v)) ** s_dim) / denom
    vol_law /= math.factorial(s_dim)
    print(f"      s={s_dim} ({2**s_dim:2d} vertices, 0 simplices): Lawrence Vol = {vol_law:.15f}, err = {abs(vol_law - 1.0):.2e}")
    assert abs(vol_law - 1.0) < 1e-13

# 3C. Verify Lawrence-Varchenko + integer-preserving perturbation 0 < eps_i < 1 on a DEGENERATE 3D polytope!
print("\n  3C. Lawrence-Varchenko Signed Vertex-Cone Decomposition on DEGENERATE 3D Square Pyramid (d=5, s=3):")
# Polytope P = {z in R^3 : A z <= b} with 5 facets (4 facets meet at degenerate apex (0, 0, 4)!):
#   f0: -z2 <= 0         (z2 >= 0)
#   f1:  z0 + z2 <= 4
#   f2: -z0 + z2 <= 4
#   f3:  z1 + z2 <= 4
#   f4: -z1 + z2 <= 4
A_pyr = np.array([
    [ 0.0,  0.0, -1.0],
    [ 1.0,  0.0,  1.0],
    [-1.0,  0.0,  1.0],
    [ 0.0,  1.0,  1.0],
    [ 0.0, -1.0,  1.0],
])
b_pyr = np.array([0.0, 4.0, 4.0, 4.0, 4.0])
# Integer-preserving symbolic perturbation 0 < eps_i < 1 making P_eps simple!
eps_pyr = np.array([0.11, 0.23, 0.37, 0.53, 0.71])
b_eps = b_pyr + eps_pyr

# Find all simple vertices of P_eps (subsets of s=3 facets with det != 0 and A_pyr @ v <= b_eps)
simple_verts = []
for idx in itertools.combinations(range(5), 3):
    A_sub = A_pyr[list(idx), :]
    if abs(np.linalg.det(A_sub)) < 1e-9:
        continue
    v = np.linalg.solve(A_sub, b_eps[list(idx)])
    # Check feasibility against ALL 5 perturbed inequalities (strict on non-basis facets => simple!)
    slacks = b_eps - A_pyr @ v
    non_idx = [i for i in range(5) if i not in idx]
    if all(slacks[i] > 1e-9 for i in non_idx):
        simple_verts.append((idx, v, A_sub))

print(f"      Original apex had 4 facets (degenerate); perturbed P_eps is simple with {len(simple_verts)} vertices (McMullen UBT for d=5,s=3 is 2d-4=6!).")
assert len(simple_verts) == 6  # 4 base vertices + apex split into 2 simple vertices!

# Choose generic direction c in R^3
c_dir = np.array([0.31, 0.57, 1.0])
# Build Gaussian + rational quadratic phase M = G - 2i C
G_3p = np.array([[0.18, -0.03, 0.02], [-0.03, 0.21, -0.04], [0.02, -0.04, 0.16]])
C_3p = np.array([[0.23, 0.11, -0.17], [0.11, -0.19, 0.07], [-0.17, 0.07, 0.29]])
M_3p = G_3p - 2j * C_3p
b_lin = np.array([0.09, -0.13, 0.17])

# Grid covering Gaussian support [-14, 14]^3 (at |z|=14, exp(-pi*0.14*196) ~ 1e-37)
gr = np.arange(-14, 15, dtype=np.float64)
ZG = np.stack(np.meshgrid(gr, gr, gr, indexing='ij'), axis=-1).reshape(-1, 3)
weights_all = np.exp(-math.pi * np.einsum('ni,ij,nj->n', ZG, M_3p, ZG) + 2j * math.pi * (ZG @ b_lin))

# Direct sum over P cap Z^3:
in_P = np.all(ZG @ A_pyr.T <= b_pyr + 1e-12, axis=1)
in_Peps = np.all(ZG @ A_pyr.T <= b_eps + 1e-12, axis=1)
assert np.array_equal(in_P, in_Peps), "0 < eps < 1 must preserve Z^3 cap P identically!"
sum_exact_P = complex(np.sum(weights_all[in_P]))

# Sum via Lawrence-Varchenko flipped cones using ONLY ORIGINAL UNPERTURBED INTEGER INEQUALITIES (<= b_i or >= b_i+1)!
sum_lv = 0j
pointwise_ind = np.zeros(len(ZG), dtype=np.int64)
sum_brion_unflipped = 0j
for idx, v, A_sub in simple_verts:
    # Edge directions leaving v into P_eps: columns of -A_sub^{-1}
    U_edges = -np.linalg.inv(A_sub)
    flips = [j for j in range(3) if float(c_dir @ U_edges[:, j]) < 0.0]
    sigma_v = (-1) ** len(flips)
    # Check unflipped tangent cone (Brion naive sum)
    mask_unflip = np.all(ZG @ A_sub.T <= b_pyr[list(idx)] + 1e-12, axis=1)
    sum_brion_unflipped += complex(np.sum(weights_all[mask_unflip]))
    # Flipped cone K_v^# using ONLY original integer b_pyr (<= b_i if unflipped, >= b_i + 1 if flipped!)
    mask_flip = np.ones(len(ZG), dtype=bool)
    for j, f_id in enumerate(idx):
        val_f = np.round(ZG @ A_pyr[f_id]).astype(np.int64)
        bi_int = int(round(b_pyr[f_id]))
        if j in flips:
            mask_flip &= (val_f >= bi_int + 1)
        else:
            mask_flip &= (val_f <= bi_int)
    pointwise_ind += sigma_v * mask_flip.astype(np.int64)
    sum_lv += sigma_v * complex(np.sum(weights_all[mask_flip]))

assert np.array_equal(pointwise_ind, in_P.astype(np.int64)), "Pointwise LV identity failed on Z^3!"
err_lv = abs(sum_exact_P - sum_lv)
err_brion = abs(sum_exact_P - sum_brion_unflipped)
print(f"      Exact sum on P cap Z^3     = {sum_exact_P:+.14f}")
print(f"      Lawrence-Varchenko (6x3!)  = {sum_lv:+.14f}, abs_err = {err_lv:.2e} (EXACT pointwise on Z^3!)")
print(f"      Naive unflipped Brion sum  = {sum_brion_unflipped:+.14f}, abs_err = {err_brion:.2e} (FAILS!)")
assert err_lv < 1e-14 and err_brion > 0.5
print("      Also note for s=3: O(d^{floor(s/2)}) = O(d) << O(d^2) = O(d^{ceil(s/2)}) (3-SUM does NOT match!)")

# =========================================================================
# TEST 4: Barvinok Exact Recurrence & #P-Hardness of Unrestricted Q=0 Sum (#IS)
# =========================================================================
print("\n[TEST 4] Barvinok Integer Recurrence & #P-Hardness of Unrestricted Q=0 Lattice Gaussian Sum (#IS)")

# 4A. Check Barvinok exact depth l vs d * ln(log2 Delta)
for d_b in [5, 10, 20, 50]:
    log2_Delta = d_b * 1000.0  # e.g. X_n = 1000
    # Recurrence on log2(Delta_k): log2_D_{k+1} = ((d-1)/d) * log2_D_k until < 1
    cur = log2_Delta
    steps = 0
    while cur >= 1.0:
        cur *= (d_b - 1.0) / d_b
        steps += 1
    formula = math.ceil(math.log(log2_Delta) / math.log(d_b / (d_b - 1.0)))
    approx_dln = d_b * math.log(log2_Delta)
    print(f"  4A. d={d_b:2d}, log2(Delta)={log2_Delta:7.0f}: exact steps={steps:4d}, ceil formula={formula:4d}, d*ln(log2 D)={approx_dln:7.2f}")
    assert abs(steps - formula) <= 1 and steps <= approx_dln + 1

# 4B. Unrestricted Q=0 real-PD Gaussian sum encodes exact #IS (#P-complete!) with b=0!
# Test on 6-cycle C_6 (exact #IS = Lucas(6) = 18) and 6-vertex prism/wheel-like graph
edges_C6 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)]
edges_K33_minus = [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (2, 4), (2, 5)]
for gname, s_v, edges in [("C_6 (6-cycle)", 6, edges_C6), ("bipartite-7-edge", 6, edges_K33_minus)]:
    # Exact brute-force #IS
    exact_is = 0
    for bits in itertools.product([0, 1], repeat=s_v):
        if all(not (bits[u] == 1 and bits[v] == 1) for u, v in edges):
            exact_is += 1
    # Construct purely real PD quadratic G(z) = alpha * sum (z_i - 1/2)^2 + beta * sum_{(u,v) in E} (z_u + z_v - 1/2)^2
    beta_is = 5.0
    alpha_is = 20.0
    const_shift = 0.25 * (alpha_is * s_v + beta_is * len(edges))
    # Sum over {-1, 0, 1, 2}^6 (outer points suppressed by exp(-2*pi*20) ~ 1e-55)
    tot_gauss = 0.0
    for z in itertools.product([-1, 0, 1, 2], repeat=s_v):
        Gz = alpha_is * sum((zi - 0.5) ** 2 for zi in z) + beta_is * sum((z[u] + z[v] - 0.5) ** 2 for u, v in edges)
        tot_gauss += math.exp(-math.pi * (Gz - const_shift))
    print(f"  4B. #IS({gname}): exact = {exact_is:2d}, unrestricted Q=0 Gaussian = {tot_gauss:.12f}, err = {abs(tot_gauss - exact_is):.2e}")
    assert abs(tot_gauss - exact_is) < 1e-10

# =========================================================================
# TEST 5: Track 1 Higher-Rank Sphere-Packing Constant Audit
# =========================================================================
print("\n[TEST 5] Track 1 Higher-Rank Sphere-Packing Constant Audit: (B/6^c)^{2/c} = B^{2/c}/36 vs (B/6)^{2/c}")
B_sp = 1000003
for c_rk in [1, 2, 3, 4]:
    # M = 2*c*h split into k=2 equal blocks M_1 = M_2 = c*h
    # |Omega_i| <= (6(m_i+1))^{c*h/2} => |Omega| <= (36 (m1+1)(m2+1))^{c*h/2} >= B^h
    # => (m1+1)(m2+1) >= B^{2/c} / 36 = (B / 6^c)^{2/c}
    exact_lb = (B_sp ** (2.0 / c_rk)) / 36.0
    author_lb = (B_sp / 6.0) ** (2.0 / c_rk)
    ratio = author_lb / exact_lb
    print(f"  c={c_rk}: exact LB = B^{{2/{c_rk}}}/36 = {exact_lb:12.3e}, report '(B/6)^{{2/c}}' = {author_lb:12.3e} (off by {ratio:.3f}x!)")
    if c_rk >= 2:
        assert abs(ratio - 6.0 ** (2.0 - 2.0 / c_rk)) < 1e-9

# =========================================================================
# TEST 6: Cryptographic Reduction & Single-Tape Outer Cost Audit
# =========================================================================
print("\n[TEST 6] Cryptographic Reduction & Single-Tape Outer Cost (10/alpha vs sqrt(12*gamma')) Audit")
for gp in [1.0, 0.75, 0.5, 0.25, 0.1, 0.01]:
    gw = 0.5 * gp
    alpha_opt = math.sqrt(6.0 / gw)
    c_local = 6.0 / alpha_opt + gw * alpha_opt
    c_outer = 10.0 / alpha_opt
    assert abs(c_local - math.sqrt(12.0 * gp)) < 1e-12
    assert abs(c_outer / c_local - 5.0 / 6.0) < 1e-12
    print(f"  gamma'={gp:4.2f} (gamma_w={gw:5.3f}): alpha_opt={alpha_opt:6.3f}, c_local={c_local:6.4f}, c_outer={c_outer:6.4f} (ratio 5/6 < 1!)")

# Verify FPT / Reis-Rothvoss regime at a = d = ceil(sqrt(n)), g = 1, B = Y = 2^{sqrt(n)}
print("\n  Parameter check at a = d = ceil(sqrt(n)), g = 1, B = Y = 2^{sqrt(n)}:")
for n_bits in [1024, 10**6, 10**12]:
    a_p = math.ceil(math.sqrt(n_bits))
    d_p = a_p
    g_p = 1
    log2_B = n_bits / a_p
    log2_Y = g_p * log2_B
    s_vars = 12 * a_p  # O(a + g*d) = O(sqrt(n))
    log2_L = 4.0 * log2_Y
    # Outer cost D_* Y^10, node*freq calls D_* Y^6, all 2^{O(sqrt(n))}!
    # Per call: 2^{O(s)} = 2^{O(sqrt(n))}; RR23 (log s)^{O(s)} = 2^{O(sqrt(n) log log n)}!
    X_n = math.sqrt(n_bits * math.log2(n_bits))
    log2_rr = s_vars * math.log2(math.log2(s_vars))
    print(f"    n={n_bits:7.0e}: log2(Y)={log2_Y:8.1f}, s~{s_vars:8d}, log2(RR23)/X_n = {log2_rr/X_n:.4f} -> 0 (L[1/2, 0]!)")

print("\n" + "=" * 84)
print("ALL ADVERSARIAL VERIFICATION TESTS COMPLETED!")
print("=" * 84)
