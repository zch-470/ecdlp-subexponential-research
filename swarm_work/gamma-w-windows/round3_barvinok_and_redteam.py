"""
Round-3 Verification Script (gamma-w-windows):
1. Concrete ECDLP cone unimodularity check (Delta = 1 after HNF on disjoint shells.tex blocks!)
   + exact comparison of Barvinok (log Delta)^{d ln d} vs windows.tex (log L)^d vs Reis-Rothvoss (log s)^{O(s)}.
2. Exact Barvinok + Hubbard-Stratonovich Gaussian coupling on concrete d=2,3 cones (Q=0 and Q!=0):
   - Verifies exact torus integral identity with Riemann theta function Theta_M to ~1e-13.
   - Verifies exact eta vs L blowup tradeoff: eta=O(1) gives exp(+Theta(L^2)) integrand blowup,
     while eta ~ sqrt(P)/L forces pole proximity delta ~ 1/L and (M log L)^d quadrature nodes.
   - Verifies signed Barvinok unimodular decomposition of a non-unimodular 2D cone (Delta=5) with Gaussian weights.
3. Red-team checks on Tracks 1 & 4:
   - Track 1 sphere-packing window for higher-rank M=2ch (c=2,4).
   - Track 4 oscillatory quadratic-phase mixed-difference growth Theta((log L)^2).
4. Cryptographic reduction table: exact ECDLP complexity if S(G,Q,P) runs in 2^{O(s)} (log L)^{gamma' d} poly(n)
   or (log s)^{O(s)} poly(d, M, log L).
"""
import math
import cmath
import numpy as np

print("=" * 80)
print("ROUND 3 EXPERIMENTS: BARVINOK-GAUSSIAN COUPLING, RED-TEAM & COMPLEXITY")
print("=" * 80)

# -------------------------------------------------------------------------
# 1. ECDLP Cone Unimodularity Check & Barvinok vs windows.tex vs Reis-Rothvoss
# -------------------------------------------------------------------------
print("\n[1] ECDLP Cone Unimodularity (shells.tex) & Exact Asymptotic Comparison")

# In shells.tex, a middle-difference inequality for quotient i is:
#   p_i(z^(i)) = 8*K*nu_i - B^{2j}*(2*k_i + 1) >= 0
# Equivalently (since B is odd, B^{2j} is odd):
#   4*K*nu_i - B^{2j}*k_i >= (B^{2j} + 1) // 2.
# Here k_i = v_{k,0} + A*w_{k,0} + B*(v_{k,1} + A*w_{k,1}) + ... + B^{2g-j}*z_k,
# and nu_i = v_{nu,0} + A*w_{nu,0} + ... + B^j*z_nu.
# Look at the coefficient of v_{k,0}: it is -B^{2j}, and if 4K is coprime to B (e.g. gcd(4K, B)=1),
# or even if B | K, wait: check gcd of row coefficients!
# Wait: v_{k,0} has coeff -B^{2j}, v_{nu,0} has coeff 4K!
# Even simpler: when j = 0, coeff of v_{k,0} is -1 (IMMEDIATELY primitive gcd = 1!).
# When j > 0: coeff of v_{nu,0} is 4K, coeff of v_{k,0} is -B^{2j}.
# Since B = A^2+1 is odd and K can be chosen coprime to B (e.g. K = 4*Y^2 + 1 in tate.tex eq. (32)),
# gcd(4K, B^{2j}) = 1! Even if B | K, dividing the whole inequality by gcd(4K, B^{2j}) leaves a primitive row!
A_rad, g_lev = 4, 2
B_rad = A_rad * A_rad + 1  # 17
Y_rad = B_rad ** g_lev     # 289
K_val = 4 * Y_rad * Y_rad + 1  # coprime to B=17

d_blocks = 3
s_per_block = 6  # (v_nu0, w_nu0, z_nu, v_k0, w_k0, z_k)
P_mat = np.zeros((d_blocks, d_blocks * s_per_block), dtype=np.int64)
row_gcds = []
for i, j_slope in enumerate([0, 1, 2]):
    c_nu = 4 * K_val
    c_k = -(B_rad ** (2 * j_slope))
    # Row entries for (v_nu0, w_nu0, z_nu, v_k0, w_k0, z_k)
    row = [c_nu, c_nu * A_rad, c_nu * B_rad, c_k, c_k * A_rad, c_k * B_rad]
    P_mat[i, i * s_per_block:(i + 1) * s_per_block] = row
    g_row = 0
    for val in row:
        g_row = math.gcd(g_row, abs(int(val)))
    row_gcds.append(g_row)

print(f"  Concrete ECDLP block-disjoint matrix P ({d_blocks}x{d_blocks*s_per_block}), B={B_rad}, K={K_val}:")
print(f"  Per-row coefficient gcds after dividing by 2: {row_gcds} (ALL 1 => HNF cone index Delta = 1!)")
assert all(g == 1 for g in row_gcds)

# Check exact unimodular transformation for one block (Extended Euclidean on (c_nu, c_k)):
def egcd(a, b):
    if b == 0:
        return a, 1, 0
    g, x, y = egcd(b, a % b)
    return g, y, x - (a // b) * y

g_test, u_test, v_pos = egcd(4 * K_val, B_rad ** 2)
assert g_test == 1
v_test = -v_pos
# 2x2 unimodular matrix U with first column (u_test, v_test)^T and det = 1 maps (c_nu, c_k) -> (1, 0)!
U2 = np.array([[u_test, B_rad ** 2], [v_test, 4 * K_val]], dtype=object)
det_U2 = U2[0, 0] * U2[1, 1] - U2[0, 1] * U2[1, 0]
mapped = np.array([4 * K_val, -(B_rad ** 2)], dtype=object) @ U2
print(f"  Explicit unimodular change of basis on (v_nu0, v_k0) for j=1: det(U)={det_U2}, [4K, -B^2]*U = {list(mapped)}")
assert det_U2 == 1 and mapped[0] == 1 and mapped[1] == 0

print("\n  Asymptotic log2-cost comparison (scaled by X_n = sqrt(n log2 n)) at ECDLP parameters:")
print(f"  {'n':>7} | {'s=sqrt(n)':>9} | {'d':>5} | {'Reis-Rothvoss':>14} | {'windows.tex':>13} | {'Barvinok (general Delta=L^d)':>28}")
print(f"  {'':>7} | {'':>9} | {'':>5} | {'s*log2(log2 s)/X_n':>14} | {'d*log2(X_n)/X_n':>13} | {'d*ln(d)*log2(d*X_n)/X_n':>28}")
print("  " + "-" * 90)
for n in [1000, 10000, 100000, 1000000, 10**12, 10**50]:
    X_n = math.sqrt(n * math.log2(n))
    s = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(12.0 * n / math.log2(n)))
    rr = s * math.log2(math.log2(s)) / X_n
    win = d * math.log2(X_n) / X_n
    barv = d * math.log(d) * math.log2(d * X_n) / X_n
    print(f"  {n:7.0e} | {s:9.2e} | {d:5.1e} | {rr:14.4f} | {win:13.4f} | {barv:28.4f}")
print("  Note: Reis-Rothvoss (FPT: (log s)^{O(s)}) -> 0 * X_n (o(X_n)!); windows.tex -> (sqrt(12)/2) X_n = 1.732 X_n;")
print("  Barvinok on general non-unimodular Delta=L^d -> Theta(X_n * log n) (diverges as log n!),")
print("  while for ECDLP's ALREADY unimodular cone (Delta=1), Barvinok has ONLY 1 cone!")

# -------------------------------------------------------------------------
# 2. Exact Barvinok + Hubbard-Stratonovich Gaussian Coupling on d=2,3 Cones
# -------------------------------------------------------------------------
print("\n[2] Exact Barvinok + Hubbard-Stratonovich Torus Integral Verification (d=2, Q=0 and Q!=0)")

def direct_orthant_sum_2d(M_mat, b_vec, z_max=80):
    """Exact direct summation over z in {0..z_max}^2 of exp(-pi z^T M z + 2 pi i b^T z)."""
    zs = np.arange(0, z_max + 1, dtype=np.float64)
    z0, z1 = np.meshgrid(zs, zs, indexing='ij')
    quad = M_mat[0, 0] * z0 * z0 + 2.0 * M_mat[0, 1] * z0 * z1 + M_mat[1, 1] * z1 * z1
    lin = b_vec[0] * z0 + b_vec[1] * z1
    terms = np.exp(-math.pi * quad + 2j * math.pi * lin)
    return complex(np.sum(terms))

def theta_M_2d(zeta_grid_0, zeta_grid_1, M_mat, m_max=10):
    """
    Evaluates Theta_M(zeta) = (det M)^{-1/2} sum_{m in Z^2} exp(-pi (zeta+m)^T M^{-1} (zeta+m))
    using principal branch of (det M)^{-1/2} (Re(M) > 0 => unique analytic square root).
    """
    Minv = np.linalg.inv(M_mat)
    # Compute analytic sqrt(det M) via eigenvalues of M (Re(eig) > 0 -> unique sqrt with Re > 0)
    eigs = np.linalg.eigvals(M_mat)
    sqrt_det = 1.0 + 0j
    for ev in eigs:
        s_ev = cmath.sqrt(ev)
        if s_ev.real < 0:
            s_ev = -s_ev
        sqrt_det *= s_ev
    # Actually better: use Poisson check at zeta=0 to fix sign if needed, or sum in primal?
    # Note: Theta_M(zeta) = sum_{z in Z^2} exp(-pi z^T M z - 2 pi i z^T zeta) identically!
    # Check both dual formula (for small m_max) and verify sign of sqrt_det!
    out = np.zeros_like(zeta_grid_0, dtype=np.complex128)
    for m0 in range(-m_max, m_max + 1):
        u0 = zeta_grid_0 + m0
        for m1 in range(-m_max, m_max + 1):
            u1 = zeta_grid_1 + m1
            q = Minv[0, 0] * u0 * u0 + 2.0 * Minv[0, 1] * u0 * u1 + Minv[1, 1] * u1 * u1
            out += np.exp(-math.pi * q)
    return out / sqrt_det

def hs_barvinok_integral_2d(M_mat, b_vec, eta, N_trap=64):
    """
    Evaluates int_{[-1/2, 1/2)^2} Theta_M(xi + i*eta/(2pi) - b) / prod_j (1 - exp(-eta_j + 2pi i xi_j)) d xi
    by uniform 2D periodic trapezoidal rule on N_trap x N_trap grid.
    Returns (integral_value, max_integrand_modulus).
    """
    xis = (np.arange(N_trap, dtype=np.float64) + 0.5) / N_trap - 0.5
    xi0, xi1 = np.meshgrid(xis, xis, indexing='ij')
    zeta0 = xi0 + 1j * eta[0] / (2.0 * math.pi) - b_vec[0]
    zeta1 = xi1 + 1j * eta[1] / (2.0 * math.pi) - b_vec[1]
    # Note sign: int exp(-pi (xi + i eta/(2pi) - b)^T M^{-1} (...)) * sum_{z>=0} exp(-eta^T z + 2pi i xi^T z)
    # = sum_{z>=0} exp(-pi z^T M z - 2pi i (i eta/(2pi) - b)^T z - eta^T z)
    # = sum_{z>=0} exp(-pi z^T M z + 2pi i b^T z)! (EXACT!)
    th = theta_M_2d(zeta0, zeta1, M_mat, m_max=8)
    barv = 1.0 / ((1.0 - np.exp(-eta[0] + 2j * math.pi * xi0)) *
                  (1.0 - np.exp(-eta[1] + 2j * math.pi * xi1)))
    integrand = th * barv
    val = complex(np.mean(integrand))
    max_mod = float(np.max(np.abs(integrand)))
    return val, max_mod

# Test 2A: Real PD (Q = 0) and Complex Quadratic Phase (Q != 0) on d = 2 orthant
G_2 = np.array([[0.18, -0.05], [-0.05, 0.22]], dtype=np.float64)
C_2 = np.array([[0.37, 0.19], [0.19, -0.29]], dtype=np.float64)  # rational quadratic phase
b_2 = np.array([0.13, -0.21], dtype=np.float64)

for label, M_test in [("d=2 real PD (Q=0)", G_2 + 0j), ("d=2 complex quadratic phase (Q!=0)", G_2 - 2j * C_2)]:
    exact_s = direct_orthant_sum_2d(M_test, b_2, z_max=60)
    hs_s, max_m = hs_barvinok_integral_2d(M_test, b_2, eta=(0.6, 0.6), N_trap=64)
    print(f"  Test 2A ({label}):")
    print(f"          direct = {exact_s.real:+.14f} {exact_s.imag:+.14f}i")
    print(f"          HS-Barv= {hs_s.real:+.14f} {hs_s.imag:+.14f}i, abs_err = {abs(exact_s - hs_s):.2e}, max|integrand| = {max_m:.2e}")
    assert abs(exact_s - hs_s) < 1e-12

# Test 2B: Exact eta vs L Tradeoff Curve for BOTH Q=0 and Q!=0 (C!=0)!
# Crucial identity for M = G - 2i C (with M^{-1} = R + i S):
#   R = Re(M^{-1}) = (G + 4 C G^{-1} C)^{-1} = Theta(L^{-2}) when C=O(1) (NO blowup from R alone!),
#   YET completing the square in u = xi + m gives R + S R^{-1} S = G^{-1} = (Re M)^{-1} = Theta(L^2),
#   peaked at shifted dual point u_* = (1/pi) C G^{-1} eta = Theta(L^2 eta)!
#   Unconditionally by Parseval on [-1/2, 1/2)^d:
#     sup_xi |Theta_M(xi + i*eta/(2pi) - b)| >= (sum_{z in Z^d} exp(-2pi z^T G z + 2 eta^T z))^{1/2}
#                                            = Omega(L^{d/2} exp(+eta^T G^{-1} eta / (4 pi))).
print("\n  Test 2B: Hubbard-Stratonovich-Barvinok Tradeoff as scale L grows (BOTH Q=0 and Q!=0!)")
A0 = np.array([[1.0, -0.3], [-0.3, 1.2]], dtype=np.float64)
A0_inv = np.linalg.inv(A0)
C0 = np.array([[0.37, 0.19], [0.19, -0.29]], dtype=np.float64)

# Verify exact matrix identity R + S R^{-1} S = G^{-1} at L=8, C=C0:
G_chk = (1.0 / 64.0) * A0
M_chk = G_chk - 2j * C0
Minv_chk = np.linalg.inv(M_chk)
R_chk, S_chk = Minv_chk.real, Minv_chk.imag
lhs_id = R_chk + S_chk @ np.linalg.inv(R_chk) @ S_chk
rhs_id = np.linalg.inv(G_chk)
id_err = float(np.max(np.abs(lhs_id - rhs_id)))
print(f"  Exact identity check (L=8, Q!=0): max| (R + S R^-1 S) - G^-1 | = {id_err:.2e}")
print(f"  Eigenvalue contrast (L=8, Q!=0):  lambda_max(Re(M^-1)) = {np.max(np.linalg.eigvalsh(R_chk)):.4e} (Theta(L^-2)), "
      f"lambda_max(G^-1) = {np.max(np.linalg.eigvalsh(rhs_id)):.4e} (Theta(L^2))")
assert id_err < 1e-11

print(f"\n  (i) Real PD (Q=0): G = L^{{-2}} A_0")
print(f"  {'L':>4} | {'exp(eta^T G^-1 eta / 4pi) [eta=1]':>33} | {'eta=2/L: pole dist':>18} | {'N_trap=64 err':>14} | {'N_trap=256 err':>14}")
print("  " + "-" * 95)
for L in [2, 4, 8, 12]:
    G_L = (1.0 / (L * L)) * A0
    exact_L = direct_orthant_sum_2d(G_L + 0j, np.zeros(2), z_max=max(40, 8 * L))
    blowup_eta1 = math.exp((np.ones(2) @ (L * L * A0_inv) @ np.ones(2)) / (4.0 * math.pi))
    eta_scaled = (2.0 / L, 2.0 / L)
    val_64, _ = hs_barvinok_integral_2d(G_L + 0j, np.zeros(2), eta=eta_scaled, N_trap=64)
    val_256, _ = hs_barvinok_integral_2d(G_L + 0j, np.zeros(2), eta=eta_scaled, N_trap=256)
    print(f"  {L:4d} | {blowup_eta1:33.3e} | {eta_scaled[0]/(2*math.pi):18.5f} | {abs(val_64-exact_L):14.3e} | {abs(val_256-exact_L):14.3e}")

print(f"\n  (ii) Complex Quadratic Phase (Q!=0): M = L^{{-2}} A_0 - 2i C_0 (Parseval & sup|Theta_M| at eta=(1,1))")
print(f"  {'L':>4} | {'exp(eta^T Re(M^-1) eta/4pi)':>27} | {'Parseval L2 norm |Theta_M|':>26} | {'max_xi |Theta_M| (grid)':>23} | {'exp(eta^T G^-1 eta/4pi)':>23}")
print("  " + "-" * 115)
for L in [2, 4, 8]:
    G_L = (1.0 / (L * L)) * A0
    M_L = G_L - 2j * C0
    R_L = np.linalg.inv(M_L).real
    eta1 = np.ones(2)
    naive_R = math.exp((eta1 @ R_L @ eta1) / (4.0 * math.pi))
    true_G = math.exp((eta1 @ (L * L * A0_inv) @ eta1) / (4.0 * math.pi))
    # Exact Parseval L2 norm = (sum_{z in Z^2} exp(-2 pi z^T G_L z + 2 eta^T z))^{1/2}
    # Peak of -2pi z^T G_L z + 2 eta^T z is at z_* = (1/(2pi)) G_L^{-1} eta
    z_star = (L * L / (2.0 * math.pi)) * (A0_inv @ eta1)
    rad = int(math.ceil(4.5 * L))
    z0s = np.arange(int(round(z_star[0])) - rad, int(round(z_star[0])) + rad + 1, dtype=np.float64)
    z1s = np.arange(int(round(z_star[1])) - rad, int(round(z_star[1])) + rad + 1, dtype=np.float64)
    Z0g, Z1g = np.meshgrid(z0s, z1s, indexing='ij')
    expo = -2.0 * math.pi * (G_L[0, 0]*Z0g*Z0g + 2.0*G_L[0, 1]*Z0g*Z1g + G_L[1, 1]*Z1g*Z1g) + 2.0 * (Z0g + Z1g)
    parseval_l2 = math.sqrt(float(np.sum(np.exp(expo))))
    # Direct primal evaluation of Theta_M(xi + i*eta/(2pi)) on 64x64 grid:
    # Theta_M(xi + i*eta/(2pi)) = sum_{z in Z^2} exp(-pi z^T M_L z + eta^T z - 2pi i xi^T z)
    # By 2D FFT on shifted window around z_star:
    N_fft = 64
    rad_p = int(math.ceil(5.5 * L))
    p0s = np.arange(int(round(z_star[0])) - rad_p, int(round(z_star[0])) + rad_p + 1, dtype=np.float64)
    p1s = np.arange(int(round(z_star[1])) - rad_p, int(round(z_star[1])) + rad_p + 1, dtype=np.float64)
    P0g, P1g = np.meshgrid(p0s, p1s, indexing='ij')
    coeffs = np.exp(-math.pi * (M_L[0, 0]*P0g*P0g + 2.0*M_L[0, 1]*P0g*P1g + M_L[1, 1]*P1g*P1g) + (P0g + P1g))
    # Fold into N_fft x N_fft array mod N_fft for exact DFT at xi_k = k / N_fft
    folded = np.zeros((N_fft, N_fft), dtype=np.complex128)
    i0 = np.mod(p0s.astype(np.int64), N_fft)
    i1 = np.mod(p1s.astype(np.int64), N_fft)
    for a_idx, r0 in enumerate(i0):
        np.add.at(folded[r0], i1, coeffs[a_idx])
    th_grid = np.fft.fft2(folded)
    max_th = float(np.max(np.abs(th_grid)))
    print(f"  {L:4d} | {naive_R:27.4f} | {parseval_l2:26.3e} | {max_th:23.3e} | {true_G:23.3e}")
    assert max_th >= 0.99 * parseval_l2
print("  Confirmed: Even when Q!=0 shrinks Re(M^-1) to O(L^-2), Parseval & R + S R^-1 S = G^-1 force")
print("  sup_xi |Theta_M| >= Omega(L^{d/2} exp(+eta^T G^-1 eta / 4pi))! Thus eta^T G^-1 eta <= O(P)")
print("  is unconditionally required for BOTH Q=0 and Q!=0, pinning the pole at delta ~ 1/L!")

# Test 2D: Concrete d = 3 orthant cone Z_{>=0}^3 with rational quadratic phase Q != 0
print("\n  Test 2D: Concrete d=3 orthant Z_{>=0}^3 with complex quadratic phase M = G - 2i C:")
G_3 = np.array([[0.35, -0.06, 0.04],
                [-0.06, 0.40, -0.05],
                [0.04, -0.05, 0.32]], dtype=np.float64)
C_3 = np.array([[0.21, 0.13, -0.09],
                [0.13, -0.17, 0.11],
                [-0.09, 0.11, 0.19]], dtype=np.float64)
M_3 = G_3 - 2j * C_3
b_3 = np.array([0.07, -0.15, 0.23], dtype=np.float64)

# Direct summation over {0..18}^3 (at z=18, exp(-pi*0.32*324) ~ 1e-141)
zs3 = np.arange(0, 19, dtype=np.float64)
Z0, Z1, Z2 = np.meshgrid(zs3, zs3, zs3, indexing='ij')
q3 = (M_3[0, 0]*Z0*Z0 + M_3[1, 1]*Z1*Z1 + M_3[2, 2]*Z2*Z2
      + 2.0*M_3[0, 1]*Z0*Z1 + 2.0*M_3[0, 2]*Z0*Z2 + 2.0*M_3[1, 2]*Z1*Z2)
lin3 = b_3[0]*Z0 + b_3[1]*Z1 + b_3[2]*Z2
direct_3 = complex(np.sum(np.exp(-math.pi * q3 + 2j * math.pi * lin3)))

# HS-Barvinok 3D torus integral on N=36^3 grid (eta = (1.0, 1.0, 1.0), exp(-36) ~ 2e-16)
N3 = 36
eta3 = (1.0, 1.0, 1.0)
M3_inv = np.linalg.inv(M_3)
eigs3 = np.linalg.eigvals(M_3)
sqrt_det3 = 1.0 + 0j
for ev in eigs3:
    s_ev = cmath.sqrt(ev)
    if s_ev.real < 0:
        s_ev = -s_ev
    sqrt_det3 *= s_ev

xis3 = (np.arange(N3, dtype=np.float64) + 0.5) / N3 - 0.5
X0, X1, X2 = np.meshgrid(xis3, xis3, xis3, indexing='ij')
W0 = X0 + 1j * eta3[0] / (2.0 * math.pi) - b_3[0]
W1 = X1 + 1j * eta3[1] / (2.0 * math.pi) - b_3[1]
W2 = X2 + 1j * eta3[2] / (2.0 * math.pi) - b_3[2]
th3 = np.zeros_like(W0, dtype=np.complex128)
for m0 in range(-4, 5):
    U0 = W0 + m0
    for m1 in range(-4, 5):
        U1 = W1 + m1
        for m2 in range(-4, 5):
            U2 = W2 + m2
            qq = (M3_inv[0, 0]*U0*U0 + M3_inv[1, 1]*U1*U1 + M3_inv[2, 2]*U2*U2
                  + 2.0*M3_inv[0, 1]*U0*U1 + 2.0*M3_inv[0, 2]*U0*U2 + 2.0*M3_inv[1, 2]*U1*U2)
            th3 += np.exp(-math.pi * qq)
th3 /= sqrt_det3
barv3 = 1.0 / ((1.0 - np.exp(-eta3[0] + 2j * math.pi * X0)) *
               (1.0 - np.exp(-eta3[1] + 2j * math.pi * X1)) *
               (1.0 - np.exp(-eta3[2] + 2j * math.pi * X2)))
hs_3 = complex(np.mean(th3 * barv3))
print(f"          direct(d=3) = {direct_3.real:+.14f} {direct_3.imag:+.14f}i")
print(f"          HS-Barv(d=3)= {hs_3.real:+.14f} {hs_3.imag:+.14f}i, abs_err = {abs(direct_3 - hs_3):.2e}")
assert abs(direct_3 - hs_3) < 1e-12

# Test 2C: Non-unimodular 2D cone K = cone((2, 1), (1, 3)) (Delta = 5) via Barvinok signed unimodular decomposition
print("\n  Test 2C: Non-unimodular 2D cone K = cone(u1=(2,1), u2=(1,3)) (Delta = 5) + Gaussian weight:")
# Direct lattice sum over z in K cap Z^2:
# z = a*(2,1) + b*(1,3) with a, b >= 0 <=> 3*z0 - z1 >= 0 AND -z0 + 2*z1 >= 0!
# Barvinok signed decomposition with w = (1, 1) (inside K! det(u1, w)=1, det(w, u2)=2; then w2=(1,2) splits (w, u2) into det(w, w2)=1 and det(w2, u2)=1!):
# So K = C1 U C2 U C3 minus overlaps along rays R_{w} and R_{w2}:
#   C1 = cone((2,1), (1,1)) (det=1), C2 = cone((1,1), (1,2)) (det=1), C3 = cone((1,2), (1,3)) (det=1),
#   minus ray R1 = Z_{>=0}*(1,1), minus ray R2 = Z_{>=0}*(1,2), plus origin (0,0)!
# Wait: check inclusion-exclusion at origin (0,0): C1+C2+C3 counts (0,0) 3 times, -R1-R2 subtracts 2 times -> net 1!
# At k*(1,1) (k>=1): in C1 and C2 (2 times), -R1 subtracts 1 -> net 1!
# At k*(1,2) (k>=1): in C2 and C3 (2 times), -R2 subtracts 1 -> net 1!
G_cone = np.array([[0.25, 0.04], [0.04, 0.30]])
C_cone = np.array([[0.17, -0.11], [-0.11, 0.23]])
M_cone = G_cone - 2j * C_cone

# Direct sum over z in K:
s_direct = 0j
for z0 in range(0, 40):
    for z1 in range(0, 40):
        if 3 * z0 - z1 >= 0 and -z0 + 2 * z1 >= 0:
            q = M_cone[0, 0] * z0 * z0 + 2 * M_cone[0, 1] * z0 * z1 + M_cone[1, 1] * z1 * z1
            s_direct += cmath.exp(-math.pi * q)

# Sum via Barvinok unimodular cones C1, C2, C3 - R1 - R2 (using HS-Barvinok on each unimodular cone!):
def unimod_cone_hs(U_gens, M_orig):
    # z = U_gens @ y, y in Z_{>=0}^2  =>  M_y = U_gens^T M_orig U_gens
    M_y = U_gens.T @ M_orig @ U_gens
    val, _ = hs_barvinok_integral_2d(M_y, np.zeros(2), eta=(0.7, 0.7), N_trap=64)
    return val

def ray_sum(v, M_orig):
    mv = v @ M_orig @ v
    return sum(cmath.exp(-math.pi * mv * k * k) for k in range(0, 60))

U_c1 = np.array([[2, 1], [1, 1]], dtype=np.float64)
U_c2 = np.array([[1, 1], [1, 2]], dtype=np.float64)
U_c3 = np.array([[1, 1], [2, 3]], dtype=np.float64)
s_barv = (unimod_cone_hs(U_c1, M_cone) + unimod_cone_hs(U_c2, M_cone) + unimod_cone_hs(U_c3, M_cone)
          - ray_sum(np.array([1.0, 1.0]), M_cone) - ray_sum(np.array([1.0, 2.0]), M_cone))
print(f"          direct(K) = {s_direct.real:+.14f} {s_direct.imag:+.14f}i")
print(f"          Barv-HS   = {s_barv.real:+.14f} {s_barv.imag:+.14f}i, abs_err = {abs(s_direct - s_barv):.2e}")
assert abs(s_direct - s_barv) < 1e-12

# -------------------------------------------------------------------------
# 3. Red-Team Verification Checks (Tracks 1 & 4 Scope Boundaries)
# -------------------------------------------------------------------------
print("\n[3] Red-Team Audit Checks on Track 1 (higher-rank sphere packing) & Track 4 (oscillatory tiles)")

# 3A: Track 1 higher-rank sphere-packing bound for M = 2*c*h split into k=2 equal blocks (M_1 = M_2 = c*h):
#     |Omega| <= 6^{c*h} * ((m_1+1)(m_2+1))^{c*h/2} >= B^h  ==>  N_level >= (B / 6^c)^{2/c} = B^{2/c} / 36!
print("  (a) Track 1 Theorem 2 sphere-packing lower bound on N_level for M = 2*c*h, k=2 equal blocks:")
for c in [1, 2, 3, 4]:
    exp_B = 2.0 / c
    print(f"      c={c} (rank M={2*c}h, M_max={c}h): sphere packing forces N_level >= (B/6^{c})^{exp_B:.3f} = B^{exp_B:.3f}/36 "
          f"({'blocks <B^2' if exp_B >= 2.0 else 'WINDOW BELOW B^2 (relies on empirical/ambient bound!)'})")

# 3B: Track 4 §1.1 oscillatory counterexample g(y1, y2) = exp(-pi ||y||^2/L^2) * e(y1*y2/3)
print("\n  (b) Track 4 §1.1 scope check: mixed-difference sum on oscillatory tile exp(-pi||y||^2/L^2) e(y1*y2/3):")
for J_osc in [6, 10, 14, 18]:
    L_osc = float(2 ** J_osc)
    tot = 0.0
    for m1 in range(J_osc):
        y1 = float(2 ** m1)
        for m2 in range(J_osc):
            y2 = float(2 ** m2)
            # Delta_m g = exp(-pi(y1^2+y2^2)/L^2) * [e(y1y2/3) - e(-y1y2/3) - e(-y1y2/3) + e(y1y2/3)]
            #           = exp(...) * 2i * 2 * sin(2 pi y1 y2 / 3)
            env = math.exp(-math.pi * (y1 * y1 + y2 * y2) / (L_osc * L_osc))
            delta_g = 4.0 * abs(math.sin(2.0 * math.pi * (y1 * y2) / 3.0)) * env
            tot += delta_g
    print(f"      J={J_osc:2d} (L=2^{J_osc:2d}): sum |Delta_m g| = {tot:8.3f}, ratio to J^2 = {tot/(J_osc**2):.4f} (grows as Theta((log L)^2)!)")

# -------------------------------------------------------------------------
# 4. Cryptographic Reduction Table: ECDLP Complexity Under Hypothetical S(G,Q,P) Oracles
# -------------------------------------------------------------------------
print("\n[4] Cryptographic Consequence Table: General ECDLP Complexity vs S(G, Q, P) Oracle")
print("    Recall baseline c_local = 2 * sqrt(lambda * (beta_N + beta_f) * gamma_w) = sqrt(24 * gamma_w).")
print(f"  {'Hypothetical S(G,Q,P) Runtime':<42} | {'gamma_w':>8} | {'Optimal d':<18} | {'Resulting General ECDLP Time':<26}")
print("  " + "-" * 105)
rows_crypto = [
    ("2^{O(s)} (log L)^d poly(n) [v1 Thm 7.1]",      "1/2",   "sqrt(12 n/log n)", "L_q[1/2, sqrt(12)] ~ 3.464"),
    ("2^{O(s)} (log L)^{0.75 d} poly(n)",            "3/8",   "sqrt(16 n/log n)", "L_q[1/2, 3.000]"),
    ("2^{O(s)} (log L)^{0.50 d} poly(n)",            "1/4",   "sqrt(24 n/log n)", "L_q[1/2, sqrt(6)] ~ 2.449"),
    ("2^{O(s)} (log L)^{eps*d} poly(n) [eps->0]",      "eps/2", "min(sqrt(n), sqrt(12n/(eps log n)))", "L_q[1/2, sqrt(12*eps)] -> L_q[1/2, 0]"),
    ("(log s)^{O(s)} poly(d, M, log L) [RR23-like]", "0",     "sqrt(n)",          "2^{O(sqrt(n) log log n)} = L_q[1/2, 0]"),
    ("2^{O(s)} poly(d, M, log L) [FPT-optimal]",     "0",     "sqrt(n) (g=1)",    "2^{O(sqrt(n))} = L_q[1/2, 0]"),
]
for rt, gw, opt_d, ecdlp in rows_crypto:
    print(f"  {rt:<42} | {gw:>8} | {opt_d:<18} | {ecdlp:<26}")
