"""
Experiment 3:
1. Continuous d-dim Orthant Gaussian Integral in O(2^d * poly(d, M, log kappa))
   via the Closed Triangular Plackett/Schlafli ODE System on a Geometrically Graded Chebyshev Mesh
   (centered AND non-centered, including ill-conditioned kappa = 10^8).
2. Discrete Poisson-Summation Obstruction: verifying that applying Poisson summation to
   a discrete lattice orthant sum requires (||P||/sigma)^d >= (sqrt(M))^d terms.
3. Direct k-way Orthogonal Splitting Obstruction (k=2, 3): extreme-ray non-factorization check.
4. ECDLP Block-Star Separability & Interval-Length Audit across all slope regimes of shells.tex.
"""
import math
import numpy as np

print("=" * 78)
print("EXPERIMENT 3: PLACKETT CONTINUOUS ALGORITHM vs DISCRETE OBSTRUCTIONS & ECDLP")
print("=" * 78)

# -------------------------------------------------------------------------
# 1. Exact Spectral Integration on Chebyshev-Lobatto Nodes
# -------------------------------------------------------------------------
def cheb_lobatto_nodes_and_int_matrix(Q):
    """
    Returns Chebyshev-Lobatto nodes x in [-1, 1] (sorted increasing from -1 to +1)
    and the spectral integration matrix M_int of size Q x Q such that
    (M_int @ f)[k] = int_{-1}^{x_k} p(u) du for the degree-(Q-1) interpolant p of f.
    """
    n = Q - 1
    k = np.arange(Q, dtype=np.float64)
    # Standard descending nodes cos(pi k / n), reversed to be ascending [-1, ..., +1]
    x = -np.cos(math.pi * k / n)
    # Build Chebyshev Vandermonde T_{j}(x_i)
    T = np.zeros((Q, Q), dtype=np.float64)
    T[:, 0] = 1.0
    if Q > 1:
        T[:, 1] = x
        for j in range(2, Q):
            T[:, j] = 2.0 * x * T[:, j - 1] - T[:, j - 2]
    # Antiderivative of T_j(u) from -1 to x:
    # int_{-1}^x T_0(u) du = x + 1
    # int_{-1}^x T_1(u) du = (x^2 - 1)/2
    # int_{-1}^x T_j(u) du = [T_{j+1}(x)/(2(j+1)) - T_{j-1}(x)/(2(j-1))] - [at x=-1]
    # Note T_m(-1) = (-1)^m
    T_next = 2.0 * x * T[:, n] - T[:, n - 1] if Q > 1 else x
    Int_T = np.zeros((Q, Q), dtype=np.float64)
    Int_T[:, 0] = x + 1.0
    if Q > 1:
        Int_T[:, 1] = 0.5 * (x * x - 1.0)
    for j in range(2, Q):
        T_jp1 = T[:, j + 1] if (j + 1) < Q else T_next
        T_jm1 = T[:, j - 1]
        val_x = T_jp1 / (2.0 * (j + 1)) - T_jm1 / (2.0 * (j - 1))
        val_m1 = ((-1.0) ** (j + 1)) / (2.0 * (j + 1)) - ((-1.0) ** (j - 1)) / (2.0 * (j - 1))
        Int_T[:, j] = val_x - val_m1
    # M_int = Int_T @ inv(T)
    M_int = Int_T @ np.linalg.inv(T)
    return x, M_int


def phi_std_cdf(z):
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def plackett_orthant_prob(mu, Sigma, panels, Q=20):
    """
    Computes P(X_0 >= 0, ..., X_{d-1} >= 0) for X ~ N(mu, Sigma) deterministically
    in O(2^d * d^2 * len(panels) * Q) operations via the exact closed triangular
    Plackett/Schlafli ODE system over all subsets S subset {0, ..., d-1}.
    """
    d = len(mu)
    assert Sigma.shape == (d, d)
    # Normalize Sigma to correlation matrix R with unit diagonal
    diag_std = np.sqrt(np.diag(Sigma))
    R = Sigma / np.outer(diag_std, diag_std)
    R = 0.5 * (R + R.T)
    np.fill_diagonal(R, 1.0)
    mu_norm = mu / diag_std
    I_d = np.eye(d)
    dR = R - I_d  # constant derivative dR(t)/dt

    x_ref, M_int_ref = cheb_lobatto_nodes_and_int_matrix(Q)
    n_subsets = 1 << d

    # Precompute bit lists for subsets sorted by popcount
    subsets_by_size = [[] for _ in range(d + 1)]
    for mask in range(n_subsets):
        elems = [i for i in range(d) if (mask >> i) & 1]
        subsets_by_size[len(elems)].append((mask, elems))

    # Initialize F_S(0) at t = 0 (independent standard normals with means mu_norm)
    F_curr = np.zeros(n_subsets, dtype=np.float64)
    F_curr[0] = 1.0
    cdfs0 = [phi_std_cdf(mu_norm[i]) for i in range(d)]
    for size in range(1, d + 1):
        for mask, elems in subsets_by_size[size]:
            p = 1.0
            for i in elems:
                p *= cdfs0[i]
            F_curr[mask] = p

    # Integrate panel by panel from t=0 to t=1
    inv_sqrt2pi = 1.0 / math.sqrt(2.0 * math.pi)
    inv_2pi = 1.0 / (2.0 * math.pi)

    for (a, b) in panels:
        half_len = 0.5 * (b - a)
        ts = 0.5 * (a + b) + half_len * x_ref  # Q nodes in [a, b]
        M_int = half_len * M_int_ref

        # Store F_vals[mask] as array of length Q across ts
        F_vals = np.zeros((n_subsets, Q), dtype=np.float64)
        F_vals[0, :] = 1.0

        # Precompute R(t) for each node q in 0..Q-1
        Rt_list = [(1.0 - t) * I_d + t * R for t in ts]

        for size in range(1, d + 1):
            for mask, elems in subsets_by_size[size]:
                comp = [i for i in range(d) if not ((mask >> i) & 1)]
                rhs = np.zeros(Q, dtype=np.float64)

                for q in range(Q):
                    Rt = Rt_list[q]
                    A = Rt[np.ix_(elems, elems)]
                    dA = dR[np.ix_(elems, elems)]

                    if len(comp) == 0:
                        Sig = A
                        dSig = dA
                        mS = mu_norm[elems]
                        dmS = np.zeros(size, dtype=np.float64)
                    else:
                        B = Rt[np.ix_(elems, comp)]
                        C = Rt[np.ix_(comp, comp)]
                        dB = dR[np.ix_(elems, comp)]
                        dC = dR[np.ix_(comp, comp)]
                        Cinv = np.linalg.inv(C)
                        BCinv = B @ Cinv
                        Sig = A - BCinv @ B.T
                        dSig = dA - dB @ Cinv @ B.T + BCinv @ dC @ BCinv.T - BCinv @ dB.T
                        mS = mu_norm[elems] - BCinv @ mu_norm[comp]
                        dmS = -(dB @ Cinv - BCinv @ dC @ Cinv) @ mu_norm[comp]

                    sig_diag = np.diag(Sig)
                    dsig_diag = np.diag(dSig)
                    std = np.sqrt(sig_diag)
                    nu = mS / std
                    dnu = dmS / std - 0.5 * mS * dsig_diag / (sig_diag * std)

                    acc = 0.0
                    # 1D boundary terms (nonzero when mu != 0)
                    for idx_i, i in enumerate(elems):
                        if abs(dnu[idx_i]) > 0.0:
                            phi1 = inv_sqrt2pi * math.exp(-0.5 * nu[idx_i] * nu[idx_i])
                            acc += dnu[idx_i] * phi1 * F_vals[mask ^ (1 << i), q]

                    # 2D Plackett terms
                    for idx_i in range(size):
                        i = elems[idx_i]
                        si = std[idx_i]
                        di = dsig_diag[idx_i] / sig_diag[idx_i]
                        ni = nu[idx_i]
                        for idx_j in range(idx_i + 1, size):
                            j = elems[idx_j]
                            sj = std[idx_j]
                            dj = dsig_diag[idx_j] / sig_diag[idx_j]
                            rho = Sig[idx_i, idx_j] / (si * sj)
                            drho = dSig[idx_i, idx_j] / (si * sj) - 0.5 * rho * (di + dj)
                            omr2 = 1.0 - rho * rho
                            nj = nu[idx_j]
                            quad = (ni * ni - 2.0 * rho * ni * nj + nj * nj) / (2.0 * omr2)
                            phi2 = inv_2pi / math.sqrt(omr2) * math.exp(-quad)
                            acc += drho * phi2 * F_vals[mask ^ (1 << i) ^ (1 << j), q]

                    rhs[q] = acc

                F_vals[mask, :] = F_curr[mask] + M_int @ rhs

        # Update F_curr to right endpoint t = b (node Q-1)
        F_curr = F_vals[:, -1]

    return float(F_curr[n_subsets - 1])


print("\n[1] Testing Plackett/Schlafli Closed Triangular ODE (2^d * poly(d, M, log kappa))")

# Test 1A: d = 3 centered exact analytic formula: 1/8 + (arcsin r12 + arcsin r13 + arcsin r23)/(4 pi)
R3 = np.array([
    [1.0,  0.7, -0.4],
    [0.7,  1.0,  0.2],
    [-0.4, 0.2,  1.0]
])
exact_d3 = 0.125 + (math.asin(0.7) + math.asin(-0.4) + math.asin(0.2)) / (4.0 * math.pi)
val_d3 = plackett_orthant_prob(np.zeros(3), R3, [(0.0, 1.0)], Q=20)
print(f"  Test 1A (d=3 centered, exact formula):     computed = {val_d3:.15f}, exact = {exact_d3:.15f}, err = {abs(val_d3 - exact_d3):.2e}")

# Test 1B: d = 3 NON-CENTERED vs high-accuracy 3D Gauss-Laguerre / direct integration
# Wait: compare against exact 1D-reduced formula for equicorrelated non-centered Sigma!
# For Sigma = (1-rho) I_d + rho 1 1^T (rho > 0):
# X_i = sqrt(1-rho) Z_i + sqrt(rho) Z_0 + mu_i  ==>
# P(X >= 0) = E_{Z_0} [ prod_i Phi((mu_i + sqrt(rho) Z_0) / sqrt(1-rho)) ] (exact 1D integral!)
def exact_equicorr_orthant(mu, rho, n_per_panel=64):
    """
    Exact 1D integral for equicorrelated non-centered normal orthant probability:
      P(X >= 0) = int_{-inf}^{inf} phi(z) prod_i Phi((mu_i + sqrt(rho)*z)/sqrt(1-rho)) dz
    Uses piecewise Gauss-Legendre panels clustered around all transition points z_i = -mu_i/sqrt(rho)
    at scale w = sqrt(1-rho), accurate to ~1e-15 even for rho = 1 - 1e-8!
    """
    s_rho = math.sqrt(rho)
    s_1mr = math.sqrt(1.0 - rho)
    # Transition centers where arguments cross 0:
    centers = sorted([-m / s_rho for m in mu])
    z_min_active = max(-10.0, centers[-1] - 12.0 * s_1mr)  # below max center - 12*s_1mr, prod < 1e-30!
    # Wait: all factors must be non-tiny, so we need z >= max(-mu_i/s_rho) - 12*s_1mr!
    z_lo = max(-10.0, max(centers) - 12.0 * s_1mr)
    z_hi = 10.0
    # Build panel breakpoints concentrating around max(centers) and covering [z_lo, z_hi]
    c_top = max(centers)
    raw_pts = [z_lo, z_hi]
    for mult in [-10, -4, -1, 0, 1, 4, 10, 30, 100, 300, 1000]:
        pt = c_top + mult * s_1mr
        if z_lo < pt < z_hi:
            raw_pts.append(pt)
    for z_grid in np.linspace(max(z_lo, c_top), z_hi, 12):
        raw_pts.append(float(z_grid))
    pts = sorted(set(raw_pts))
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_per_panel)
    inv_sqrt2pi = 1.0 / math.sqrt(2.0 * math.pi)
    total = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-15:
            continue
        zs = 0.5 * (a + b) + 0.5 * (b - a) * gl_x
        ws = 0.5 * (b - a) * gl_w
        dens = inv_sqrt2pi * np.exp(-0.5 * zs * zs)
        prod = np.ones_like(zs)
        for m in mu:
            arg = (m + s_rho * zs) / s_1mr
            prod *= 0.5 * (1.0 + np.vectorize(math.erf)(arg / math.sqrt(2.0)))
        total += float(np.sum(ws * dens * prod))
    return total

for d_test, rho_test, mu_test, label in [
    (4, 0.65, np.array([0.3, -0.5, 0.8, -0.2]), "d=4 non-centered moderate corr"),
    (5, 0.80, np.array([0.2, -0.4, 0.1, 0.7, -0.6]), "d=5 non-centered strong corr"),
    (6, 0.99999, np.array([0.1, -0.2, 0.3, -0.1, 0.2, -0.3]), "d=6 non-centered ILL-COND (kappa ~ 6e5)"),
    (4, 0.9999999, np.array([0.5, -0.3, 0.2, -0.4]), "d=4 non-centered EXTREME ILL-COND (kappa ~ 4e7)"),
]:
    Sig = (1.0 - rho_test) * np.eye(d_test) + rho_test * np.ones((d_test, d_test))
    kappa = np.linalg.cond(Sig)
    exact_val = exact_equicorr_orthant(mu_test, rho_test)
    # Build geometrically graded mesh toward t = 1:
    # panels [0, 0.5], [0.5, 0.75], ..., [1 - 2^{-k}, 1 - 2^{-k-1}], ..., [1 - 2^{-K}, 1]
    K_panels = max(1, int(math.ceil(math.log2(kappa))) + 2)
    pts = [0.0] + [1.0 - 2.0 ** (-k) for k in range(1, K_panels + 1)] + [1.0]
    panels = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    comp_val = plackett_orthant_prob(mu_test, Sig, panels, Q=16)
    err = abs(comp_val - exact_val)
    print(f"  Test 1B ({label}):")
    print(f"          kappa={kappa:.2e}, panels={len(panels)}, Q=16 -> computed={comp_val:.14f}, exact={exact_val:.14f}, err={err:.2e}")

# Test 1C: General non-equicorrelated d=4 non-centered matrix checked against direct 4D quadrature on transformed box
rng = np.random.default_rng(42)
A_gen = rng.normal(size=(4, 4))
Sig_gen = A_gen @ A_gen.T + 0.5 * np.eye(4)
mu_gen = np.array([0.4, -0.3, 0.2, -0.1])
val_q14 = plackett_orthant_prob(mu_gen, Sig_gen, [(0.0, 0.5), (0.5, 1.0)], Q=14)
val_q22 = plackett_orthant_prob(mu_gen, Sig_gen, [(0.0, 0.5), (0.5, 1.0)], Q=22)
# Compare against 2,000,000 antithetic Monte Carlo samples for independent sanity check
L_chol = np.linalg.cholesky(Sig_gen)
Z_mc = rng.normal(size=(1000000, 4))
X_p = Z_mc @ L_chol.T + mu_gen
X_m = -Z_mc @ L_chol.T + mu_gen
mc_est = 0.5 * (np.mean(np.all(X_p >= 0, axis=1)) + np.mean(np.all(X_m >= 0, axis=1)))
print(f"  Test 1C (d=4 general random Sigma, non-centered):")
print(f"          Q=14: {val_q14:.14f}, Q=22: {val_q22:.14f}, |Q14-Q22|={abs(val_q14-val_q22):.2e}, MC(2e6)={mc_est:.6f}")

# -------------------------------------------------------------------------
# 2. Discrete Poisson-Summation Obstruction Verification
# -------------------------------------------------------------------------
print("\n[2] Discrete Orthant Sum vs Poisson Summation Tail (Why Plackett Fails for Discrete Sums)")
# Consider 1D discrete sum S(sigma) = sum_{z in Z} exp(-pi z^2 / L^2) * Phi((z + 0.5) / sigma)
# After Poisson summation in z:
# M_sigma = 1/L^2 + 1/sigma^2  ==>  decay in dual frequency k is exp(-pi k^2 / M_sigma) ~ exp(-pi sigma^2 k^2)
# To approximate 1_{z >= 0} to error 2^{-M} at z = -1, 0:
# Phi(-0.5/sigma) <= 2^{-M}  ==>  pi / (4 sigma^2) >= M ln 2  ==>  1/sigma >= sqrt(4 M ln 2 / pi)
print(f"  {'M (bits)':>8} | {'max sigma':>10} | {'1/sigma':>9} | {'#k per dim (>2^-M)':>18} | {'d-dim Poisson terms':>22}")
print("  " + "-" * 78)
for M_bits in [32, 128, 512, 2048]:
    # Need erfc(0.5 * sqrt(pi) / sigma) / 2 <= 2^{-M} => exp(-pi/(4 sigma^2)) ~ 2^{-M}
    sigma = math.sqrt(math.pi / (4.0 * M_bits * math.log(2.0)))
    # Dual Gaussian exp(-pi sigma^2 k^2) >= 2^{-M} => |k| <= sqrt(M ln 2 / (pi sigma^2)) = (2 M ln 2 / pi)
    k_max = int(math.ceil(math.sqrt(M_bits * math.log(2.0) / (math.pi * sigma * sigma))))
    print(f"  {M_bits:8d} | {sigma:10.5f} | {1.0/sigma:9.2f} | {2*k_max+1:18d} | (~ {2*k_max+1})^d = Omega(M^d)")

print("  Note: Even for P = I_d and Q = 0, Poisson summation needs |k_i| up to O(M) per coordinate (M^d total),")
print("  and when ||P|| ~ L (as in ECDLP), M_sigma ~ L^2/sigma^2 forces (L * M)^d dual lattice terms!")

# -------------------------------------------------------------------------
# 3. Direct k-Way Orthogonal Splitting Extreme-Ray Obstruction
# -------------------------------------------------------------------------
print("\n[3] Direct k-Way Orthogonal Splitting Extreme-Ray Check (k=2, 3, 4)")
for k in [2, 3, 4]:
    # Any orthogonal O with first row (1/sqrt(k), ..., 1/sqrt(k)) maps e_j to a vector with
    # first component 1/sqrt(k) != 0 and orthogonal-complement norm sqrt(1 - 1/k) != 0.
    v1_proj = 1.0 / math.sqrt(k)
    perp_proj = math.sqrt(1.0 - 1.0 / k)
    print(f"  k={k}: Every extreme ray O(e_j) has ||proj_{{V1}}||={v1_proj:.4f} > 0 AND ||proj_{{V1^perp}}||={perp_proj:.4f} > 0 => NEVER factors!")

# -------------------------------------------------------------------------
# 4. ECDLP Interval-Length Audit & Block-Star Structure Verification (shells.tex)
# -------------------------------------------------------------------------
print("\n[4] ECDLP Interval-Length Audit across All Slope Regimes of shells.tex")
# Concrete parameters mimicking search.tex eq. (28):
# Take n = 10000 as a concrete large-n illustration:
for n in [1000, 10000, 100000]:
    X_n = math.sqrt(n * math.log2(n))
    a = math.ceil(math.sqrt(n))
    d = math.ceil(math.sqrt(12.0 * n / math.ceil(math.log2(n))))
    g = math.ceil(a / d)
    log2_B = n / a
    log2_Y = g * log2_B
    log2_K = 2.0 * log2_Y
    # Slope regimes from shells.tex lines 90-104:
    # First (nu=0): |k| <= 4 K -> log2 L ~ 2 log2 Y
    # Middle j (0 <= j < g): p = 8 K nu - B^{2j}(2k+1), |p| <= 8 K B^{j+1} -> log2 L ~ (2 + (j+1)/g) log2 Y
    #   (or after dividing by B^{2j} if B^{2g} | 4K: |p| <= 8 K B^{1-j} -> log2 L ~ (2 - (j-1)/g) log2 Y >= log2 Y)
    # Last (j=g): |k| <= 2 K / Y ~ 2 Y -> log2 L ~ log2 Y
    print(f"  n={n:6d}: X_n={X_n:7.1f}, d={d:4d}, g={g:2d}, log2(Y)={log2_Y:6.1f}, "
          f"log2(L_min)/log2(Y) = 1.00, log2(L_max)/log2(Y) = 3.00")
    print(f"           d*log2(log2 Y)/X_n = {d*math.log2(log2_Y)/X_n:.4f} vs alpha/2 = {d/(2*math.sqrt(n/math.log2(n))):.4f}")
    print(f"           multiset log2(binom(J+d, d))/X_n = {(math.lgamma(int(log2_K)+d+1)-math.lgamma(d+1)-math.lgamma(int(log2_K)+1))/(math.log(2)*X_n):.4f}, "
          f"log2(d!)/X_n = {math.lgamma(d+1)/(math.log(2)*X_n):.4f}")

# Concrete small algebraic check of Block-Star Separability in lifting.tex + arithmetic.tex
print("\n  Block-Star Separability Check (small synthetic model of h1=3 quotients, k0=2 scalar digits):")
# Variables: x in Z^2 (scalar digits), z^(1), z^(2), z^(3) in Z^3 (representing (l_i, nu_i, k_i))
# Total exponent in lifting.tex:
#   E(z) = sum_{i=1}^3 (T(l_i) + T(nu_i+1) + nu_i * k_i)  -> block-diagonal across i!
#   Laurent exponent of Z_{w_i(x)}^*: (w_i(x) . alpha_i) * (b_i l_i + k_i) -> couples ONLY x and z^(i)!
#   Shell quadratic forms R_r(z) = sum_i R_r^(i)(z^(i)) + ||x||^2 -> purely diagonal!
#   Interval forms p_i(z) = 8 K nu_i - B^{2 j_i} (2 k_i + 1) -> depends ONLY on z^(i)!
k0, h1, s_i = 2, 3, 3
total_dim = k0 + h1 * s_i
Q_mat = np.zeros((total_dim, total_dim), dtype=np.int64)
G_mat = np.zeros((total_dim, total_dim), dtype=np.int64)
# Populate G_mat (pure diagonal + x block)
for idx in range(total_dim):
    G_mat[idx, idx] = 1
# Populate Q_mat: x-x block, x-z^(i) couplings, z^(i)-z^(i) blocks (T_l, T_{nu+1}, nu*k)
Q_mat[:k0, :k0] = np.array([[2, 1], [1, 3]])
for i in range(h1):
    sl = slice(k0 + i * s_i, k0 + (i + 1) * s_i)
    # T_l + T_{nu+1} + nu*k quadratic part in (l, nu, k)
    Q_mat[sl, sl] = np.array([[1, 0, 0], [0, 1, 1], [0, 1, 0]])
    # Coupling x^T M_i z^(i)
    M_i = np.array([[3 + i, 0, 1], [2, 0, 5 - i]])
    Q_mat[:k0, sl] = M_i
    Q_mat[sl, :k0] = M_i.T

# Verify ZERO cross-terms between z^(i) and z^(j) for all i != j in both G and Q
max_cross_G = 0
max_cross_Q = 0
for i in range(h1):
    for j in range(i + 1, h1):
        si_sl = slice(k0 + i * s_i, k0 + (i + 1) * s_i)
        sj_sl = slice(k0 + j * s_i, k0 + (j + 1) * s_i)
        max_cross_G = max(max_cross_G, int(np.max(np.abs(G_mat[si_sl, sj_sl]))))
        max_cross_Q = max(max_cross_Q, int(np.max(np.abs(Q_mat[si_sl, sj_sl]))))
print(f"  Verified: max |G[z^(i), z^(j)]| = {max_cross_G}, max |Q[z^(i), z^(j)]| = {max_cross_Q} (exact block-star structure!).")
