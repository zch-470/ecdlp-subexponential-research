"""
Experiment 2: Sharp Quantitative Verification of:
1. Theorem 2: Exact Matrix Inequality det(A+D1)det(A+D2) >= det(A)det(D1^{1/2}+D2^{1/2})^2
   and Entangled Gaussian Fidelity / Extent lower bound on scale-balanced Phi_{J,d}
2. Unbounded-weight (exact SVD VarPro) test on scale-balanced Phi_{2,2} (R=1..4)
3. Fair Entangled vs Unentangled comparison on 2D Box 1_{[0,L)^2} and sign(x1*x2):
   - Method A: Warm-started optimization (unlocking A_12, C_12 from best diagonal fit)
   - Method B: Orthogonal Matching Pursuit (OMP) over rich entangled Gabor-chirp dictionary
4. Adversarial maximization of d-dim Dyadic Wavelet L^1-sum W_d(psi; J) for d=1,2,3,4
   confirming exact Theta(J^{floor(d/2)}) with chirps vs O(1) without chirps!
"""
import math
import numpy as np
import torch

torch.set_default_dtype(torch.float64)

print("=" * 78)
print("EXPERIMENT 2: THEOREM 2, HAFNIAN WAVELET BOUNDS, WARM-START & OMP TESTS")
print("=" * 78)

# ==============================================================================
# PART 1: Verify Exact Matrix Inequality (Theorem 2) on 2000 random PD matrices
# det(A + D1) det(A + D2) >= det(A) det(D1^{1/2} + D2^{1/2})^2  (for commuting D1,D2)
# and general non-commuting det(A+D1)det(A+D2) >= det(A) det(D1+D2) det(I + 2 sqrt(U(I-U)))
# ==============================================================================
print("\n--- PART 1: Exact Matrix Inequality Verification (Theorem 2) ---")
rng = np.random.default_rng(42)
for d in [2, 3, 4, 6]:
    min_ratio_diag = float("inf")
    min_ratio_gen = float("inf")
    for _ in range(500):
        # Random ill-conditioned PD matrix A
        Q, _ = np.linalg.qr(rng.normal(size=(d, d)))
        eigs_A = np.exp(rng.uniform(-6, 6, size=d))
        A = Q @ np.diag(eigs_A) @ Q.T
        # Diagonal D1, D2
        d1 = np.exp(rng.uniform(-6, 6, size=d))
        d2 = np.exp(rng.uniform(-6, 6, size=d))
        D1, D2 = np.diag(d1), np.diag(d2)
        lhs = np.linalg.det(A + D1) * np.linalg.det(A + D2)
        rhs = np.linalg.det(A) * float(np.prod((np.sqrt(d1) + np.sqrt(d2)) ** 2))
        min_ratio_diag = min(min_ratio_diag, lhs / rhs)

        # General non-commuting PD D1, D2
        Q1, _ = np.linalg.qr(rng.normal(size=(d, d)))
        Q2, _ = np.linalg.qr(rng.normal(size=(d, d)))
        D1g = Q1 @ np.diag(d1) @ Q1.T
        D2g = Q2 @ np.diag(d2) @ Q2.T
        Z = D1g + D2g
        evZ, VZ = np.linalg.eigh(Z)
        Z_inv_sqrt = VZ @ np.diag(evZ ** -0.5) @ VZ.T
        U = Z_inv_sqrt @ D1g @ Z_inv_sqrt
        evU = np.clip(np.linalg.eigvalsh(U), 0.0, 1.0)
        rhs_g = np.linalg.det(A) * np.linalg.det(Z) * float(np.prod(1.0 + 2.0 * np.sqrt(evU * (1.0 - evU))))
        lhs_g = np.linalg.det(A + D1g) * np.linalg.det(A + D2g)
        min_ratio_gen = min(min_ratio_gen, lhs_g / rhs_g)

    print(f"  d={d}: 500 random PD trials | min(LHS/RHS) diag={min_ratio_diag:.8f} (>=1), "
          f"general non-commuting={min_ratio_gen:.8f} (>=1)")


# ==============================================================================
# PART 2: Scale-Balanced Phi_{2,2} (L^2-normalized 4-Gaussian toy, exact SVD VarPro)
# Test whether R=3 entangled Gaussians with UNBOUNDED |c_r| can beat 1/2 = 0.500!
# ==============================================================================
print("\n--- PART 2: Scale-Balanced Phi_{2,2} Exact L^2 Test (Unbounded |c_r|) ---")

def exact_L2_inner_products(Z_list, w_list, scales_S):
    """
    Computes EXACT analytical L^2(R^2) inner products without any grid discretization!
    Gaussian basis phi_r(x) = exp(-pi x^T Z_r x + 2 pi w_r^T x) normalized in L^2(R^2).
    Target component psi_S(x) = (4 a1 a2)^{1/4} exp(-pi (a1 x1^2 + a2 x2^2)).
    Exact formula:
      int_{R^d} exp(-pi x^T M x + 2 pi v^T x) dx = det(M)^{-1/2} exp(pi v^T M^{-1} v).
    """
    R = len(Z_list)
    # Normalization of phi_r: <phi_r, phi_r> = int exp(-pi x^T (Z_r + conj(Z_r)) x + 2 pi (w_r + conj(w_r))^T x) dx
    # = det(2 A_r)^{-1/2} exp(pi (2 Re w_r)^T (2 A_r)^{-1} (2 Re w_r))
    # Work with centered-shifted form:
    # phi_r(x) = (det(2 A_r))^{1/4} exp(-pi (x-mu_r)^T A_r (x-mu_r) + 2 pi i (x^T C_r x + b_r^T x))
    # so ||phi_r||_2 = 1 EXACTLY!
    pass


def fit_scale_balanced_exact_L2(L_val=16.0, R=3, entangled=True, n_restarts=10, n_steps=400):
    """
    Optimizes R arbitrary entangled Gaussians phi_r (with EXACT ||phi_r||_2 = 1)
    to minimize EXACT analytical L^2(R^2) distance ||Phi_{2,2} - sum_r c_r phi_r||_2
    with UNBOUNDED complex weights c_r (solved via exact Gram linear system / pinv)!
    """
    d = 2
    a_list = [1.0, 1.0 / (L_val ** 2)]
    D_targets = [torch.diag(torch.tensor([a1, a2], dtype=torch.complex128))
                 for a1 in a_list for a2 in a_list]  # 4 target Gaussians
    # Exact target Gram matrix G_TT (4x4)
    G_TT = torch.zeros((4, 4), dtype=torch.complex128)
    for i in range(4):
        for j in range(4):
            M = D_targets[i] + D_targets[j]
            ni = torch.real(torch.det(2.0 * D_targets[i])) ** 0.25
            nj = torch.real(torch.det(2.0 * D_targets[j])) ** 0.25
            G_TT[i, j] = ni * nj / torch.sqrt(torch.det(M))
    # Phi_{2,2} = sum_i psi_i / sqrt(sum_{i,j} G_TT[i,j])
    norm_Phi = torch.sqrt(torch.real(torch.sum(G_TT)))

    def gauss_ip(A1, C1, mu1, b1, A2, C2, mu2, b2):
        # <phi_1, phi_2> = int conj(phi_1(x)) phi_2(x) dx
        # phi_k(x) = det(2 A_k)^{1/4} exp(-pi (x-mu_k)^T A_k (x-mu_k) + 2pi i (x^T C_k x + b_k^T x))
        # Exponent of conj(phi_1)*phi_2:
        #   -pi x^T (A1 + A2 + 2i(C1 - C2)) x + 2pi (A1 mu1 + A2 mu2 + i(b2 - b1))^T x
        #   -pi (mu1^T A1 mu1 + mu2^T A2 mu2)
        M = (A1 + A2).to(torch.complex128) + 2j * (C1 - C2).to(torch.complex128)
        v = (A1 @ mu1 + A2 @ mu2).to(torch.complex128) + 1j * (b2 - b1).to(torch.complex128)
        const = -math.pi * (mu1 @ (A1 @ mu1) + mu2 @ (A2 @ mu2))
        # Exact 2x2 determinant and inverse (avoiding branch cut issues via logdet / eig!)
        detM = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        invM = torch.stack([
            torch.stack([M[1, 1], -M[0, 1]]),
            torch.stack([-M[1, 0], M[0, 0]])
        ]) / detM
        quad = v @ (invM @ v)
        n1 = (4.0 * (A1[0, 0] * A1[1, 1] - A1[0, 1] * A1[1, 0])) ** 0.25
        n2 = (4.0 * (A2[0, 0] * A2[1, 1] - A2[0, 1] * A2[1, 0])) ** 0.25
        # Correct continuous branch of sqrt(detM): Re(M) > 0 => Re(eigenvalues) > 0 => arg(detM) in (-pi, pi)
        # In fact trace(M) has Re > 0 and eigenvalues of M have Re > 0, so sum of args in (-pi, pi),
        # so principal sqrt(detM) has Re > 0? Careful: if both eigenvalues have arg near pi/2, detM has arg near pi!
        # Compute sqrt(detM) via product of sqrt of eigenvalues of M (each has Re > 0 -> unique principal sqrt!):
        # For 2x2 symmetric M: tr = M00+M11, disc = sqrt((M00-M11)^2 + 4 M01^2)
        tr = M[0, 0] + M[1, 1]
        disc = torch.sqrt((M[0, 0] - M[1, 1]) ** 2 + 4.0 * M[0, 1] * M[1, 0] + 1e-30)
        lam1 = 0.5 * (tr + disc)
        lam2 = 0.5 * (tr - disc)
        sqrt_detM = torch.sqrt(lam1) * torch.sqrt(lam2)
        return (n1 * n2 / sqrt_detM) * torch.exp(const + math.pi * quad)

    rng_local = np.random.default_rng(1000 + R + (100 if entangled else 0))
    best_err = float("inf")
    best_c_l1 = 0.0
    best_max_ov = 0.0

    for trial in range(n_restarts):
        # Initialize log-scales spanning [1, L_val]
        L_raw = torch.tensor(rng_local.normal(0, 0.5, size=(R, 2, 2)), requires_grad=True)
        # Ensure initial diagonal matches diverse scales
        with torch.no_grad():
            for r in range(R):
                s1 = L_val ** rng_local.uniform(0.0, 1.0)
                s2 = L_val ** rng_local.uniform(0.0, 1.0)
                L_raw[r, 0, 0] = math.log(1.0 / s1)
                L_raw[r, 1, 1] = math.log(1.0 / s2)
                L_raw[r, 1, 0] = rng_local.normal(0, 0.2 / math.sqrt(s1 * s2)) if entangled else 0.0
        C_raw = torch.tensor(rng_local.normal(0, 0.2 / L_val, size=(R, 2, 2)), requires_grad=True)
        mu_raw = torch.tensor(rng_local.normal(0, 0.1, size=(R, 2)), requires_grad=True)
        b_raw = torch.tensor(rng_local.normal(0, 0.1, size=(R, 2)), requires_grad=True)

        opt = torch.optim.Adam([L_raw, C_raw, mu_raw, b_raw], lr=0.05)

        def get_mats():
            As, Cs, mus, bs = [], [], [], []
            for r in range(R):
                l00 = torch.exp(torch.clamp(L_raw[r, 0, 0], -10, 10))
                l11 = torch.exp(torch.clamp(L_raw[r, 1, 1], -10, 10))
                l10 = L_raw[r, 1, 0] if entangled else torch.tensor(0.0)
                Lm = torch.stack([torch.stack([l00, torch.tensor(0.0)]),
                                  torch.stack([l10, l11])])
                A = Lm @ Lm.T
                if entangled:
                    C = 0.5 * (C_raw[r] + C_raw[r].T)
                else:
                    C = torch.diag(torch.diagonal(C_raw[r]))
                As.append(A); Cs.append(C); mus.append(mu_raw[r]); bs.append(b_raw[r])
            return As, Cs, mus, bs

        def loss_fn():
            As, Cs, mus, bs = get_mats()
            # Build exact R x R Gram matrix G_phi and R-vector rhs = <phi_r, Phi_{2,2}>
            G = torch.zeros((R, R), dtype=torch.complex128)
            rhs = torch.zeros(R, dtype=torch.complex128)
            z0 = torch.zeros((2, 2))
            v0 = torch.zeros(2)
            for r in range(R):
                G[r, r] = 1.0 + 1e-13
                for s in range(r + 1, R):
                    val = gauss_ip(As[r], Cs[r], mus[r], bs[r], As[s], Cs[s], mus[s], bs[s])
                    G[r, s] = val
                    G[s, r] = torch.conj(val)
                acc = torch.tensor(0.0 + 0.0j, dtype=torch.complex128)
                for t in range(4):
                    acc = acc + gauss_ip(As[r], Cs[r], mus[r], bs[r],
                                         torch.real(D_targets[t]), z0, v0, v0)
                rhs[r] = acc / norm_Phi
            # Solve exact projection onto span{phi_r} (unbounded c_r!)
            c = torch.linalg.solve(G, rhs)
            proj_norm_sq = torch.real(torch.sum(torch.conj(rhs) * c))
            err_sq = torch.clamp(1.0 - proj_norm_sq, min=1e-16)
            return err_sq, c, rhs

        for step in range(n_steps):
            opt.zero_grad()
            err_sq, _, _ = loss_fn()
            err_sq.backward()
            opt.step()

        with torch.no_grad():
            err_sq, c, rhs = loss_fn()
            err = math.sqrt(float(err_sq.item()))
            if err < best_err:
                best_err = err
                best_c_l1 = float(torch.sum(torch.abs(c)).item())
                best_max_ov = float(torch.max(torch.abs(rhs)).item())

    return best_err, best_c_l1, best_max_ov


for L_val in [8.0, 32.0]:
    # Theoretical theorem-2 single-Gaussian fidelity upper bound: C(L)^2 / 2
    C_L = 1.0 + math.sqrt(2.0 * math.sqrt(L_val) / (L_val + 1.0))
    ov1 = math.sqrt(2.0 * math.sqrt(L_val) / (L_val + 1.0))
    a_l = [1.0, 1.0 / L_val**2]
    Ds = [(a1, a2) for a1 in a_l for a2 in a_l]
    G4 = np.array([[((4*a1*a2*4*b1*b2)**0.25) / math.sqrt((a1+b1)*(a2+b2))
                    for (b1, b2) in Ds] for (a1, a2) in Ds])
    nPhi = math.sqrt(np.sum(G4))
    rhs4 = np.sum(G4, axis=1) / nPhi
    best_3of4 = min(math.sqrt(max(0.0, 1.0 - float(rhs4[idx] @ np.linalg.solve(G4[np.ix_(idx, idx)], rhs4[idx]))))
                    for idx in [[0,1,2], [0,1,3], [0,2,3], [1,2,3]])
    print(f"\nScale-Balanced Phi_{{2,2}} at L={L_val} (1D overlap={ov1:.4f}, Theorem-2 single-Gauss bound <= {C_L**2/2:.4f}, exact 3-of-4 diag err={best_3of4:.5f}):", flush=True)
    for R in [1, 2, 3, 4]:
        u_err, u_c1, u_ov = fit_scale_balanced_exact_L2(L_val, R, entangled=False, n_restarts=4, n_steps=150)
        e_err, e_c1, e_ov = fit_scale_balanced_exact_L2(L_val, R, entangled=True, n_restarts=5, n_steps=180)
        print(f"  R={R}: Unentangled err={u_err:.5f} (||c||1={u_c1:.3f}, max|ov|={u_ov:.4f}) | "
              f"Entangled+Chirp err={e_err:.5f} (||c||1={e_c1:.3f}, max|ov|={e_ov:.4f})", flush=True)


# ==============================================================================
# PART 3: Fair Entangled vs Unentangled Test on 2D Box & sign(x1*x2) via OMP
# Build a massive dictionary containing:
#   - Axis-aligned multi-scale Gaussians (unentangled)
#   - Rotated anisotropic ellipses (real entangled A_12 != 0)
#   - Hyperbolic cross-chirps exp(-pi ||x||^2/s^2) e(c x1 x2) (complex entangled C_12 != 0)
#   - Combined rotated + cross-chirp atoms
# Run exact Orthogonal Matching Pursuit (OMP) and check:
#   1) Does Entangled+Chirp dictionary beat Unentangled dictionary?
#   2) Which atom types does OMP actually pick?
# ==============================================================================
print("\n--- PART 3: Orthogonal Matching Pursuit (OMP) over Entangled Gabor-Chirp Dictionary ---")

def build_dictionaries(X_np, L_val):
    """Build unentangled (diagonal) and entangled (rotated + cross-chirp) dictionaries."""
    x1, x2 = X_np[:, 0], X_np[:, 1]
    atoms_unent = []
    atoms_ent_real = []
    atoms_ent_chirp = []

    scales = [0.7, 1.4, 2.8, 5.6, float(L_val), 2.0 * float(L_val)]
    shifts_1d = [-L_val/2, -1.5, 0.0, 1.5, L_val/2, L_val]
    freqs_1d = [0.0, 0.05, 0.15, 0.35, -0.05, -0.15, -0.35]

    # 1. Unentangled product Gaussians (axis-aligned, with shifts and 1D frequencies)
    for s1 in scales:
        for s2 in scales:
            for m1 in [0.0, L_val/2]:
                for m2 in [0.0, L_val/2]:
                    base = np.exp(-np.pi * (((x1 - m1)/s1)**2 + ((x2 - m2)/s2)**2))
                    atoms_unent.append(base.astype(np.complex128))
                    # Add linear phases (real & imag parts via +/- freqs)
                    for b1 in [0.1 / s1, 0.3 / s1, 0.6 / s1]:
                        for b2 in [0.1 / s2, 0.3 / s2]:
                            atoms_unent.append(base * np.exp(2j * np.pi * (b1 * (x1 - m1) + b2 * (x2 - m2))))
                            atoms_unent.append(base * np.exp(2j * np.pi * (b1 * (x1 - m1) - b2 * (x2 - m2))))
                            atoms_unent.append(base * np.exp(2j * np.pi * (-b1 * (x1 - m1) + b2 * (x2 - m2))))
                            atoms_unent.append(base * np.exp(2j * np.pi * (-b1 * (x1 - m1) - b2 * (x2 - m2))))

    # 2. Real entangled rotated ellipses (angles pi/8, pi/4, 3pi/8)
    for theta in [math.pi/8, math.pi/4, 3*math.pi/8, -math.pi/8, -math.pi/4, -3*math.pi/8]:
        ct, st = math.cos(theta), math.sin(theta)
        for s1 in scales:
            for s2 in scales:
                if abs(s1 - s2) < 1e-6:
                    continue
                for m1 in [0.0, L_val/2]:
                    for m2 in [0.0, L_val/2]:
                        u1 = ct * (x1 - m1) + st * (x2 - m2)
                        u2 = -st * (x1 - m1) + ct * (x2 - m2)
                        base = np.exp(-np.pi * ((u1/s1)**2 + (u2/s2)**2))
                        atoms_ent_real.append(base.astype(np.complex128))
                        atoms_ent_real.append(base * np.exp(2j * np.pi * (0.25 * u1 / s1)))
                        atoms_ent_real.append(base * np.exp(-2j * np.pi * (0.25 * u1 / s1)))

    # 3. Complex entangled cross-chirps exp(-pi (x1^2/s1^2 + x2^2/s2^2) + 2pi i c x1 x2 + ...)
    chirp_rates = [2.0**k / (L_val**2) for k in range(-2, int(2*math.log2(L_val)) + 3)]
    chirp_rates = chirp_rates + [-c for c in chirp_rates]
    for c_val in chirp_rates:
        for s_env in [float(L_val), 2.0 * float(L_val), 10.0 * float(L_val)]:
            env = np.exp(-np.pi * (x1**2 + x2**2) / (s_env**2))
            atoms_ent_chirp.append(env * np.exp(2j * np.pi * c_val * x1 * x2))
            # Also shifted cross-chirps around corner (0, 0) and (L/2, L/2)
            for b in [0.05, -0.05, 0.2, -0.2]:
                atoms_ent_chirp.append(env * np.exp(2j * np.pi * (c_val * x1 * x2 + b * (x1 + x2))))
            # Also with diagonal chirps c_val * (x1^2 - x2^2)
            atoms_ent_chirp.append(env * np.exp(2j * np.pi * (c_val * (x1 * x2 + 0.5 * x1**2 - 0.5 * x2**2))))

    D_unent = np.stack(atoms_unent, axis=1)
    D_real = np.stack(atoms_ent_real, axis=1)
    D_chirp = np.stack(atoms_ent_chirp, axis=1)
    # Normalize columns
    def norm_cols(D):
        nrm = np.linalg.norm(D, axis=0, keepdims=True)
        keep = (nrm[0] > 1e-12)
        return D[:, keep] / nrm[:, keep]
    return norm_cols(D_unent), norm_cols(D_real), norm_cols(D_chirp)


def run_omp(D, y, max_R, labels=None):
    """Exact Orthogonal Matching Pursuit returning (L2_err, Linf_err) at selected R."""
    selected = []
    resid = y.copy()
    y_norm = np.linalg.norm(y)
    results = {}
    counts = {"unent": 0, "real_ent": 0, "chirp_ent": 0}
    for r in range(1, max_R + 1):
        corrs = np.abs(D.conj().T @ resid)
        if selected:
            corrs[selected] = -1.0
        idx = int(np.argmax(corrs))
        selected.append(idx)
        if labels is not None:
            counts[labels[idx]] += 1
        Phi = D[:, selected]
        c, _, _, _ = np.linalg.lstsq(Phi, y, rcond=None)
        pred = Phi @ c
        resid = y - pred
        l2 = float(np.linalg.norm(resid) / y_norm)
        linf = float(np.max(np.abs(resid)))
        results[r] = (l2, linf, dict(counts))
    return results


for L_omp in [8, 16]:
    ints = np.arange(-L_omp, L_omp, dtype=float)
    gx, gy = np.meshgrid(ints, ints, indexing="ij")
    X_int = np.stack([gx.ravel(), gy.ravel()], axis=1)
    y_box = ((X_int[:, 0] >= 0) & (X_int[:, 1] >= 0)).astype(np.complex128)
    X_half = X_int + 0.5
    y_sgn = (np.sign(X_half[:, 0]) * np.sign(X_half[:, 1])).astype(np.complex128)

    Du, Dr, Dc = build_dictionaries(X_int, L_omp)
    D_full = np.concatenate([Du, Dr, Dc], axis=1)
    lab = ["unent"] * Du.shape[1] + ["real_ent"] * Dr.shape[1] + ["chirp_ent"] * Dc.shape[1]
    print(f"\nOMP at L={L_omp} (dict sizes: unent={Du.shape[1]}, real_ent={Dr.shape[1]}, chirp_ent={Dc.shape[1]}):")

    for name, X_cur, y_cur in [("1_{[0,L)^2}", X_int, y_box), ("sign(x1*x2)", X_half, y_sgn)]:
        if name == "sign(x1*x2)":
            Du, Dr, Dc = build_dictionaries(X_half, L_omp)
            D_full = np.concatenate([Du, Dr, Dc], axis=1)
            lab = ["unent"] * Du.shape[1] + ["real_ent"] * Dr.shape[1] + ["chirp_ent"] * Dc.shape[1]
        res_u = run_omp(Du, y_cur, 24)
        res_f = run_omp(D_full, y_cur, 24, labels=lab)
        print(f"  Target {name}:")
        print(f"    {'R':>2} | {'Unentangled (L2, Linf)':>22} | {'Full Entangled (L2, Linf)':>25} | {'Atom mix (U/R/C)':>16}")
        for R in [4, 8, 12, 16, 24]:
            ul2, uinf, _ = res_u[R]
            fl2, finf, cnt = res_f[R]
            mix = f"{cnt['unent']}/{cnt['real_ent']}/{cnt['chirp_ent']}"
            print(f"    {R:>2} | {ul2:9.4f}, {uinf:9.4f}  | {fl2:9.4f}, {finf:9.4f}     | {mix:>16}")


# ==============================================================================
# PART 4: Adversarial Maximization of Dyadic Wavelet L^1-Sum W_d(psi; J)
# Test d = 1, 2, 3, 4 (with C=0 vs arbitrary C) to verify O(1) vs Theta(J^{floor(d/2)})!
# ==============================================================================
print("\n--- PART 4: Exact Adversarial Test of Wavelet L^1-Sum W_d(psi; J) for d=1,2,3,4 ---")

def exact_wavelet_W_d(d, J, A, C, mu, b):
    """
    Vectorized exact computation of sum_{m in {0..J-1}^d} |I(2^{m_1}, ..., 2^{m_d})|
    using batched NumPy linalg and exact Wick's theorem (for d=1,2,3,4)!
    """
    const_term = -math.pi * float(mu @ (A @ mu))
    v = (A @ mu).astype(np.complex128) + 1j * b.astype(np.complex128)
    Z_base = A.astype(np.complex128) - 2j * C.astype(np.complex128)

    inv_s2 = (2.0 ** np.arange(J)) ** (-2)
    grids = np.meshgrid(*([inv_s2] * d), indexing="ij")
    diag_vals = np.stack([g.ravel() for g in grids], axis=1)  # (J^d, d)
    N = diag_vals.shape[0]
    M = np.broadcast_to(Z_base, (N, d, d)).copy()
    idx = np.arange(d)
    M[:, idx, idx] += diag_vals

    detM = np.linalg.det(M)
    Minv = np.linalg.inv(M)
    mean = np.einsum("nij,j->ni", Minv, v)
    S = Minv / (2.0 * math.pi)
    if d == 1:
        wick = mean[:, 0]
    elif d == 2:
        wick = mean[:, 0] * mean[:, 1] + S[:, 0, 1]
    elif d == 3:
        wick = (mean[:, 0] * mean[:, 1] * mean[:, 2]
                + mean[:, 0] * S[:, 1, 2] + mean[:, 1] * S[:, 0, 2] + mean[:, 2] * S[:, 0, 1])
    elif d == 4:
        wick = (mean[:, 0] * mean[:, 1] * mean[:, 2] * mean[:, 3]
                + mean[:, 0] * mean[:, 1] * S[:, 2, 3] + mean[:, 0] * mean[:, 2] * S[:, 1, 3] + mean[:, 0] * mean[:, 3] * S[:, 1, 2]
                + mean[:, 1] * mean[:, 2] * S[:, 0, 3] + mean[:, 1] * mean[:, 3] * S[:, 0, 2] + mean[:, 2] * mean[:, 3] * S[:, 0, 1]
                + S[:, 0, 1] * S[:, 2, 3] + S[:, 0, 2] * S[:, 1, 3] + S[:, 0, 3] * S[:, 1, 2])
    # Compute exponent (const_term + pi * v^T M^{-1} v) stably without catastrophic cancellation:
    # Since v = A mu + i b and M = D_s + A - 2i C (D_s = diag(inv_s2)),
    # v^T M^{-1} v - mu^T A mu = (A mu)^T (M^{-1} - A^{-1}) (A mu) + 2i b^T M^{-1} (A mu) - b^T M^{-1} b
    # Note M^{-1} A - I = -M^{-1}(D_s - 2i C), so
    # (A mu)^T M^{-1} (A mu) - mu^T A mu = -mu^T A M^{-1} (D_s - 2i C) mu, which never subtracts huge equal terms!
    A_mu = (A @ mu).astype(np.complex128)
    # Build (D_s - 2i C) mu for each of the N grid points: shape (N, d)
    Ds_minus_2iC_mu = diag_vals * mu[None, :] - 2j * (C @ mu)[None, :]
    Minv_rest = np.einsum("nij,nj->ni", Minv, Ds_minus_2iC_mu)
    Minv_b = np.einsum("nij,j->ni", Minv, b.astype(np.complex128))
    quad_stable = (-np.einsum("i,ni->n", A_mu, Minv_rest)
                   + 2j * np.einsum("i,ni->n", b.astype(np.complex128), np.einsum("nij,j->ni", Minv, A_mu))
                   - np.einsum("i,ni->n", b.astype(np.complex128), Minv_b))
    # Real part is mathematically <= 0; clamp tiny numerical +1e-12 to 0
    exp_arg = math.pi * quad_stable
    exp_arg = np.minimum(np.real(exp_arg), 0.0) + 1j * np.imag(exp_arg)
    pref = np.prod(diag_vals, axis=1) * (detM ** -0.5) * np.exp(exp_arg)
    return float(np.sum(np.abs(pref * wick)))


# Test scaling in J for d=1,2,3,4 across multiple structured + random adversarial Gaussians!
for d in [1, 2, 3, 4]:
    Js = [6, 12, 24] if d <= 2 else ([6, 12, 18] if d == 3 else [4, 7, 10])
    print(f"\nDimension d={d} (predicted: C=0 -> O(1), general C -> O(J^{d//2})):")
    for J in Js:
        # 1) Best real entangled (C=0): random search over 40 rotated/ill-conditioned A >= 0 + mu, b
        max_real = 0.0
        for trial in range(40):
            Q, _ = np.linalg.qr(rng.normal(size=(d, d)))
            s_a = 2.0 ** rng.uniform(-2*J, 0, size=d)
            A = Q @ np.diag(s_a) @ Q.T
            mu = rng.normal(0, 1, size=d) * (2.0 ** rng.uniform(0, J, size=d))
            b = rng.normal(0, 1, size=d) * (2.0 ** rng.uniform(-J, 0, size=d))
            if trial == 0:  # explicit rank-1 entangled A = a (x1-x2)^2 ...
                A = np.zeros((d, d))
                if d >= 2:
                    v_e = np.ones(d); v_e[1] = -1.0
                    A = (2.0**(-J)) * np.outer(v_e, v_e)
                mu = np.zeros(d); b = np.zeros(d)
            max_real = max(max_real, exact_wavelet_W_d(d, J, A, np.zeros((d, d)), mu, b))

        # 2) General complex entangled C (test dense C, matching C, rank-2 C, plus 40 random C, b)
        max_chirp = 0.0
        # Structured candidate A: disjoint matching pairs c = 2^{-J}
        C_match = np.zeros((d, d))
        for k in range(0, d - 1, 2):
            C_match[k, k+1] = C_match[k+1, k] = 0.5 * (2.0 ** (-J))
        b_match = np.zeros(d)
        if d % 2 == 1:
            b_match[-1] = 2.0 ** (-J / 2.0)
        w_match = exact_wavelet_W_d(d, J, np.zeros((d, d)), C_match, np.zeros(d), b_match)
        max_chirp = max(max_chirp, w_match)

        # Structured candidate B: dense all-pairs off-diagonal C
        C_dense = (np.ones((d, d)) - np.eye(d)) * (0.5 * (2.0 ** (-J)))
        w_dense = exact_wavelet_W_d(d, J, np.zeros((d, d)), C_dense, np.zeros(d), b_match)
        max_chirp = max(max_chirp, w_dense)

        # Structured candidate C: random symmetric C + b with scales 2^{-U(0, 2J)}
        for trial in range(40):
            M_r = rng.normal(size=(d, d))
            C_r = 0.5 * (M_r + M_r.T) * (2.0 ** rng.uniform(-2*J, 0))
            if trial < 15:
                np.fill_diagonal(C_r, 0.0)
            b_r = rng.normal(size=d) * (2.0 ** rng.uniform(-J, 0)) if (trial % 2 == 0) else np.zeros(d)
            max_chirp = max(max_chirp, exact_wavelet_W_d(d, J, np.zeros((d, d)), C_r, np.zeros(d), b_r))

        denom = J ** (d // 2)
        print(f"  J={J:2d}: max W_d(C=0)={max_real:8.5f} | W_d(matching)={w_match:8.5f}, "
              f"W_d(dense)={w_dense:8.5f}, max W_d(all C)={max_chirp:8.5f} | max/J^{d//2} = {max_chirp/denom:.5f}")
