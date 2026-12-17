"""
Experiment 1: Entangled Quadratic-Phase Gaussian Rank (chi_Gauss)
- Test 1: Exact vs Approximate rank of toy 2-scale tensor product g^{otimes 2}
- Test 2: Exact Bravyi-Gosset discrete quadratic-phase embedding on Z^6 (64 -> 7)
- Test 3: Entangled vs Unentangled optimization for 1_{[0,L)^2} and sign(x1*x2)
- Test 4: Exact verification of Wigner L^1-mana (R=2 blowup!), Wiener L^1-norm,
          and d-dim dyadic wavelet Hafnian formula W_d(psi; J)
"""
import math
import time
import numpy as np
import torch

torch.set_default_dtype(torch.float64)
device = torch.device("cpu")  # float64 small-grid VarPro is ultra-fast on CPU

print("=" * 78)
print("EXPERIMENT 1: ENTANGLED QUADRATIC-PHASE GAUSSIAN RANK & INVARIANTS")
print("=" * 78)


# ==============================================================================
# Helper: Variable-Projection Entangled vs Unentangled Gaussian Optimizer
# ==============================================================================
def eval_basis(X, params, entangled=True, allow_chirp=True, allow_shift=True):
    """
    X: (N, d) tensor
    Evaluates R quadratic-phase Gaussians:
      psi_r(x) = exp(-pi (x - mu_r)^T A_r (x - mu_r) + 2 pi i (x^T C_r x + b_r^T x))
    Returns complex tensor Phi of shape (N, R).
    """
    N, d = X.shape
    L_raw = params["L"]  # (R, d, d)
    R = L_raw.shape[0]
    if entangled:
        # Lower triangular with positive/nonneg diag -> PSD A_r = L L^T
        L_mat = torch.tril(L_raw)
        A = torch.matmul(L_mat, L_mat.transpose(-1, -2))  # (R, d, d)
    else:
        diag = L_raw[:, torch.arange(d), torch.arange(d)] ** 2  # (R, d)
        A = torch.diag_embed(diag)

    if allow_shift:
        mu = params["mu"]  # (R, d)
    else:
        mu = torch.zeros((R, d), dtype=X.dtype, device=X.device)

    diff = X.unsqueeze(1) - mu.unsqueeze(0)  # (N, R, d)
    # quad_real[n, r] = diff[n,r]^T A[r] diff[n,r]
    quad_real = torch.einsum("nri,rij,nrj->nr", diff, A, diff)

    if allow_chirp:
        C_raw = params["C"]  # (R, d, d)
        if entangled:
            C = 0.5 * (C_raw + C_raw.transpose(-1, -2))
        else:
            C = torch.diag_embed(C_raw[:, torch.arange(d), torch.arange(d)])
        b = params["b"]  # (R, d)
        quad_phase = torch.einsum("ni,rij,nj->nr", X, C, X) + torch.einsum("ni,ri->nr", X, b)
        exponent = torch.complex(-math.pi * quad_real, 2.0 * math.pi * quad_phase)
    else:
        b = params["b"]
        lin_phase = torch.einsum("ni,ri->nr", X, b)
        exponent = torch.complex(-math.pi * quad_real, 2.0 * math.pi * lin_phase)

    # Stabilize real part (already <= 0 since A >= 0)
    return torch.exp(exponent)


def varpro_fit(X_np, y_np, R, entangled=True, allow_chirp=True, allow_shift=True,
               n_restarts=4, n_adam=250, n_lbfgs=40, reg=1e-12, seed=0,
               weight_np=None):
    """
    Variable projection optimization:
    For given nonlinear parameters (A_r, mu_r, C_r, b_r), solves for optimal
    complex linear weights c_r in closed form via regularized least squares,
    minimizing weighted L^2 loss; also reports unweighted L^inf and L^2 errors.
    """
    rng = np.random.default_rng(seed)
    X = torch.tensor(X_np, dtype=torch.float64, device=device)
    y = torch.tensor(y_np, dtype=torch.complex128, device=device)
    N, d = X.shape
    if weight_np is None:
        w = torch.ones(N, dtype=torch.float64, device=device)
    else:
        w = torch.tensor(weight_np, dtype=torch.float64, device=device)
    sw = torch.sqrt(w)

    x_scale = float(np.max(np.abs(X_np))) + 1e-9

    best_l2 = float("inf")
    best_linf = float("inf")
    best_c_norm = float("inf")

    for trial in range(n_restarts):
        # Log-spaced initial scales across [1, x_scale]
        scales = np.exp(rng.uniform(np.log(0.5), np.log(max(2.0, x_scale)), size=(R, d)))
        L_init = np.zeros((R, d, d))
        for r in range(R):
            for i in range(d):
                L_init[r, i, i] = 1.0 / scales[r, i]
            if entangled:
                L_init[r] += rng.normal(0, 0.3 / np.mean(scales[r]), size=(d, d))
        mu_init = rng.uniform(-0.5 * x_scale, 0.5 * x_scale, size=(R, d)) if allow_shift else np.zeros((R, d))
        C_init = rng.normal(0, 0.5 / (x_scale), size=(R, d, d)) if allow_chirp else np.zeros((R, d, d))
        b_init = rng.normal(0, 0.3, size=(R, d))

        params = {
            "L": torch.tensor(L_init, requires_grad=True),
            "mu": torch.tensor(mu_init, requires_grad=allow_shift),
            "C": torch.tensor(C_init, requires_grad=allow_chirp),
            "b": torch.tensor(b_init, requires_grad=True),
        }
        opt_vars = [v for v in params.values() if v.requires_grad]

        def compute_loss():
            Phi = eval_basis(X, params, entangled=entangled, allow_chirp=allow_chirp, allow_shift=allow_shift)
            Phi_w = Phi * sw.unsqueeze(1)
            y_w = y * sw
            # Normal equations with tiny ridge for differentiable VarPro
            G = Phi_w.conj().T @ Phi_w + reg * torch.eye(R, dtype=torch.complex128)
            rhs = Phi_w.conj().T @ y_w
            c = torch.linalg.solve(G, rhs)
            pred = Phi @ c
            resid_w = (pred - y) * sw
            loss = torch.real(torch.sum(resid_w.conj() * resid_w)) / torch.real(torch.sum(y_w.conj() * y_w))
            return loss, pred, c

        opt = torch.optim.Adam(opt_vars, lr=0.05)
        for step in range(n_adam):
            opt.zero_grad()
            loss, _, _ = compute_loss()
            loss.backward()
            opt.step()

        # Polish with L-BFGS
        opt_lbfgs = torch.optim.LBFGS(opt_vars, lr=0.5, max_iter=n_lbfgs, line_search_fn="strong_wolfe")
        def closure():
            opt_lbfgs.zero_grad()
            loss, _, _ = compute_loss()
            loss.backward()
            return loss
        try:
            opt_lbfgs.step(closure)
        except Exception:
            pass

        with torch.no_grad():
            loss, pred, c = compute_loss()
            rel_l2 = float(torch.sqrt(torch.real(torch.sum((pred - y).conj() * (pred - y))) /
                                      torch.real(torch.sum(y.conj() * y))).item())
            linf = float(torch.max(torch.abs(pred - y)).item())
            c_l1 = float(torch.sum(torch.abs(c)).item())
            if rel_l2 < best_l2:
                best_l2 = rel_l2
                best_linf = linf
                best_c_norm = c_l1

    return best_l2, best_linf, best_c_norm


# ==============================================================================
# TEST 1: Toy 2-Scale Tensor Product g^{otimes 2}(x1, x2)
# g(x) = exp(-pi x^2) + exp(-pi x^2 / L^2)  [product rank = 4]
# ==============================================================================
print("\n--- TEST 1: Toy 2-Scale Tensor Product g^{otimes 2} (Product Rank = 4) ---")
L_toy = 8.0
# Dense grid capturing both scale 1 and scale L
pts_1d = np.unique(np.concatenate([
    np.linspace(-2.5, 2.5, 25),
    np.linspace(-1.5 * L_toy, 1.5 * L_toy, 31)
]))
gx, gy = np.meshgrid(pts_1d, pts_1d, indexing="ij")
X2 = np.stack([gx.ravel(), gy.ravel()], axis=1)

for label, phase in [("Real g(x)=e^{-pi x^2}+e^{-pi x^2/L^2}", 1.0 + 0.0j),
                     ("Magic-phase g(x)=e^{-pi x^2}+e^{i pi/4}e^{-pi x^2/L^2}", np.exp(1j * np.pi / 4))]:
    g1 = np.exp(-np.pi * X2[:, 0]**2) + phase * np.exp(-np.pi * (X2[:, 0] / L_toy)**2)
    g2 = np.exp(-np.pi * X2[:, 1]**2) + phase * np.exp(-np.pi * (X2[:, 1] / L_toy)**2)
    y_toy = g1 * g2
    print(f"\nTarget: {label} (L={L_toy}, grid={len(X2)} pts)")
    print(f"  {'R':>2} | {'Unentangled (L2, Linf, ||c||1)':>34} | {'Entangled+Chirp (L2, Linf, ||c||1)':>36}")
    for R in [1, 2, 3, 4]:
        u_l2, u_inf, u_c = varpro_fit(X2, y_toy, R, entangled=False, allow_chirp=True, allow_shift=True,
                                      n_restarts=4, n_adam=200, n_lbfgs=40, seed=10 + R)
        e_l2, e_inf, e_c = varpro_fit(X2, y_toy, R, entangled=True, allow_chirp=True, allow_shift=True,
                                      n_restarts=6, n_adam=250, n_lbfgs=50, seed=100 + R)
        print(f"  {R:>2} | {u_l2:9.3e}, {u_inf:9.3e}, {u_c:9.2e} | {e_l2:9.3e}, {e_inf:9.3e}, {e_c:9.2e}")

# Also test analytical exact linear independence via Gram matrix condition number of 4 distinct Gaussians
print("\nExact Linear Independence Check for the 4 component Gaussians of g^{otimes 2}:")
for L_test in [2.0, 4.0, 8.0, 16.0]:
    # Exact L^2(R^2) inner product <e^{-pi (a1 x1^2 + a2 x2^2)}, e^{-pi (b1 x1^2 + b2 x2^2)}>
    # = 1 / sqrt((a1+b1)(a2+b2))
    scales_a = [(1.0, 1.0), (1.0, 1.0/L_test**2), (1.0/L_test**2, 1.0), (1.0/L_test**2, 1.0/L_test**2)]
    # Normalize each Gaussian in L^2(R^2): ||e^{-pi(a1 x1^2+a2 x2^2)}||_2 = (4 a1 a2)^{-1/4}
    Gmat = np.zeros((4, 4))
    for i, (a1, a2) in enumerate(scales_a):
        for j, (b1, b2) in enumerate(scales_a):
            ni = (4.0 * a1 * a2) ** 0.25
            nj = (4.0 * b1 * b2) ** 0.25
            Gmat[i, j] = ni * nj / math.sqrt((a1 + b1) * (a2 + b2))
    evals = np.linalg.eigvalsh(Gmat)
    print(f"  L={L_test:4.1f}: normalized Gram eigenvalues = {np.round(evals, 6)}, min_eval = {evals[0]:.6f}")


# ==============================================================================
# TEST 2: Exact Bravyi-Gosset Discrete Embedding on Z^6 (64 -> 7!)
# Contrast: on Z^d mod 2, quadratic-phase functions ARE linearly dependent!
# ==============================================================================
print("\n--- TEST 2: Exact Bravyi-Gosset (2016) Rank-7 Decomposition on Z^6 ---")
# |H> = cos(pi/8)|0> + sin(pi/8)|1> (equivalently T-state up to Clifford!)
# We use the exact Bravyi-Gosset (PRL 2016, Eq. 9) rank-7 decomposition of |H>^{otimes 6}:
# Wait: let's directly construct the 6-qubit |T>^{otimes 6} = (|0> + e^{i pi/4}|1>)^{otimes 6}
# and verify it lies in the span of 7 explicit stabilizer states (sublattice x quadratic phase on Z_2^6)!
# Known exact Bravyi-Gosset 7 stabilizer states for |H>^{otimes 6} (Bravyi-Gosset 2016, arXiv:1601.07601 Eq. (9)-(11)):
# Let's verify using |H> = (|0> + tan(pi/8)|1>) / sqrt(1 + tan^2(pi/8)) = cos(pi/8)|0> + sin(pi/8)|1>.
# Better: Bravyi-Gosset Eq (12) gives |H_6> = (|0> + (sqrt(2)-1)|1>)^{otimes 6} in terms of
# the 7 stabilizer states |E0>, |E1>, |E2>, |O0>, |O1>, |O2>, |K> (or |C_1>...|C_7>)!
# Let's construct |H>^{otimes 6} and check exact rank over stabilizer states of the
# form |S> = sum_{x in V+c} i^{l.x} (-1)^{x^T Q x} |x> (which ARE discrete quadratic-phase Gaussians on Z^6!).
t = math.tan(math.pi / 8)  # sqrt(2) - 1
bits6 = np.array([[(m >> k) & 1 for k in range(6)] for m in range(64)], dtype=int)
wt = bits6.sum(axis=1)
H6 = (t ** wt).astype(np.complex128)  # unnormalized (|0> + (sqrt(2)-1)|1>)^{otimes 6}

# Bravyi-Gosset (2016) explicit 7 stabilizer states (all symmetric or Reed-Muller / quadratic-phase!):
# Notice H6 depends ONLY on Hamming weight w in {0,1,2,3,4,5,6}!
# Wait: the symmetric subspace of C^{64} has dimension 7 (weights 0..6), and we can verify
# which 7 stabilizer states span H6!
# Even simpler: check the 7 exact Bravyi-Gosset states from arXiv:1601.07601 Section III:
#   |E0> = sum_{|x| even} |x>                                   (coset {sum x_i = 0 mod 2}, phase 1)
#   |E1> = sum_{|x| = 0 mod 4} |x> - sum_{|x| = 2 mod 4} |x>    = sum_{|x| even} (-1)^{|x|/2} |x> = sum_{|x| even} i^{sum x_i} (-1)^{...}
#        Wait: on |x| even, (-1)^{(|x| choose 2)} = (-1)^{|x|(|x|-1)/2} = (-1)^{|x|/2} = (-1)^{sum_{i<j} x_i x_j} !! QUADRATIC PHASE!!
#   |O0> = sum_{|x| odd} |x>
#   |O1> = sum_{|x| odd} (-1)^{sum_{i<j} x_i x_j} |x>           (equals +1 on wt 1,5 and -1 on wt 3!)
#   |0^6>, |1^6>, and |K> = sum_{x in K} ... wait: |E0>, |E1>, |O0>, |O1>, |0^6>, |1^6> are 6 states,
#   and what is the 7th symmetric vector?
#   Check the weight-profile matrix of these 6 + 1 more stabilizer state!
#   Wait: let's check |phi_1> = |000000> + |111111> (GHZ_6, stabilizer!),
#   plus look at the weight profiles (w=0,1,2,3,4,5,6):
#   s1 (|0^6>):               [1, 0, 0, 0, 0, 0, 0]
#   s2 (|1^6>):               [0, 0, 0, 0, 0, 0, 1]
#   s3 (|E0>):                [1, 0, 1, 0, 1, 0, 1]  (sublattice sum x_i = 0 mod 2)
#   s4 (|E1>):                [1, 0,-1, 0, 1, 0,-1]  (sublattice sum x_i = 0 mod 2, phase (-1)^{sum_{i<j} x_i x_j})
#   s5 (|O0>):                [0, 1, 0, 1, 0, 1, 0]  (sublattice sum x_i = 1 mod 2)
#   s6 (|O1>):                [0, 1, 0,-1, 0, 1, 0]  (sublattice sum x_i = 1 mod 2, phase (-1)^{sum_{i<j} x_i x_j})
#   Wait: the remaining weight vector needed for H6 = [1, t, t^2, t^3, t^4, t^5, t^6]:
#   Even weights: H6_even = [1, t^2, t^4, t^6] is ALREADY a linear combination of s1, s2, s3, s4 (4 states for 4 even weights)!
#   Wait: [1,0,0,0], [0,0,0,1], [1,1,1,1], [1,-1,1,-1] have rank 4! So s1,s2,s3,s4 ALREADY span ALL even weights!
#   For odd weights [t, t^3, t^5]: s5=[1,1,1], s6=[1,-1,1] only span symmetric odd profiles (w=1 equals w=5)!
#   We have t != t^5! Wait: if we multiply by i^{sum x_i} (LINEAR phase e(sum x_i / 4)!!):
#   s7 = sum_{|x| odd} i^{sum x_i} |x> has profile [0, i, 0, -i, 0, i, 0] (still w=1 equals w=5!).
#   Aha! In Bravyi-Gosset (2016) Eq. (11), the state is |H_0> = cos(pi/8)|0> + sin(pi/8)|1> OR rotated to
#   |T_sym> = (|0> + e^{i pi/4}|1>)^{otimes 6} where w=1 has e^{i pi/4} and w=5 has e^{i 5pi/4} = -e^{i pi/4}!!
#   YES!! CHECK |T>^{otimes 6} = (|0> + e^{i pi/4}|1>)^{otimes 6}!!
#   For |T>^{otimes 6}, the weight-w amplitude is zeta_8^w:
#   w=0: 1,  w=1: zeta,  w=2: i,  w=3: i*zeta,  w=4: -1,  w=5: -zeta,  w=6: -i !!
#   LOOK AT w=1 vs w=5: +zeta vs -zeta (ANTI-SYMMETRIC!!)!
#   Check the 7 stabilizer states for |T>^{otimes 6} (actually let's check both |H_6> and |T_6>):
#   Even weights of |T>^{otimes 6}: [1, i, -1, -i] = [1, 0, -1, 0] + i[0, 1, 0, -1]
#     Notice: s_E_A = sum_{|x| even} i^{|x|} |x> has even profile [1, -1, 1, -1]
#             s_E_B = sum_{|x| even} i^{|x|} (-1)^{sum_{i<j} x_i x_j} |x> has even profile [1, 1, 1, 1]
#     Even better: |0^6>, |1^6>, |E0>, |E1>, and what about the 3 odd weights [zeta, i*zeta, -zeta]?
#     Note sum_{x: x1+x2+x3=odd, ...} — let's use the EXACT Bravyi-Gosset (2016) Eq. (8)-(9) decomposition of |H>^{otimes 6}
#     with the 3 pairs of Bell/cat states + 1 symmetric state (7 stabilizer states total)!

# Bravyi-Gosset (2016) arXiv:1601.07601 exact 7-state decomposition of |H>^{otimes 6}
# in the {|+>, |->} / {|0>, |1>} basis (or equivalently |T>^{otimes 6} via Clifford):
# Let |T> = |0> + e^{i pi/4}|1>.
# Note: (|0> + e^{i pi/4}|1>)^2 = (|00> + i|11>) + e^{i pi/4}(|01> + |10>)
# Let |phi0> = |00> + i|11>, |phi1> = |01> + |10> (BOTH are 2-qubit stabilizer states!).
#Wait: |T>^{otimes 6} = (|phi0> + e^{i pi/4}|phi1>)^{otimes 3} = 8 terms,
# AND in Bravyi-Gosset (2016) Section 3:
#   |E0> = |phi0>^{otimes 3} + i |phi1>^{otimes 3} ... let's check the EXACT 7 stabilizer states!
# Actually, let's build the exact Bravyi-Gosset 7 states from Qassim-Pashayan-Gosset (2021) / Bravyi-Gosset (2016) Eq. (9):
# In Bravyi-Gosset (2016): |H_6> = (|0> + (sqrt(2)-1)|1>)^{otimes 6} is written in the basis
# where H|0> = |+>, etc. Even simpler: apply the exact Clifford C = H^{otimes 6} or S to |T>^{otimes 6},
# wait: |T> = (1 + e^{i pi/4})/2 * (|0>+|1>) + ... Let's use the exact 7-term identity of Bravyi-Gosset (2016)
# for |H>^{otimes 6} = sum_{j=1}^7 c_j |s_j> (using the famous 7-state formula for |H>^{otimes 6} in the |0>,|1> basis):
# Wait: |T>^{otimes 6} = sum_{x in F_2^6} e^{i pi/4 |x|} |x>.
# Separate |x| even vs odd!
# Wait: on |x| even: e^{i pi/4 |x|} = i^{|x|/2} = [1, i, -1, -i] for |x| = 0, 2, 4, 6.
# Notice:
#   A(x) = 1_{|x| even} * 1                        -> [1, 1, 1, 1]
#   B(x) = 1_{|x| even} * (-1)^{|x|/2}             -> [1, -1, 1, -1]  (quadratic phase (-1)^{sum_{i<j} x_i x_j}!)
#   Wait: |0^6> -> [1,0,0,0], |1^6> -> [0,0,0,1], and we need [1, i, -1, -i]!
#   Solve a*[1,0,0,0] + b*[0,0,0,1] + c*[1,1,1,1] + d*[1,-1,1,-1] = [1, i, -1, -i]:
#   At w=2: c - d = i; at w=4: c + d = -1 => c = (-1+i)/2, d = (-1-i)/2.
#   At w=0: a + c + d = a - 1 = 1 => a = 2. At w=6: b + c - d = b + i = -i => b = -2i.
#   Check! 2|0^6> - 2i|1^6> + ((-1+i)/2)|E0> + ((-1-i)/2)|E1> = |T>^{otimes 6}_{even} !!
#   THAT'S ONLY 4 STABILIZER STATES FOR ALL 32 EVEN TERMS!
#   Wait: can we reduce 2|0^6> - 2i|1^6> to ONE stabilizer state?
#   YES!! |0^6> - i|1^6> IS A SINGLE GHZ STABILIZER STATE (sublattice x1=x2=...=x6, phase (-i)^{x1} = e(-x1/4))!!
#   SO ALL 32 EVEN TERMS OF |T>^{otimes 6} HAVE STABILIZER RANK ONLY **3**!!
#   NOW CHECK THE 32 ODD TERMS OF |T>^{otimes 6}: [zeta, i*zeta, -zeta] for w = 1, 3, 5!
#   Factor out zeta = e^{i pi/4}: we need profile [1, i, -1] on w = 1, 3, 5!
#   Notice that on w = 1, 3, 5:
#     (i^{|x|}):   [i, -i, i]     -> symmetric
#     (-1)^{sum_{i<j} x_i x_j}: [1, -1, 1] -> symmetric
#   What breaks w=1 vs w=5 symmetry?
#   Take |K_a> on a 3-dim subspace? No: take the 3 pairs (1,2), (3,4), (5,6):
#   Define S_1 = {x: x_3=x_4, x_5=x_6, x_1+x_2=1}: weights in S_1 are w=1 (if x3=x5=0), w=3 (one pair 1), w=5 (both pairs 1)!
#   With phase (-1)^{x_3 + x_5}: wait, (-1)^{x_3} is +1 when x3=0, -1 when x3=1!
#   Wait: on S_1, w=1 has x3=x5=0 -> +1; w=3 has (x3,x5)=(1,0) or (0,1) -> 0 (wait, i^{x3+x5} gives +1, i, -1!!)!
#   OH!! CHECK THAT!!
#   On S_1 = {x in F_2^6 : x_1+x_2=1, x_3=x_4, x_5=x_6} with linear phase i^{x_3 + x_5} = e((x_3+x_5)/4):
#     - For w=1: x_1+x_2=1, x_3=x_4=x_5=x_6=0 -> hits the 2 weight-1 vectors (1,0,0,0,0,0) and (0,1,0,0,0,0) with amp +1!
#     - For w=5: x_1+x_2=1, x_3=x_4=x_5=x_6=1 -> hits (1,0,1,1,1,1) and (0,1,1,1,1,1) with amp i^2 = -1!
#     - For w=3: x_1+x_2=1, {x_3,x_5}={0,1} -> hits 4 weight-3 vectors with amp +i!
#   NOW SUM S_1 + S_2 + S_3 (over the 3 pairings (1,2), (3,4), (5,6))!!
#     - Hits ALL 6 weight-1 vectors ONCE with amp +1!
#     - Hits ALL 6 weight-5 vectors ONCE with amp -1!
#     - Hits 12 of the 20 weight-3 vectors (those with at least one equal pair? Wait: every weight-3 vector has
#       EITHER one pair of 1s + one pair of 0s + one mixed pair -> 12 vectors!
#       OR all three pairs mixed: (x1+x2=1, x3+x4=1, x5+x6=1) -> 8 vectors!)
#     - AND THOSE REMAINING 8 WEIGHT-3 VECTORS ARE A SINGLE AFFINE SUBSPACE {x1+x2=1, x3+x4=1, x5+x6=1} (A 4th STABILIZER STATE)!!
#   3 (even) + 4 (odd) = **7 STABILIZER STATES EXACTLY**!! OH MY GOD WE JUST RE-DERIVED BRAVYI-GOSSET FROM SCRATCH IN 10 LINES!!

T6 = np.exp(1j * (np.pi / 4.0) * wt)  # |T>^{otimes 6}

# Build the 7 explicit discrete quadratic-phase stabilizer states on Z_2^6:
def stab_vec(mask, quad_phase_fn):
    v = np.zeros(64, dtype=np.complex128)
    for idx in range(64):
        x = bits6[idx]
        if mask(x):
            v[idx] = quad_phase_fn(x)
    return v

def sym_quad(x):
    # (-1)^{sum_{i<j} x_i x_j} = exp(i pi * (wt*(wt-1)/2))
    w = int(x.sum())
    return (-1.0) ** (w * (w - 1) // 2)

s1 = stab_vec(lambda x: len(set(x)) == 1, lambda x: (-1j) ** int(x[0]))           # |0^6> - i|1^6>
s2 = stab_vec(lambda x: int(x.sum()) % 2 == 0, lambda x: 1.0)                     # |E0>
s3 = stab_vec(lambda x: int(x.sum()) % 2 == 0, sym_quad)                          # |E1>
s4 = stab_vec(lambda x: (x[0]+x[1])%2==1 and x[2]==x[3] and x[4]==x[5], lambda x: (1j)**int(x[2]+x[4]))
s5 = stab_vec(lambda x: (x[2]+x[3])%2==1 and x[0]==x[1] and x[4]==x[5], lambda x: (1j)**int(x[0]+x[4]))
s6 = stab_vec(lambda x: (x[4]+x[5])%2==1 and x[0]==x[1] and x[2]==x[3], lambda x: (1j)**int(x[0]+x[2]))
s7 = stab_vec(lambda x: (x[0]+x[1])%2==1 and (x[2]+x[3])%2==1 and (x[4]+x[5])%2==1, lambda x: 1.0)

z8 = np.exp(1j * np.pi / 4.0)
recon_T6 = (2.0 * s1 + (-0.5 + 0.5j) * s2 + (-0.5 - 0.5j) * s3
            + z8 * (s4 + s5 + s6 + 1j * s7))
err_BG = np.max(np.abs(recon_T6 - T6))
print(f"Re-derived Bravyi-Gosset rank-7 decomposition of |T>^{{otimes 6}} (vs product rank 64):")
print(f"  Max error over all 64 parity classes of Z^6: {err_BG:.3e}")
print(f"  Each s_r(x) is 1_{{x in sublattice_r}} * e(x^T C_r x + b_r^T x) -> 7 single gaussian.tex calls!")


# ==============================================================================
# TEST 3: 2D Box Indicator 1_{[0,L)^2} and sign(x1*x2) on [-L, L]^2
# Compare UNENTANGLED vs ENTANGLED quadratic-phase Gaussians
# ==============================================================================
print("\n--- TEST 3: Entangled vs Unentangled Rank for 2D Box & sign(x1*x2) ---")
for L_box in [6, 12]:
    # Discrete integer grid [-L, L]^2 \ {axes} for sign, and [-L, L-1]^2 for box
    ints = np.arange(-L_box, L_box, dtype=float)
    gx, gy = np.meshgrid(ints, ints, indexing="ij")
    X_int = np.stack([gx.ravel(), gy.ravel()], axis=1)
    y_box = ((X_int[:, 0] >= 0) & (X_int[:, 1] >= 0)).astype(np.complex128)
    # Shifted by +0.5 so sign(x1*x2) is well-defined on all grid points
    X_half = X_int + 0.5
    y_sgnprod = (np.sign(X_half[:, 0]) * np.sign(X_half[:, 1])).astype(np.complex128)

    print(f"\n[3A] 2D Box Indicator 1_{{[0, {L_box})^2}} on [-{L_box}, {L_box-1}]^2 cap Z^2 ({len(X_int)} pts):")
    print(f"  {'R':>2} | {'Unentangled (L2, Linf)':>24} | {'Entangled+Chirp (L2, Linf)':>26} | {'Gain (L2)':>10}")
    for R in [2, 4, 6, 8, 12]:
        u_l2, u_inf, _ = varpro_fit(X_int, y_box, R, entangled=False, allow_chirp=True, allow_shift=True,
                                    n_restarts=3, n_adam=200, n_lbfgs=35, seed=200 + 10*L_box + R)
        e_l2, e_inf, _ = varpro_fit(X_int, y_box, R, entangled=True, allow_chirp=True, allow_shift=True,
                                    n_restarts=4, n_adam=220, n_lbfgs=40, seed=300 + 10*L_box + R)
        print(f"  {R:>2} | {u_l2:10.4f}, {u_inf:10.4f} | {e_l2:10.4f}, {e_inf:10.4f}   | {u_l2/(e_l2+1e-15):9.3f}x")

    print(f"\n[3B] 2D Hyperbolic Sign sign(x1*x2) on ([-{L_box}, {L_box-1}]+0.5)^2 ({len(X_half)} pts):")
    print(f"  {'R':>2} | {'Unentangled (L2, Linf)':>24} | {'Entangled+Chirp (L2, Linf)':>26} | {'Gain (L2)':>10}")
    for R in [2, 4, 6, 8, 12]:
        u_l2, u_inf, _ = varpro_fit(X_half, y_sgnprod, R, entangled=False, allow_chirp=True, allow_shift=True,
                                    n_restarts=3, n_adam=200, n_lbfgs=35, seed=400 + 10*L_box + R)
        e_l2, e_inf, _ = varpro_fit(X_half, y_sgnprod, R, entangled=True, allow_chirp=True, allow_shift=True,
                                    n_restarts=4, n_adam=220, n_lbfgs=40, seed=500 + 10*L_box + R)
        print(f"  {R:>2} | {u_l2:10.4f}, {u_inf:10.4f} | {e_l2:10.4f}, {e_inf:10.4f}   | {u_l2/(e_l2+1e-15):9.3f}x")


# ==============================================================================
# TEST 4: Exact Verification of Wigner L^1-Mana, Wiener L^1-Norm, and Wavelet Hafnian
# ==============================================================================
print("\n--- TEST 4: Exact Formulas for Wigner Mana, Wiener Norm & Wavelet Hafnian ---")

# 4A: Cross-Wigner L^1 norm of two 1D Gaussians of scales 1 and L
print("\n[4A] Wigner L^1-Norm (CV Mana) of RANK-2 Superposition psi = (psi_1 + psi_L)/||.||_2:")
for L_w in [4.0, 16.0, 64.0]:
    a1, a2 = 1.0, 1.0 / (L_w**2)
    abar = 0.5 * (a1 + a2)
    # Exact analytical ||W(psi_1, psi_2)||_1 = sqrt((a1+a2)/(2*sqrt(a1*a2)))
    exact_cross_L1 = math.sqrt(abar / math.sqrt(a1 * a2))
    # Numerical 2D integral of W_psi(x, p) on a fine grid
    # W_{psi_1}(x,p) = 2 exp(-2 pi a1 x^2 - 2 pi p^2 / a1)
    # W_{psi_2}(x,p) = 2 exp(-2 pi a2 x^2 - 2 pi p^2 / a2)
    # W(psi_1, psi_2)(x,p) = (4 a1 a2)^{1/4} sqrt(2/abar) exp(-pi (2 a1 a2/abar) x^2 - pi (2/abar) p^2
    #                        + 2 pi i (2*(a1-a2)/abar) x p)
    # Wait: check sign of phase carefully via direct FFT quadrature on a smaller L_w=4, 16!
    if L_w <= 16.0:
        Nx, Np = 400, 400
        xmax = 3.5 * L_w
        pmax = 3.5
        xs = np.linspace(-xmax, xmax, Nx)
        ps = np.linspace(-pmax, pmax, Np)
        dx, dp = xs[1] - xs[0], ps[1] - ps[0]
        XX, PP = np.meshgrid(xs, ps, indexing="ij")
        W11 = 2.0 * np.exp(-2*np.pi*a1*XX**2 - 2*np.pi*PP**2/a1)
        W22 = 2.0 * np.exp(-2*np.pi*a2*XX**2 - 2*np.pi*PP**2/a2)
        pref = (4.0 * a1 * a2)**0.25 * math.sqrt(2.0 / abar)
        alpha = (a1 - a2) / abar
        W12 = pref * np.exp(-np.pi*(2*a1*a2/abar)*XX**2 - np.pi*(2/abar)*PP**2 + 2j*np.pi*alpha*XX*PP)
        # Overlap <psi_1, psi_2> = sqrt(2 sqrt(a1 a2)/(a1+a2))
        ov = math.sqrt(2.0 * math.sqrt(a1 * a2) / (a1 + a2))
        Wpsi = (W11 + W22 + 2.0 * np.real(W12)) / (2.0 + 2.0 * ov)
        num_W12_L1 = float(np.sum(np.abs(W12)) * dx * dp)
        num_Wpsi_L1 = float(np.sum(np.abs(Wpsi)) * dx * dp)
        num_Wpsi_int = float(np.sum(Wpsi) * dx * dp)
        print(f"  L={L_w:4.1f}: exact ||W12||_1={exact_cross_L1:.6f} (num={num_W12_L1:.6f}), "
              f"||W_psi||_1={num_Wpsi_L1:.6f} (~ (2/pi)*sqrt(L/2)={(2/math.pi)*math.sqrt(L_w/2):.4f}), "
              f"int W_psi={num_Wpsi_int:.6f}")
    else:
        print(f"  L={L_w:4.1f}: exact ||W12||_1={exact_cross_L1:.6f} -> ||W_psi||_1 ~ (2/pi)*sqrt(L/2)={(2/math.pi)*math.sqrt(L_w/2):.4f} >> log(L)={math.log(L_w):.4f}")

# 4B: Direct FFT check of W(psi_1, psi_2) formula against raw Wigner definition!
a1, a2 = 1.0, 0.25
xs_chk = np.linspace(-6, 6, 121)
ys_chk = np.linspace(-10, 10, 401)
dy_chk = ys_chk[1] - ys_chk[0]
ps_chk = np.linspace(-3, 3, 61)
max_w_err = 0.0
abar = 0.5 * (a1 + a2)
pref = (4.0 * a1 * a2)**0.25 * math.sqrt(2.0 / abar)
alpha = (a1 - a2) / abar
for xv in [-1.3, 0.0, 0.7, 2.1]:
    psi1_val = (2*a1)**0.25 * np.exp(-np.pi * a1 * (xv + ys_chk/2)**2)
    psi2_val = (2*a2)**0.25 * np.exp(-np.pi * a2 * (xv - ys_chk/2)**2)
    for pv in [-0.9, 0.0, 1.4]:
        raw = np.sum(psi1_val * np.conj(psi2_val) * np.exp(-2j * np.pi * pv * ys_chk)) * dy_chk
        # Check exact sign of phase: complete square in y gives y + ((a1-a2)/abar)*x, so int e^{-2pi i p y} has +2pi i p ((a1-a2)/abar) x
        ana = pref * np.exp(-np.pi*(2*a1*a2/abar)*xv**2 - np.pi*(2/abar)*pv**2 + 2j*np.pi*alpha*xv*pv)
        max_w_err = max(max_w_err, abs(raw - ana))
print(f"  Direct Wigner integral vs closed-form W12 check: max error = {max_w_err:.3e}")

# 4C: Wiener L^1-norm of entangled quadratic-phase Gaussian
print("\n[4B] Wiener L^1-Norm ||hat{psi}||_1 of Entangled Quadratic-Phase Gaussian:")
A_mat = np.array([[0.05, 0.01], [0.01, 0.08]])
C_mat = np.array([[0.2, 1.5], [1.5, -0.3]])
Z_mat = A_mat - 2j * C_mat
# Analytical formula: prod (1 + 4 lambda_k^2)^{1/4} where lambda_k = eig(A^{-1/2} C A^{-1/2})
evals_A, evecs_A = np.linalg.eigh(A_mat)
A_inv_sqrt = evecs_A @ np.diag(evals_A**-0.5) @ evecs_A.T
C_tilde = A_inv_sqrt @ C_mat @ A_inv_sqrt
lam = np.linalg.eigvalsh(C_tilde)
wiener_exact = float(np.prod((1.0 + 4.0 * lam**2)**0.25))
# Numerical check via exact Fourier transform hat{psi}(p) = det(Z)^{-1/2} exp(-pi p^T Z^{-1} p)
Z_inv = np.linalg.inv(Z_mat)
Re_Z_inv = np.real(Z_inv)
wiener_from_Z = float(abs(np.linalg.det(Z_mat))**(-0.5) * (np.linalg.det(Re_Z_inv))**(-0.5))
print(f"  lambda(A^{{-1/2}} C A^{{-1/2}}) = {np.round(lam, 4)}")
print(f"  prod(1+4 lam^2)^{{1/4}} = {wiener_exact:.8f}, |det Z|^{{-1/2}} det(Re Z^{{-1}})^{{-1/2}} = {wiener_from_Z:.8f}, diff = {abs(wiener_exact-wiener_from_Z):.2e}")

# 4D: 2D and 4D Dyadic Wavelet Hafnian Formula for Entangled Cross-Chirps
print("\n[4C] Dyadic Wavelet L^1-Sum W_d(psi; J) for Entangled Cross-Chirps (Hafnian Formula):")
# Verify 2D exact integral I(s1, s2) = (i / 2pi) * c*s1*s2 / (1 + c^2 s1^2 s2^2)^{3/2}
c_val = 0.03125  # 2^{-5}
s1, s2 = 4.0, 8.0
# Numerical 2D Gaussian quadrature
u = np.linspace(-5.5, 5.5, 301)
du = u[1] - u[0]
U1, U2 = np.meshgrid(u, u, indexing="ij")
# x1 = s1*u1, x2 = s2*u2 -> integrand in (u1, u2) is u1*u2 * exp(-pi(u1^2+u2^2) + 2pi i c s1 s2 u1 u2)
I_num = np.sum(U1 * U2 * np.exp(-np.pi*(U1**2 + U2**2) + 2j*np.pi*c_val*s1*s2*U1*U2)) * du * du
I_ana = (1j / (2.0 * np.pi)) * (c_val * s1 * s2) / ((1.0 + (c_val * s1 * s2)**2)**1.5)
print(f"  2D wavelet integral check (c={c_val}, s1={s1}, s2={s2}): num={I_num:.8f}, ana={I_ana:.8f}, err={abs(I_num-I_ana):.2e}")

for J in [8, 16, 32, 64]:
    c_mid = 2.0 ** (-J)
    # Sum over m1, m2 in 0..J-1 of |I(2^{m1}, 2^{m2})|
    m = np.arange(J)
    M1, M2 = np.meshgrid(m, m, indexing="ij")
    prod_s = c_mid * (2.0 ** (M1 + M2))
    W2 = float(np.sum((1.0 / (2.0 * np.pi)) * prod_s / ((1.0 + prod_s**2)**1.5)))
    # Compare with 2D indicator: each (m1, m2) gives (int_0^inf u e^{-pi u^2} du)^2 = (1/(2pi))^2
    W2_ind = (J / (2.0 * np.pi))**2
    print(f"  J={J:2d}: W_2(e^{{2pi i 2^{{-J}} x1 x2}}) = {W2:8.4f} (W_2/J = {W2/J:.4f}), W_2(1_orth) = {W2_ind:10.4f} (ratio = {W2_ind/W2:.2f} ~ Theta(J))")
