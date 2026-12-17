#!/usr/bin/env python3
"""Verify §3.3 (line 227) & §8.2: Exact independence of F_j(V) and H_{jk}(V) from
redundant digit representations J_j, J_k, EVEN WHEN P IS NOT M-TORSION (non-torsion u_P in C)!

Also verifies eq. (3) J_T(C) column change directly on the trace section F_j(V)!
"""
from mpmath import mp

mp.dps = 60
pi = mp.pi
ii = mp.j


def main():
    tau = (mp.mpf(23) + 89 * ii) / 100
    q = mp.exp(pi * ii * tau)
    c = pi * mp.jtheta(1, 0, q, 1)

    def h(z):
        # Normalized theta_1: h(0)=0, h'(0)=1, h(z+a+b*tau)=(-1)^(a+b) exp(-pi*i*(b^2*tau + 2*b*z)) h(z)
        b = int(mp.nint(mp.im(z) / mp.im(tau)))
        x = z - b * tau
        a = int(mp.nint(mp.re(x)))
        x -= a
        sgn = -1 if (a + b) & 1 else 1
        return sgn * mp.exp(-pi * ii * (b * b * tau + 2 * b * x)) * mp.jtheta(1, pi * x, q) / c

    # Pick NON-TORSION u_P and u_V! (Simulating lifted curve over O where [M]P != O!)
    u_P = mp.mpc('0.137', '0.211')
    u_V = mp.mpc('0.319', '-0.173')

    # Use B=5, M=11 example from §2.3 line 138!
    B, M = 5, 11
    A = [[5, -1], [1, 2]]
    delta = [2, 1, 10, 4, 1]
    tvec = [1, 1, 1, -3, -1]
    assert sum(d * d for d in delta) == M * M + 1
    assert sum(d * t for d, t in zip(delta, tvec)) == 0

    # Shifted columns: T(f_0)=1, T(f_1)=5+2=7, T(f_2)=25+3=28, T(f_3)=125+1=126
    shifts = [0, 2, 3, 1]
    T = [B ** u + shifts[u] for u in range(4)]
    cols_z = [tv * u_P for tv in T]

    def B_frame(C_mat, pts_z):
        """Net frame B_C = prod h(z_i)^{A_i(C)} prod_{i<j} h(z_i + z_j)^{C_{ij}}."""
        m = len(pts_z)
        res = mp.mpc(1)
        for i in range(m):
            Ai = 2 * C_mat[i][i] - sum(C_mat[i][j] for j in range(m))
            res *= h(pts_z[i]) ** Ai
        for i in range(m):
            for j in range(i + 1, m):
                res *= h(pts_z[i] + pts_z[j]) ** C_mat[i][j]
        return res

    def W_orig(n):
        return h(n * u_P) / (h(u_P) ** (n * n))

    def J_T_factor(C_mat):
        """Eq. (3) column change factor J_T(C) = prod W_{T e_i}^{A_i(C)} prod_{i<j} W_{T(e_i+e_j)}^{C_{ij}}."""
        m = len(T)
        res = mp.mpc(1)
        for i in range(m):
            Ai = 2 * C_mat[i][i] - sum(C_mat[i][j] for j in range(m))
            res *= W_orig(T[i]) ** Ai
        for i in range(m):
            for j in range(i + 1, m):
                res *= W_orig(T[i] + T[j]) ** C_mat[i][j]
        return res

    def outer(v):
        return [[a * b for b in v] for a in v]

    def mat_add(X, Y):
        return [[a + b for a, b in zip(rx, ry)] for rx, ry in zip(X, Y)]

    def eval_Fj_from_digits(digits):
        """Evaluate F_j(V) in NEW net frame (with 4 columns + V), then convert to ORIGINAL frame via eq. (3)!"""
        # p_u = f_u - shifts[u]*f_0
        def p_vec(u):
            v = [0, 0, 0, 0]
            v[u] += 1
            v[0] -= shifts[u]
            return v

        # X_0, X_1 (since s=2)
        X = []
        for sh in range(2):
            xv = [0, 0, 0, 0]
            for u, du in enumerate(digits):
                pv = p_vec(u + sh)
                xv = [a + du * b for a, b in zip(xv, pv)]
            X.append(xv)
        J_vec = X[0]
        # Z_{j, i}
        Z_vecs = []
        for i in range(2):
            zv = [A[i][0] * X[0][c] + A[i][1] * X[1][c] for c in range(4)]
            zv[0] += tvec[i]
            Z_vecs.append(zv)
        for l in range(2, 5):
            zv = [tvec[l], 0, 0, 0]
            Z_vecs.append(zv)

        # Verify free-lattice eq. (2)
        for c_idx in range(4):
            assert sum(delta[i] * Z_vecs[i][c_idx] for i in range(5)) == M * J_vec[c_idx]

        # Compute actual analytic section \mathfrak{F}_j(V) by eq. (4) (11^2 = 121 branches!)
        z_pts = [sum(v[c_idx] * cols_z[c_idx] for c_idx in range(4)) for v in Z_vecs]
        z_J = sum(J_vec[c_idx] * cols_z[c_idx] for c_idx in range(4))
        vals = []
        for b in range(M):
            for a in range(M):
                x = u_V + a + b * tau
                y = x / M
                transport = mp.exp(2 * pi * ii * (b * b * tau + 2 * b * u_V + b * z_J))
                prod_z = mp.fprod(h(zp + d * y) for zp, d in zip(z_pts, delta))
                vals.append(transport * h(x) * prod_z / (M * h(y)))
        sec_F = mp.fsum(vals)
        sec_m = mp.fprod(h(zp) for zp in z_pts)

        # Compute C_j in NEW 4-col lattice, plus V-extended tensor for B_frame in (cols_z + [u_V])
        C_j = [[0] * 4 for _ in range(4)]
        for zv in Z_vecs:
            C_j = mat_add(C_j, outer(zv))
        # New-lattice net frame for (cols_z, u_V) with tensor C_F = C_j + 2 V^2 + J odot V
        C_F_ext = [[0] * 5 for _ in range(5)]
        for i in range(4):
            for j in range(4):
                C_F_ext[i][j] = C_j[i][j]
            C_F_ext[i][4] = J_vec[i]
            C_F_ext[4][i] = J_vec[i]
        C_F_ext[4][4] = 2

        F_new = sec_F / B_frame(C_F_ext, cols_z + [u_V])
        m_new = sec_m / B_frame(C_j, cols_z)

        # Convert NEW -> ORIG via eq. (3) J_T on the (P, V) frame!
        # J_T for extended (cols_z + [u_V]) -> (u_P, u_V):
        # For i < 4: W_{T e_i} = W_orig(T[i]); for i=4 (V): W_V = 1 in (P,V) frame;
        # For (i<4, 4): W_{(T[i], 1)} in (P,V) frame = h(T[i]*u_P + u_V) / (h(u_P)^{T[i]^2 - T[i]} h(u_V)^{1 - T[i]} h(u_P + u_V)^{T[i]})
        def W_PV(n, k):
            # W_{(n, k)} in (P, V) net
            return h(n * u_P + k * u_V) / (h(u_P) ** (n * n - n * k) * h(u_V) ** (k * k - n * k) * h(u_P + u_V) ** (n * k))

        J_ext = mp.mpc(1)
        for i in range(5):
            Ai = 2 * C_F_ext[i][i] - sum(C_F_ext[i][j] for j in range(5))
            base_w = W_orig(T[i]) if i < 4 else mp.mpc(1)
            J_ext *= base_w ** Ai
        for i in range(5):
            for j in range(i + 1, 5):
                base_w = W_orig(T[i] + T[j]) if j < 4 else W_PV(T[i], 1)
                J_ext *= base_w ** C_F_ext[i][j]

        F_orig = F_new * J_ext
        m_orig = m_new * J_T_factor(C_j)
        return F_orig, m_orig

    # Compare TWO COMPLETELY DIFFERENT redundant digit representations of j = 7!
    # Rep 1: 7 = 2 + 1*5 + 0*25
    # Rep 2: 7 = -3 + 7*5 - 1*25
    # Rep 3: 7 = 12 - 6*5 + 1*25
    reps = [[2, 1, 0], [-3, 7, -1], [12, -6, 1]]
    assert all(r[0] + 5 * r[1] + 25 * r[2] == 7 for r in reps)

    results = [eval_Fj_from_digits(rep) for rep in reps]
    F0, m0 = results[0]
    for idx, (Fi, mi) in enumerate(results[1:], 1):
        err_F = abs(Fi - F0) / abs(F0)
        err_m = abs(mi - m0) / abs(m0)
        assert err_F < mp.mpf('1e-50'), err_F
        assert err_m < mp.mpf('1e-50'), err_m
        print(f"  Rep {idx} vs Rep 0 (NON-TORSION P, M=11, j=7): rel_err(F_j) = {mp.nstr(err_F, 6)}, rel_err(m_j) = {mp.nstr(err_m, 6)} OK")

    print("Section 3.3 redundant-representation independence (even for NON-TORSION P!) PASSED!")


if __name__ == "__main__":
    main()
