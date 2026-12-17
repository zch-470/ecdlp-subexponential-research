#!/usr/bin/env python3
"""
Experiment 2: Exhaustive tests of non-radial compactly-supported weights on (Z/B)^h:
  2A. Additive combinations of r different binary quadratic forms q_u(v,w) (same A)
  2B. Additive combinations of r different congruence bases A_u (v + A_u w == z mod B)
  2C. Harmonic / polynomial-weighted theta series: c^(0)_R + P(v,w) c^(1)_R
  2D. Multi-center / shifted balls (integer shifts & half-integer shifts)
  2E. Character / sign / parity / global-congruence weighted shells
  2F. Asymmetric forms v^2 + d*w^2 with A^2 + d == 0 (mod B) and non-diagonal forms

We test on B=17 (A=4) and B=37 (A=6) for h=2, 3 (and B=13, 29 where useful),
measuring BOTH min_H AND effective frequency cost r * (min_H + 1) vs baseline (min_H_base + 1).
"""

from math import isqrt
from itertools import product

MOD = 1000000007


def enumerate_1d_weighted(B, A, max_H, a_coeff=1, b_coeff=0, c_coeff=1,
                          weight_fn=None, shift=(0, 0), denom_shift=1):
    """
    Compute 1D weighted theta coefficients for q(v,w) = a*v'^2 + b*v'*w' + c*w'^2 <= max_H
    where v' = denom_shift*v - shift[0], w' = denom_shift*w - shift[1],
    and residue z = (v + A*w) mod B.
    """
    # Bound |v'|, |w'| from positive definite quadratic form a*x^2 + b*x*y + c*y^2 <= max_H
    disc = 4 * a_coeff * c_coeff - b_coeff * b_coeff
    assert disc > 0 and a_coeff > 0
    lim_x = isqrt((4 * c_coeff * max_H) // disc) + 2
    lim_y = isqrt((4 * a_coeff * max_H) // disc) + 2
    lim_v = (lim_x + abs(shift[0])) // denom_shift + 2
    lim_w = (lim_y + abs(shift[1])) // denom_shift + 2

    res = [[0] * (max_H + 1) for _ in range(B)]
    for v in range(-lim_v, lim_v + 1):
        vp = denom_shift * v - shift[0]
        for w in range(-lim_w, lim_w + 1):
            wp = denom_shift * w - shift[1]
            j = a_coeff * vp * vp + b_coeff * vp * wp + c_coeff * wp * wp
            if 0 <= j <= max_H:
                z = (v + A * w) % B
                wt = 1 if weight_fn is None else weight_fn(v, w)
                res[z][j] = (res[z][j] + wt) % MOD
    return res


def convolve_h(P1, h, max_H):
    """
    Compute full h-fold convolution for ALL z in (Z/B)^h (only for small B^h, e.g. B=17, h=2 -> 289;
    or B=13, h=3 -> 2197; or symmetric orbits when order-invariant!).
    Returns dict mapping canonical sorted tuple of z (if symmetric) or full tuple -> poly of len max_H+1.
    """
    B = len(P1)
    # Since all our forms act identically on every coordinate, the output only depends on
    # the multiset (sorted tuple) of coordinates (z_1, ..., z_h)!
    # Wait: that holds even across MULTIPLE symmetric families simultaneously!
    cur = {(): [1] + [0] * max_H}
    for _ in range(h):
        nxt = {}
        for key, poly in cur.items():
            start_z = key[-1] if key else 0
            for z in range(start_z, B):
                new_key = key + (z,)
                r = P1[z]
                conv = [0] * (max_H + 1)
                for i, ci in enumerate(poly):
                    if ci:
                        for j in range(max_H + 1 - i):
                            if r[j]:
                                conv[i + j] = (conv[i + j] + ci * r[j]) % MOD
                nxt[new_key] = conv
        cur = nxt
    return cur


def convolve_h_additive_poly(P1_plain, P1_wt, h, max_H):
    """
    For additive polynomial weight P(v,w) = sum_{nu=1}^h p(v_nu, w_nu),
    the h-fold generating function is sum_{nu=1}^h P1_wt[z_nu] * prod_{mu != nu} P1_plain[z_mu].
    """
    B = len(P1_plain)
    # Track pair (plain_conv, wt_conv)
    cur = {(): ([1] + [0] * max_H, [0] * (max_H + 1))}
    for _ in range(h):
        nxt = {}
        for key, (p_poly, w_poly) in cur.items():
            start_z = key[-1] if key else 0
            for z in range(start_z, B):
                new_key = key + (z,)
                rp = P1_plain[z]
                rw = P1_wt[z]
                np = [0] * (max_H + 1)
                nw = [0] * (max_H + 1)
                for i in range(max_H + 1):
                    pi, wi = p_poly[i], w_poly[i]
                    if pi:
                        for j in range(max_H + 1 - i):
                            if rp[j]:
                                np[i + j] = (np[i + j] + pi * rp[j]) % MOD
                            if rw[j]:
                                nw[i + j] = (nw[i + j] + pi * rw[j]) % MOD
                    if wi:
                        for j in range(max_H + 1 - i):
                            if rp[j]:
                                nw[i + j] = (nw[i + j] + wi * rp[j]) % MOD
                nxt[new_key] = (np, nw)
        cur = nxt
    return {k: v[1] for k, v in cur.items()}


def solve_min_H_multi_family(families_dicts, max_H):
    """
    families_dicts: list of r dicts, each mapping multiset-key -> poly[0..max_H].
    All dicts must share the exact same key set.
    Finds minimal H <= max_H such that sum_{u=0}^{r-1} sum_{j=0}^H c^(u)_j family[u][key][j] == 1
    for ALL keys.
    Also returns total rank at max_H and minimal H.
    """
    keys = sorted(families_dicts[0].keys())
    nrows = len(keys)
    r = len(families_dicts)

    cbasis = []

    def insert_col(col):
        v = list(col)
        for pidx, bvec in cbasis:
            if v[pidx]:
                f = v[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        v[i] = (v[i] - f * bvec[i]) % MOD
        pidx = next((i for i, x in enumerate(v) if x != 0), -1)
        if pidx != -1:
            inv = pow(v[pidx], MOD - 2, MOD)
            v = [(x * inv) % MOD for x in v]
            cbasis.append((pidx, v))
            return True
        return False

    def is_ones_in_span():
        rem = [1] * nrows
        for pidx, bvec in cbasis:
            if rem[pidx]:
                f = rem[pidx]
                for i in range(pidx, nrows):
                    if bvec[i]:
                        rem[i] = (rem[i] - f * bvec[i]) % MOD
        return all(x == 0 for x in rem)

    min_H = None
    for H in range(max_H + 1):
        for u in range(r):
            col = [families_dicts[u][k][H] for k in keys]
            insert_col(col)
        if min_H is None and is_ones_in_span():
            min_H = H
            # continue slightly? no, we only need min_H and rank at min_H
            return min_H, len(cbasis), nrows
    return None, len(cbasis), nrows


def run_experiments():
    # Test on B=17, A=4, h=2 and h=3!
    # For B=17, h=2: C(17+1, 2) = 153 keys (very fast!)
    # For B=17, h=3: C(17+2, 3) = 969 keys (still fast!)
    # Wait: baseline for B=17, h=3 has min_H=31, dim=34!
    # Also test B=13 (A=5 since 5^2+1=26=2*13! Wait: B=13 has 5^2+1=0 mod 13!)
    for (B, A, h, max_H) in [(17, 4, 2, 40), (17, 4, 3, 60), (13, 5, 3, 45)]:
        print(f"\n=======================================================")
        print(f"TEST SUITE: B={B}, A={A}, h={h}, max_H={max_H}")
        print(f"=======================================================")

        P_base = enumerate_1d_weighted(B, A, max_H)
        F_base = convolve_h(P_base, h, max_H)
        mh_base, rk_base, nkeys = solve_min_H_multi_family([F_base], max_H)
        print(f"[Baseline v^2+w^2] nkeys={nkeys}, min_H={mh_base}, rank@min_H={rk_base}, cost=1*(H+1)={mh_base+1}")

        # --- 2A: Additive combination of different quadratic forms (same A) ---
        q_forms = [
            ("v^2+2w^2", 1, 0, 2),
            ("2v^2+w^2", 2, 0, 1),
            ("v^2+vw+w^2", 1, 1, 1),
            ("v^2-vw+w^2", 1, -1, 1),
            ("v^2+3w^2", 1, 0, 3),
            ("2v^2+vw+3w^2", 2, 1, 3),
        ]
        F_forms = [F_base]
        for name, a, b, c in q_forms:
            Pq = enumerate_1d_weighted(B, A, max_H, a, b, c)
            Fq = convolve_h(Pq, h, max_H)
            mh_single, rk_s, _ = solve_min_H_multi_family([Fq], max_H)
            mh_pair, rk_p, _ = solve_min_H_multi_family([F_base, Fq], max_H)
            cost_pair = 2 * (mh_pair + 1) if mh_pair is not None else None
            print(f"  [2A form {name:13s}] single H={mh_single} | base+q: H={mh_pair}, 2*(H+1)={cost_pair} (vs base {mh_base+1})")
            F_forms.append(Fq)

        # Combine r = 3, 4, 5 forms simultaneously!
        for r in [3, 4, 6]:
            mh_r, rk_r, _ = solve_min_H_multi_family(F_forms[:r], max_H)
            cost_r = r * (mh_r + 1) if mh_r is not None else None
            print(f"  [2A top-{r} forms combined] H={mh_r}, r*(H+1)={cost_r} (vs base {mh_base+1})")

        # --- 2B: Different congruence coefficients A_u (v + A_u w == z mod B) ---
        print("  --- 2B: Different A_u (v + A_u w == z mod B, q = v^2+w^2) ---")
        F_As = [F_base]
        # Note A and -A and A^{-1} give same orbits for v^2+w^2; pick A_u outside {+-A, +-A^-1}
        used_A = {A % B, (-A) % B, pow(A, -1, B), (-pow(A, -1, B)) % B}
        cand_As = [Au for Au in range(1, B) if Au not in used_A]
        for Au in cand_As[:4]:
            PA = enumerate_1d_weighted(B, Au, max_H)
            FA = convolve_h(PA, h, max_H)
            mh_s, _, _ = solve_min_H_multi_family([FA], max_H)
            mh_p, _, _ = solve_min_H_multi_family([F_base, FA], max_H)
            cost_p = 2 * (mh_p + 1) if mh_p is not None else None
            print(f"    A2={Au:2d}: single H={mh_s} | A+A2: H={mh_p}, 2*(H+1)={cost_p} (vs base {mh_base+1})")
            F_As.append(FA)
        for r in [3, 4]:
            if len(F_As) >= r:
                mh_r, _, _ = solve_min_H_multi_family(F_As[:r], max_H)
                cost_r = r * (mh_r + 1) if mh_r is not None else None
                print(f"    top-{r} A_u combined: H={mh_r}, r*(H+1)={cost_r} (vs base {mh_base+1})")

        # --- 2B': Subgroup scaling u*(v + A w) == z mod B (i.e., A fixed, z -> u^{-1} z) ---
        print("  --- 2B': Multiplicative scaling orbits z -> u*z mod B ---")
        # Find generator of (Z/B)^*
        # Group mod <A> (order 4 since A^2 = -1 mod B)
        # Pick u of order 2 mod <A> if possible
        F_scaled = [F_base]
        for u in [2, 3, 5]:
            if u % B == 0:
                continue
            Pu = [P_base[(u * z) % B] for z in range(B)]
            Fu = convolve_h(Pu, h, max_H)
            mh_p, _, _ = solve_min_H_multi_family([F_base, Fu], max_H)
            cost_p = 2 * (mh_p + 1) if mh_p is not None else None
            print(f"    scale u={u}: base+u: H={mh_p}, 2*(H+1)={cost_p} (vs base {mh_base+1})")
            F_scaled.append(Fu)
        # Full coset representatives of (Z/B)^* / <A> (size (B-1)/4)
        reps = []
        seen = set()
        for u in range(1, B):
            if u not in seen:
                reps.append(u)
                for k in range(4):
                    seen.add((u * pow(A, k, B)) % B)
        # Summed (averaged) single family over all reps:
        P_all_reps = [[P_base[(u * z) % B] for z in range(B)] for u in reps]
        F_all_reps = [convolve_h(Pu, h, max_H) for Pu in P_all_reps]
        # Average sum_u F_u:
        F_avg = {k: [sum(Fu[k][j] for Fu in F_all_reps) % MOD for j in range(max_H + 1)] for k in F_base}
        mh_avg, _, _ = solve_min_H_multi_family([F_avg], max_H)
        print(f"    Gamma_0 average over all {len(reps)} reps: H_avg={mh_avg}, reps*(H_avg+1)={len(reps)*(mh_avg+1) if mh_avg is not None else None} (vs base {mh_base+1})")
        # Independent weights per rep (more freedom than average!):
        mh_ind, _, _ = solve_min_H_multi_family(F_all_reps, max_H)
        print(f"    Independent weights over {len(reps)} reps: H_ind={mh_ind}, reps*(H_ind+1)={len(reps)*(mh_ind+1) if mh_ind is not None else None} (vs base {mh_base+1})")

        # --- 2C: Harmonic / polynomial-weighted theta series ---
        print("  --- 2C: Harmonic / polynomial weights P(v,w) on same R(v,w) ---")
        polys = [
            ("sum(v^2-w^2)", lambda v, w: v * v - w * w, "add"),
            ("sum(v*w)", lambda v, w: v * w, "add"),
            ("sum(v^4-6v^2w^2+w^4)", lambda v, w: v**4 - 6 * v * v * w * w + w**4, "add"),
            ("sum(v)", lambda v, w: v, "add"),
            ("prod(v^2-w^2)", lambda v, w: v * v - w * w, "prod"),
            ("prod(v*w)", lambda v, w: v * w, "prod"),
        ]
        F_harms = [F_base]
        for pname, pfn, mode in polys:
            Pw = enumerate_1d_weighted(B, A, max_H, weight_fn=pfn)
            if mode == "add":
                Fw = convolve_h_additive_poly(P_base, Pw, h, max_H)
            else:
                Fw = convolve_h(Pw, h, max_H)
            mh_p, _, _ = solve_min_H_multi_family([F_base, Fw], max_H)
            cost_p = 2 * (mh_p + 1) if mh_p is not None else None
            print(f"    {pname:22s}: base+P: H={mh_p}, 2*(H+1)={cost_p} (vs base {mh_base+1})")
            F_harms.append(Fw)
        mh_allh, _, _ = solve_min_H_multi_family(F_harms, max_H)
        print(f"    ALL {len(F_harms)} (base+harmonics): H={mh_allh} (vs base {mh_base+1})")

        # --- 2D: Shifted balls (integer & half-integer) ---
        print("  --- 2D: Shifted balls (multi-center & half-integer) ---")
        F_shifts = [F_base]
        for s_shift in [1, 2, 3]:
            Ps = [P_base[(z - s_shift) % B] for z in range(B)]
            Fs = convolve_h(Ps, h, max_H)
            mh_p, _, _ = solve_min_H_multi_family([F_base, Fs], max_H)
            cost_p = 2 * (mh_p + 1) if mh_p is not None else None
            print(f"    uniform shift s={s_shift}: base+shift: H={mh_p}, 2*(H+1)={cost_p} (vs base {mh_base+1})")
            F_shifts.append(Fs)
        # Half-integer shift: (2v-1)^2 + (2w-1)^2 <= max_H
        Phalf = enumerate_1d_weighted(B, A, max_H, shift=(1, 1), denom_shift=2)
        Fhalf = convolve_h(Phalf, h, max_H)
        mh_h, _, _ = solve_min_H_multi_family([F_base, Fhalf], max_H)
        print(f"    half-int (2v-1)^2+(2w-1)^2: base+half: H={mh_h}, 2*(H+1)={2*(mh_h+1) if mh_h is not None else None}")

        # --- 2E: Character / sign / parity weights ---
        print("  --- 2E: Character / sign / parity weights ---")
        chars = [
            ("(-1)^(sum v)", lambda v, w: 1 if v % 2 == 0 else -1),
            ("(-1)^(sum v+w)", lambda v, w: 1 if (v + w) % 2 == 0 else -1),
            ("(-1)^(sum vw)", lambda v, w: 1 if (v * w) % 2 == 0 else -1),
            ("1_{v even}", lambda v, w: 1 if v % 2 == 0 else 0),
        ]
        F_chars = [F_base]
        for cname, cfn in chars:
            Pc = enumerate_1d_weighted(B, A, max_H, weight_fn=cfn)
            Fc = convolve_h(Pc, h, max_H)
            mh_p, _, _ = solve_min_H_multi_family([F_base, Fc], max_H)
            cost_p = 2 * (mh_p + 1) if mh_p is not None else None
            print(f"    {cname:16s}: base+char: H={mh_p}, 2*(H+1)={cost_p} (vs base {mh_base+1})")
            F_chars.append(Fc)
        mh_allc, _, _ = solve_min_H_multi_family(F_chars, max_H)
        print(f"    ALL {len(F_chars)} (base+chars): H={mh_allc} (vs base {mh_base+1})")


if __name__ == "__main__":
    run_experiments()
