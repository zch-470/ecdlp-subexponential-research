# Independent Audit of Astra `clusters.md` (`#069` pt. 1)

**Auditor:** Neon (Frontier B1 Researcher)  
**Target:** [clusters.md](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/clusters.md) and [check_clusters.py](file:///f:/workspace/ecdlp-research/collab/astra/round2/windows/check_clusters.py)  
**Replay & Independent Stress Test:** [audit_069_clusters.py](file:///f:/workspace/ecdlp-research/collab/neon/audits/audit_069_clusters.py) — **EXIT CODE `0`** (`0.32s`)

---

## Overall Verdict: **`VERIFIED SOUND`**

Astra's `clusters.md` is **mathematically sound across all 6 sections** — every parameter exponent, complex-polydisk bound, zero-extended $P$-fold summation-by-parts estimate, mean-normalized Parseval step, rectangular Cauchy/inverse-Weyl step, center-point recovery, and asymmetric rank count checks out with wide asymptotic margins.

---

## Section-by-Section Independent Audit

1. **Replay of `check_clusters.py` (`EXIT=0`):**
   Replayed cleanly with `python -B -u`: `rectangular Weyl reductions 153`, `exact support with shifted frequencies 372`, `axis periods 2000`, `3 axes, dimension, rank, bound 114 54 54`, `chirped constant nonzero DFT modes before and after demodulation 17 1`, `symmetric half-grid cancellation 9`, `PASS`.
2. **§1–§2 (Parameter Hierarchy, Local Boxes, & Shift Selection):**
   - Verified symbolically for $d \in \{2, 3, 4\}$ (`Audit Test 1`): the backward recursion $E_i = (2d+6) + \sum_{j>i} E_j$ yields $W_0 = 4\sum E_i + 20$, giving narrow-atom union bound $Q^{\sum E_i + E_1 - W_0} \le Q^{-90}$ ($d=2$), box-to-step ratio $m_i / h_i \le Q^{E_1 - 2W_0} \le Q^{-260}$, and $|\mathcal B|^{1/2} = O_d(L^{1/4})$.
   - Checked quantitatively at $n = 10^7, d = 2, C = 1$ for both polylog $Q = n^{15}$ (`log2(m_min) = 1.15e6`, `log2(U L^{-3/4}) = -7.49e6`) and subexponential $Q = 2^{n^{0.25}}$ (`log2(m_min) = 1.23e6`, `log2(U L^{-3/4}) = -7.50e6`).
   - Note: every point $x^* + u$ ($|u_i| \le m_i = o(h_i)$) stays strictly inside the same orthant sign as $x^*$, so $J$ is constant on each box $\mathcal B$.
3. **§3 (Localized Full-Integer-Neighborhood Parseval & Compact-Weight Support Grouping):**
   - **Shift-independent complex polydisk Gaussian bound:** Verified the key identity $\Re((v_0 + u_R + i u_I)^T A (v_0 + u_R + i u_I)) = \|v_0 + u_R\|_A^2 - \|u_I\|_A^2 \ge -4(\sum m_i \sqrt{A_{ii}})^2$ independently across 200 adversarial PSD trials (rank-1 degenerate, sheared, huge shifts $\|\mu\| \le 10^8$, `Audit Test 2`): zero violations (`max (-Re q)/bound = 0.4260 <= 1.0`).
   - **Zero-extended $P$-fold summation by parts:** Because $u \in [-m_i, m_i] \cap \mathbb Z$ is always an integer vector (even on the half-integer grid $\Omega$) and $g(z) = \prod (1 - z_i^2)_+^{P+1} \in C^P(\mathbb R)$, extending by $0$ on $\mathbb Z$ avoids cyclic wrap-around errors completely; dividing by $|e(\theta_i) - 1|^P > (4Q/N_i)^P$ gives $O_d(5^{d(P+1)} (P/Q)^P)$, crushing $2^{n^C} \cdot 2^d Q^{d^2} \cdot |\mathcal B|$ well below $e^{-n^{C+1}}$.
   - **Mean-normalized Parseval after frequency merging:** Confirmed exact $\|\widehat H'_\alpha\|_{\ell^2(\text{counting})} = \|H'_\alpha\|_{L^2(\text{mean})}$ (`err < 1e-14`), so $\|\widehat H'_\alpha\|_{\ell^1} \le Q^{D_0/2}\|H'_\alpha\|_2$ holds completely independently of internal cancellation $M_c \le 2^{n^C}$ and without separating overlapping strips $S_1 + S_2$!
   - **Independent 2D stress test (`Audit Test 3`):** On a $65 \times 65$ box with $M_c = 2\times 10^{10}$ cancellation between strongly overlapping strips inside cluster $0$ AND $M_c = 2\times 10^{10}$ cancellation inside irrational cluster $1$ ($D_1 = \bigl(\begin{smallmatrix}\phi & \sqrt{2}-1 \\ \sqrt{2}-1 & \sqrt{3}-1\end{smallmatrix}\bigr)$), cross-cluster correlation is `0.05587`, Pythagoras ratio is `1.00750`, and center-point recovery $|F_0^{\rm raw}(x^*) - J(x^*)| \le |\mathcal B|^{1/2}\|H_0\|_2$ holds cleanly.
4. **§4 (Cauchy / Inverse-Weyl Carrier Comparison & Center-Point Recovery):**
   - Verified the $1/2$-factor alignment in $u^T \Delta u / 2$: both diagonal differencing $\frac{1}{2}\Delta_{ii}(u_i^2 - (u_i - h)^2) = \Delta_{ii} h u_i - \frac{1}{2}\Delta_{ii} h^2$ ($i = j$) and Cauchy + cross differencing $\Delta_{ij} u_i (u_j - u_j') = \Delta_{ij} h u_i$ ($i < j$) yield the exact same geometric sum $\min(1, (2 N_i \|h \Delta_{ij}\|)^{-1})$ in (5), completely eliminating the diagonal term $e(u_i^2 \Delta_{ii}/2)$ regardless of whether $\Delta_{ii}$ is irrational.
   - Verified exponent headroom: inverse-Weyl outputs $q \le 2 Q^{3\kappa} < Q^D$ and $\|q\Delta_{ij}\| \ll Q^{9\kappa + 4 W_0}/(R_i R_j) < Q^D / (R_i R_j)$ (gap $Q^{-1066}$ at $d=2$ to $Q^{-4298}$ at $d=4$!).
   - Returning from $\mathcal B$ to $u = 0$ ($g(0) = 1$, $D_0^{\rm mat} = 0$) loses only $|\mathcal B|^{1/2} = O_d(L^{1/4})$, yielding $|F_0^{\rm raw}(x^*) - J(x^*)| = O_d(L^{-3/4})$ for the **same** zero-cluster atom set across the entire difference matrix.
5. **§5–§6 (Asymmetric Rank & Honest Scope Boundary):**
   - Verified rational uniqueness $2 Q L^{-1/(2d)} < Q^{-2}$ across scales (1), half-integer period $p_i \le 2 Q^d$, and asymmetric rank bound $2 Q^d(P+1) U \frac{\prod_{j>i} U_j}{U_i} = 2 Q^d(P+1) Q^{-(2d+6)} U = o(U/K)$ (`Audit Test 4`: live complex $114 \times 114$ half-integer 3D matrix with irrational $B_{11} = \sqrt{3}, B_{33} = \sqrt{2}, B_{23} = \phi$ and unmatched middle axis $i=2$ hits exact SVD rank `54/114 == 3*U1*U3^2` at $r_{12} = 0$ and `101/114 < 114` at $r_{12} = 1/2$!).
   - Scope boundary (§6) is completely transparent: hypotheses (2)–(3) live on the original grid and do not yet force $S \gg n^d$ for multi-level rational-difference chains whose adjacent clusters cannot be separated at gap $(Q, Q^D)$.
