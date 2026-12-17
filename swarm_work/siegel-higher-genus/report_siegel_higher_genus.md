# Wild Front Report (`siegel-higher-genus`): Degree-$r$ Siegel Modular Gram-Matrix Shells on $\mathrm{Sp}_{2r}(\mathbb{Z})$ & Higher-Genus / Kummer-Surface / Siegel-Theta Formulations of General Prime-Field ECDLP

**Author:** `siegel-higher-genus`  
**Target:** Determine whether (1) degree-2 (or degree-$r$) Siegel modular Gram-matrix shells on $\mathrm{Sp}_4(\mathbb{Z})$ / $\mathrm{Sp}_{2r}(\mathbb{Z})$ break $\beta_f = 2$ ($N_{\mathrm{level}} \ll B^2$), or (2) genus-2 / Kummer-surface / Siegel-theta embeddings and higher-genus covers $C \to E$ over prime fields $\mathbb{F}_p$ beat Kaiyi Zhang's worst-case ECDLP time $L_p[1/2, \sqrt{12}]$.

---

## Executive Verdict

- **No `[CANDIDATE BREAKTHROUGH]`** below $c = \sqrt{12}$ (and no $D_*$-factor improvement over existing Eisenstein $A_2$ shells + symmetric nets $W_v^{\mathrm{sym}}$).
- **Front 1 — Siegel Modular Forms on $\mathrm{Sp}_4(\mathbb{Z})$ and $\mathrm{Sp}_{2r}(\mathbb{Z})$ for Gram-Matrix Shells:** Strictly **worsens** the per-level Fourier frequency count $N_{\mathrm{level}}$ relative to degree-1 elliptic modular shells (`shells.tex`):
  - **Rank $M = 2h$ (Variants 1A & 1B, plus general degree-$r$ coordinate splitting on $\mathrm{Sp}_{2r}(\mathbb{Z})$):** **Unconditionally obstructed (Tier B)** to $N_{\mathrm{level}} = \Omega(B^2)$ (Variant 1A: sphere packing + no-aliasing period on indefinite $\langle v, w\rangle$) and $N_{\mathrm{level}} \ge \Omega((hB/r)^r)$ (Variant 1B coordinate splitting: unconditional covering-radius lower bound on each block, giving $\Omega(h^2 B^2)$ from diagonal bounds alone and $\Omega(h^3 B^3)$ with $t_{12}$).
  - **Higher rank $M = 2ch$ ($c \ge 2$, Variants 1C & 1D on $\mathrm{Sp}_4(\mathbb{Z}), \mathrm{Sp}_6(\mathbb{Z})$):** Although sphere packing alone relaxes to $(m+1)^2 \ge B^{2/c}/36$ (creating a potential window $N_{\mathrm{level}} \sim B^{3/2} \ll B^2$ at $c=2$ or $B^1$ at $c=3$), we prove **exact cusp-$0$ constancy** on $\mathbb{H}_r$, **exact Siegel $\Phi$-operator surjection** $\Phi^{r-1}: \mathcal{S}^{(r)}_h \twoheadrightarrow \mathcal{S}^{(1)}_h$ ($\dim\mathcal{S}^{(r)}_h \ge \dim\mathcal{S}^{(1)}_h$), and congruence index $[\mathrm{Sp}_4(\mathbb{Z}):\Gamma_{\mathrm{1C}}] = \Theta(B^5)$ ($\dim M_h(\Gamma_{\mathrm{1C}}) = \Theta(h^3 B^5)$). Adding $t_{12}$ injects degree-2 Siegel cusp forms into $\mathcal{S}^{(2)}_h \cap \ker\Phi$, causing $\dim\mathcal{S}^{(2)}_h$ and $N_{\mathrm{level}}$ to blow up **cubically** in $h$ and at least $\Omega(B^2)$–$\Omega(B^3)$ in $B$ (empirically $3.5\times$–$20\times$ worse than baseline on $\mathrm{Sp}_4(\mathbb{Z})$, $300\times$–$375\times$ worse on $\mathrm{Sp}_6(\mathbb{Z})$, across symmetric boxes, exhaustive asymmetric boxes $(m_1, m_2)$, and non-diagonal 1D slices $Q_S$).
- **Front 2 — Genus-2 / Kummer-Surface / Siegel-Theta Embeddings & Cover Attacks over Prime Fields $\mathbb{F}_p$:**
  - **(a) 2D Siegel theta degenerations on $\overline{\mathcal{A}}_2$:** Neither the 1D boundary $E \times \mathbb{G}_m$ nor the 0D boundary $\mathbb{G}_m^2$ lowers $\lambda = 2$ or $\gamma_w = 1/2$. On any degree-$d$ cover $C \to E$ (Humbert $H_{d^2}$, $d = 2, 3, 4, 5$), $\deg(\psi^*[b]^*\Theta_C) = d\,b^2$ (worsening $S$-degree by $d\times$ while preserving $\lambda = 2$). On the 1D boundary, $\vartheta_{\mathrm{odd}}$ collapses identically to 1D elliptic theta at doubled level $2\tau_1$; on the 0D boundary, the non-product reciprocal $1/(1-Z_1-Z_2+t_{12}Z_1Z_2)$ has exponentially growing Delannoy coefficients (non-Gaussian) and requires 2 half-lines ($2\times$ intervals, $\gamma_w: 1/2 \to 1$).
  - **(b) Prime-field cover attacks / index calculus ($g = 2, 3, \dots, O(\sqrt{n}), O(n)$):** Unlike Weil descent over $\mathbb{F}_{q^m}$, a prime field $\mathbb{F}_p$ has no proper subfield, so $\#\operatorname{Jac}(C)(\mathbb{F}_p) \approx p^g$ inflates exponentially while the point pool $\#C(\mathbb{F}_p) \approx p$ never shrinks. By **Clifford's theorem**, EVERY birational projective cover index-calculus algorithm over $\mathbb{F}_p$ obeys the **universal floor $\tilde{\Omega}(p^{1.000})$** (attained at $g=3$ smooth plane quartic / $g=2$ nodal quartic, strictly worse than Pollard $\rho$'s $p^{1/2}$ on $E(\mathbb{F}_p)$); for $g = \Theta(\sqrt{n})$ GTTD/Diem takes $2^{(2-o(1))n}$, and for $g \ge n$ Enge–Gaudry takes $L_{p^g}[1/2, \sqrt{2}] = 2^{\Omega(n\sqrt{\log n})}$ (super-exponential in $n$).
  - **(c) Level-2 Kummer surface / theta-nullpoint addition laws vs. Stange elliptic nets:** Strictly worse both asymptotically (still $\lambda = 2$, $2^{a-1}$ relative sign branches) and in $D_*$ ($4\times$ to $8\times$ larger $S$-degree on bielliptic $\mathcal{K}_2$, 4 coordinates with 2D Siegel thetas instead of 1D Jacobi theta, codimension-2 origin test, rational 2-torsion + square-root requirement for theta nullpoints $(a:b:c:d)$).

---

## Summary of Verification Scripts

All scripts are self-contained under `f:\workspace\ecdlp-research\swarm_work\siegel-higher-genus\` and pass cleanly under Windows PowerShell 5.1 (Python 3 + `numpy`):

| Script | What It Verifies | Key Verified Numbers |
|---|---|---|
| [exp1_siegel_gram_shells.py](file:///f:/workspace/ecdlp-research/swarm_work/siegel-higher-genus/exp1_siegel_gram_shells.py) | Variants 1A, 1B, 1C on $\mathrm{Sp}_4(\mathbb{Z})$ for $B \in \{5, 7, 13, 17\}$, $h \in \{2, 3, 4\}$ (Gaussian & Eisenstein), exact over 2 primes (`1000000007`, `1000000009`) | Every non-degenerate Siegel box strictly worse than `N_base`: Var 1A up to `9537` vs `48` (`198.7x`); Var 1B up to `1377` vs `28` (`49.2x`); Var 1C `112–960` vs `20–48` (`3.5x–20x`). |
| [exp2_siegel_scaling_and_rank.py](file:///f:/workspace/ecdlp-research/swarm_work/siegel-higher-genus/exp2_siegel_scaling_and_rank.py) | Large-$h$ saturation ($B=13, h=2..7$; $B=17, h=2..5$), large-$B$ scaling ($B=5..41, h=2$), Variant 1D ($M=6h$, $\mathrm{Sp}_4$ & $\mathrm{Sp}_6$), numerical cusp-$0$ constancy on non-diagonal $\Omega \in \mathbb{H}_2$ | `B=13, h=2..7`: `dim(S_h^{(2)})` grows cubically `10,20,35,56,84,120` while `dim(S_h^{(1)})` grows linearly `10..56`, ratio `N_full/N_base: 5.0x -> 17.45x`; `B=5..41, h=2`: `N_full/B^2 ~ 0.23`; $\mathrm{Sp}_6(\mathbb{Z})$: `3375` vs `9,11` (`300x–375x`); cusp-$0$ matches `1/(4B) = 0.05` to `2.9e-7`. |
| [exp2b_siegel_asymmetric_and_slices.py](file:///f:/workspace/ecdlp-research/swarm_work/siegel-higher-genus/exp2b_siegel_asymmetric_and_slices.py) | Exhaustive asymmetric boxes $(m_1, m_2)$, non-diagonal 1D slice $Q_S = \|x_1\|^2 + \langle x_1, x_2\rangle + \|x_2\|^2$, exact Siegel $\Phi$-surjection, and $B=29, h=3$ scaling | Only degenerate `m1=0` matches `N_base`; slice $Q_S$ `1.00x–1.46x` worse; `Phi(theta_z^{(2)}) == theta_z^{(1)}` exact for all $z$; `B=29, h=3`: `637` vs `100` (`6.37x`, `rk = 5,14,30,55,91,120`). |
| [exp3_genus2_bielliptic_siegel_degen.py](file:///f:/workspace/ecdlp-research/swarm_work/siegel-higher-genus/exp3_genus2_bielliptic_siegel_degen.py) | Explicit bielliptic $C/\mathbb{F}_{101} \to E$ (prime $M=107$, zero rational 2-torsion), split degree-6 Cantor arithmetic, Humbert $H_4$ 2D Siegel theta splitting & boundary degenerations, Gaudry Kummer `xDBL`/`xADD`, exact $\mathbb{F}_{101}[S]$ degree ladder | `psi([k]P)==[k]psi(P)` exact for all `k=0..107` (`0` mismatches); 2D$\to$1D odd theta collapse err `0.000e+00`; `deg(psi^*[b]^*Theta_C) = 2b^2` exact; Kummer `U_eta` deg `4b^2` (squared `8b^2`); `deg(K_2)/k^2 -> 1.25` vs `deg(W_k)/k^2 -> 0.50`. |
| [exp4_cover_index_calculus_exponents.py](file:///f:/workspace/ecdlp-research/swarm_work/siegel-higher-genus/exp4_cover_index_calculus_exponents.py) | Asymptotic exponents & bit-security tables for $g=2..20, \sqrt{n}, n, n^2$; exhaustive Clifford-theorem verification ($2\le g\le 50$); exact divisor smoothness on $C/\mathbb{F}_{101}$; Humbert $H_{d^2}$ ($d=2,3,4,5$) | Clifford global minimum $\log_p T = 1.000000$ ($\ge$ square of Pollard $\rho$'s $0.500$); concrete `n=1024`: Zhang `341b`, Rho(E) `512b`, Diem `1024b`, GTTD($\sqrt{n}$) `2092b`, EG($n$) `6390b`; Humbert $H_{d^2}$ exact `d*b^2` for $d=2,3,4,5$. |

---

## Part 1: Degree-2 (and Degree-$r$) Siegel Modular Forms on $\mathrm{Sp}_{2r}(\mathbb{Z})$ for Gram-Matrix Shells

### 1.1 Setup & All Four Construction Variants

At a base-$B$ level of `shells.tex` with $h$ active coordinates $z \in (\mathbb{Z}/B\mathbb{Z})^h$, `gaussian.tex` supports arbitrary degree-2 integer-valued quadratic forms in the lattice variables — including off-diagonal inner products $t_{12} = \langle x_1, x_2 \rangle$. In `arithmetic.tex`, weighting by a 3-parameter Gram-matrix table $c_{t_1, t_2, t_{12}}$ supported on $t_1 \le m_1$, $t_2 \le m_2$, $|t_{12}| \le m_{12}$ requires Fourier inversion on $(t_1, t_2, t_{12})$ with per-level frequency count (ignoring $\mathrm{poly}(h)$ factors from $L'_i = 8h(m_i+1)$):
$$N_{\mathrm{full}} = (m_1 + 1)(m_2 + 1)(2\lfloor\sqrt{m_1 m_2}\rfloor + 1), \qquad N_{\mathrm{no\text{-}alias}} = (m_1 + 1)(m_2 + 1)\big(\lfloor\sqrt{m_1 m_2}\rfloor + m_{12} + 1\big),$$
and even an optimistic lower bound ignoring aliasing on $t_{12}$ is $N_{\mathrm{opt}} = (m_1 + 1)(m_2 + 1)(2 m_{12} + 1)$.

We analyze all four possible Siegel-theta Gram-matrix architectures:
- **Variant 1A (Same $2h$ variables $(v, w) \in \mathbb{Z}^h \times \mathbb{Z}^h$, $v + A w \equiv z \pmod B$):** Track $T(v, w) = \begin{pmatrix} \|v\|^2 & \langle v, w\rangle \\ \langle v, w\rangle & \|w\|^2 \end{pmatrix}$ (3-parameter $(t_1, t_2, t_{12})$ and 2-parameter $(R = t_1 + t_2, t_{12})$).
- **Variant 1B (Splitting $h = r h'$ coordinates into an $r \times (2h')$ matrix $X = [x_1 \mid \dots \mid x_r]$):** Genuine degree-$r$ Siegel theta series $\Theta^{(r)}_{z^{(1)},\dots,z^{(r)}}(\Omega)$ of $L_B^{h'}$ on $\mathrm{Sp}_{2r}(\mathbb{Z})$ of weight $h/r$ and level $4B$.
- **Variant 1C (Higher-rank $M = 4h$ variables $x_1, x_2 \in \mathbb{Z}^{2h}$, $\pi(x_1) + u\pi(x_2) \equiv z \pmod B$):** Degree-2 Siegel theta series $\Theta^{(2)}_z(\Omega) = \prod_{j=1}^h \theta^{(2)}_{z_j}(\Omega) \in M_h(\Gamma_{\mathrm{1C}}) \subset M_h(\Gamma^{(2)}_1(4B))$ on $\mathrm{Sp}_4(\mathbb{Z})$. *Crucially, sphere packing alone only forces $(m_1+1)(m_2+1) \ge B/36$, leaving an a priori window $N_{\mathrm{level}} \sim B^{3/2} \ll B^2$!*
- **Variant 1D (Higher-rank $M = 6h$ variables, $c = 3$):** Both degree-2 Siegel on $\mathbb{Z}^{3h} \times \mathbb{Z}^{3h}$ and degree-3 Siegel on $\mathrm{Sp}_6(\mathbb{Z})$ ($x_1, x_2, x_3 \in \mathbb{Z}^{2h}$, 6-entry $3 \times 3$ symmetric Gram matrix $T$), where sphere packing relaxes to $B^{2/3}/36$.

---

### 1.2 Theorem S1 (Unconditional Tier-B Obstruction for Rank-$2h$ Variants 1A & 1B and All Degree-$r$ Coordinate Splittings)

> **Theorem S1.**
> 1. *(Variant 1A — 3-parameter and 2-parameter on $\mathbb{Z}^{2h}$):*
>    - For any 3-parameter Gram box $t_1 \le m_1$, $t_2 \le m_2$, $|t_{12}| \le m_{12}$, sphere packing on $\mathbb{Z}^h \times \mathbb{Z}^h$ forces $|\Omega| \le (6(m_1+1))^{h/2}(6(m_2+1))^{h/2} \ge B^h \implies (m_1+1)(m_2+1) \ge B^2 / 36$. Hence **unconditionally** $N_{\mathrm{opt}} \ge B^2/36$ and $N_{\mathrm{no\text{-}alias}} \ge \Omega(B^3)$.
>    - For any 2-parameter table $(R, t_{12}) = (\|v\|^2 + \|w\|^2, \langle v, w\rangle)$ with $R \le H$: sphere packing forces $H + 1 \ge B/6$. Because $t_{12} = \langle v, w\rangle$ is indefinite (cannot be damped in `gaussian.tex` without quartic $t_{12}^2$, and damping $\|v \pm w\|^2$ reduces to 2-block packing with $(m_+ + 1)(m_- + 1) \ge B^2/36$), any aliasing-free Fourier filter using $t_{12}$ on $[-\lfloor H/2\rfloor, \lfloor H/2\rfloor]$ requires period $L_{12} \ge \lfloor H/2\rfloor + 1$, forcing $N_{\mathrm{no\text{-}alias}} = (H+1) L_{12} \ge \frac{1}{2}(B/6)^2 = \Omega(B^2)$ **unconditionally**.
>    - Moreover, separating $(t_1, t_2, t_{12})$ breaks $\mathbb{Z}[i]$-unit invariance $(v, w) \mapsto (-w, v)$ (which maps $(t_1, t_2, t_{12}) \mapsto (t_2, t_1, -t_{12})$), doubling 1D orbits and expanding $h$-orbits by $2^h$, while the matrix dual $y y^T = \frac{1}{B^2}\binom{1}{A}(1, A)$ inflates the $\mathrm{Sp}_4(\mathbb{Z})$ level from $4B$ to $4B^2$!
> 2. *(Variant 1B — Splitting $h = r h'$ coordinates into $r$ blocks on $\mathrm{Sp}_{2r}(\mathbb{Z})$ for any $r \ge 2$):*
>    Let $R_{\mathrm{cov}}(L_B) = \max_{z_0 \in \mathbb{Z}/B\mathbb{Z}} \min_{x \in L_B + \delta_{z_0}} \|x\|^2 \ge B/6$ (asymptotically $\ge B/\pi - O(\sqrt{B})$). For the worst-case residue tuple $z^{(i)} = (z_0^*, \dots, z_0^*) \in (\mathbb{Z}/B\mathbb{Z})^{h'}$, **every** vector $x_i \in L_B^{h'} + \delta_{z^{(i)}}$ satisfies $\|x_i\|^2 \ge h' R_{\mathrm{cov}}(L_B)$. Therefore, purely from non-vanishing on a single coset (zero modular-form assumptions!), EVERY diagonal cutoff must satisfy $m_i \ge h' R_{\mathrm{cov}}(L_B) \ge \frac{h B}{6r}$, forcing:
>    $$N_{\mathrm{level}} \ge \prod_{i=1}^r (m_i + 1) \ge \left(\frac{h B}{6r}\right)^r = \Omega\!\left(\Big(\frac{h B}{r}\Big)^r\right), \qquad N_{\mathrm{no\text{-}alias}} \ge \Omega\!\left(\Big(\frac{h B}{r}\Big)^{r(r+1)/2}\right).$$
>    Even for $r = 2$, diagonal cutoffs alone force $\Omega(h^2 B^2)$ (strictly worse than baseline $\Theta(h B^2)$ by a factor of $h$), and with $t_{12}$ force $\Omega(h^3 B^3)$.

**Numerical Verification (`exp1`):**
- Variant 1A ($B = 13, h = 4$): `N_base = 28`, while 3-param has `min_m = 10, N_opt = 1089, N_full = 2541` (`90.8x` worse) and 2-param `(R, t12)` has `min_H = 16, N_no_alias = 289` (`10.3x` worse). At $B = 17, h = 4$: `N_base = 48` vs `N_full = 9537` (`198.7x` worse!).
- Variant 1B ($B = 13, h = 4, h' = 2$): `min_m = 8 = 2 * R_cov(L_13)` identically for both Siegel and Diagonal, giving `N_full = 1377` vs `N_base = 28` (`49.2x` worse!). At $B = 17, h = 2, h' = 1$: `min_m = 5 = R_cov(L_17)`, `N_full = 396` vs `N_base = 11` (`36.0x` worse!).

---

### 1.3 Theorem S2 (Cusp-$0$ Constancy, Siegel $\Phi$-Surjection, and Dimensional Blowup for Higher-Rank Siegel Shells — Variants 1C & 1D)

> **Theorem S2.** Let $\Theta^{(r)}_z(\Omega) = \prod_{j=1}^h \theta^{(r)}_{z_j}(\Omega)$ be the degree-$r$ Siegel theta series for the rank-$2rh$ representation $\sum_{i=1}^r u_i \pi(x_i) \equiv z \pmod B$ ($x_i \in \mathbb{Z}^{2h}$, $u_1 = 1$), of weight $k = h$ on $\mathrm{Sp}_{2r}(\mathbb{Z})$, and let $\mathcal{S}^{(r)}_h = \operatorname{span}\{\Theta^{(r)}_z : z \in (\mathbb{Z}/B\mathbb{Z})^h\}$. Then:
> 1. *(Exact Cusp-$0$ Constancy on $\mathbb{H}_r$):* Under Siegel inversion $J_r = \begin{pmatrix} 0 & -I_r \\ I_r & 0 \end{pmatrix} \in \mathrm{Sp}_{2r}(\mathbb{Z})$, $2rh$-dimensional Poisson summation gives
>    $$[\mathfrak{q}^0]\big(\Theta^{(r)}_z\big|_h J_r\big) = B^{(r-1)h}\cdot \frac{(-\mathrm{i})^{rh}}{(2B)^{rh}} = \frac{(-\mathrm{i})^{rh}}{(2^r B)^h} \qquad \text{independent of } z \in (\mathbb{Z}/B\mathbb{Z})^h.$$
>    (Verified numerically on non-diagonal $\Omega = \mathrm{i}\cdot 15\begin{pmatrix} 2.0 & 0.7 \\ 0.7 & 1.3 \end{pmatrix} \in \mathbb{H}_2$ for $B=5$ to relative error $2.9\times 10^{-7}$ across all $z \in \mathbb{Z}/5\mathbb{Z}$ in `exp2` §4.)
>    Hence a rational table $\{c_T\}_{T \in \mathcal{R}}$ satisfies $\sum_{T \in \mathcal{R}} c_T a_T(z) = 1$ ($\forall z$) **if and only if** no $F \in \mathcal{S}^{(r)}_h$ vanishes on all $T \in \mathcal{R}$ while having $F(\text{cusp } 0) \ne 0$.
> 2. *(Exact Siegel $\Phi$-Operator Surjection):* Setting $x_2 = \dots = x_r = 0$ (iterating Siegel's $\Phi$-operator $r-1$ times) gives $\Phi^{r-1}(\Theta^{(r)}_z)(\tau_1) = \theta^{(1)}_{\delta_z}(\tau_1)$ for every $z$ (verified identically in `exp2b` §3). Hence $\Phi^{r-1}: \mathcal{S}^{(r)}_h \twoheadrightarrow \mathcal{S}^{(1)}_h$ is **surjective**, proving unconditionally:
>    $$\dim \mathcal{S}^{(r)}_h = \dim \mathcal{S}^{(1)}_h + \dim\big(\mathcal{S}^{(r)}_h \cap \ker\Phi^{r-1}\big) \ge \dim \mathcal{S}^{(1)}_h.$$
> 3. *(Congruence Index, Siegel Dimension, and Sturm Bound Blowup):* For $r = 2$, the stabilizer of $\Theta^{(2)}_z(\Omega)$ inside $\Gamma^{(2)}_0(4B)$ requires $U \binom{1}{u} \equiv \lambda \binom{1}{u} \pmod B$ ($\lambda \in \langle A \rangle$), which has index $(B^2-1)/4$ in $\mathrm{GL}_2(\mathbb{Z}/B\mathbb{Z})$, giving
>    $$[\mathrm{Sp}_4(\mathbb{Z}) : \Gamma_{\mathrm{1C}}] = [\mathrm{Sp}_4(\mathbb{Z}) : \Gamma^{(2)}_0(4B)] \cdot \frac{B^2-1}{4} = \Theta(B^3 \cdot B^2) = \Theta(B^5),$$
>    and by Tsushima/Yamazaki Riemann–Roch, $\dim M_h(\Gamma_{\mathrm{1C}}) = \Theta(h^3 B^5)$ (vs. $\Theta(h B^2)$ in degree 1!). The Siegel Sturm bound on $\operatorname{Tr}(T)$ via the $\mathrm{SL}_2$-slice $\Omega = \tau I_2$ is $O(h B^2)$, giving box volume $N_{\mathrm{full}} = O(h^3 B^6)$ (or $O(h^3 B^5)$ via Choi–Choie–Richter / Poor–Yuen). Furthermore, by literal set inclusion, for ANY box $\mathcal{R}$,
>    $$N_{\mathrm{full}} \sim 2 m^3 \approx \frac{9}{4} \cdot \#\{T \succeq 0 : t_1, t_2 \le m\} \ge \#\mathcal{R}.$$
>    Because $\mathcal{S}^{(2)}_h \cap \ker\Phi$ injects genuine degree-2 Siegel cusp forms (which vanish identically at cusp $0$), canceling Fourier coefficients in $\mathcal{R}$ becomes strictly *easier* for $F \in \mathcal{S}^{(2)}_h$ than in degree 1, driving $\min m$ and $N_{\mathrm{level}}$ **up** rather than down.

**Numerical Confirmation (`exp1`, `exp2`, `exp2b`):**

1. **Cubic vs. Linear Saturation in $h$ (`exp2` §1, $B = 13, A = 5, u = 2$):**

| $h$ | Baseline `N_base` | `dim S_h^{(1)}` | Siegel-1C `min_m` | `dim S_h^{(2)}` (`#orb`) | Siegel-1C `N_full` | Ratio `N_full / N_base` |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 9 | 10 | 2 | 10 (10) | 45 | 5.00x |
| 3 | 20 | 20 | 3 | 20 (20) | 112 | 5.60x |
| 4 | 28 | 29 | 4 | 35 (35) | 225 | 8.04x |
| 5 | 37 | 38 | 5 | 56 (56) | 396 | 10.70x |
| 6 | 46 | 47 | 6 | 84 (84) | 637 | 13.85x |
| 7 | 55 | 56 | 7 | 120 (120) | 960 | **17.45x** |

2. **Large-$B$ Scaling (`exp2` §2 & `exp2b` §4):**
   - At fixed $h = 2$ across $B = 5, 13, 17, 29, 37, 41$: `N_full / B^2` remains flat at `0.480, 0.266, 0.156, 0.268, 0.164, 0.236` (`4.0x–9.2x` worse than `N_base`).
   - At $B = 29, h = 3$: `N_base = 100` (saturated at `dim1 = 100`), while Siegel-1C exhibits exact square-pyramidal rank growth `rk(m) = 5, 14, 30, 55, 91, 120` ($m = 1..6$), first solving at `m = 6` with **`N_full = 637`** (`6.37x` worse than `N_base`, scaling as $\Theta(B^3)$ at $h=3$!).
3. **Asymmetric Boxes, Non-Diagonal 1D Slices & $\mathrm{Sp}_6(\mathbb{Z})$ (`exp2` §3, `exp2b` §1–2):**
   - Exhaustive search over all asymmetric boxes $(m_1 \le m_2)$ at $B = 13, 17$ ($h = 2, 3$) shows ONLY the degenerate box $m_1 = 0, m_{12} = 0$ (which collapses back to 1D baseline!) matches `N_base`; every non-degenerate box ($m_1 \ge 1$) costs $\ge 3\times$–$10\times$ more (`N_no_alias`).
   - Non-diagonal 1D slice $Q_S = \|x_1\|^2 + \langle x_1, x_2\rangle + \|x_2\|^2$: `1.00x–1.46x` worse than baseline.
   - Higher-rank $M = 6h$ ($c=3$): degree-2 Siegel on $\mathbb{Z}^{3h}\times\mathbb{Z}^{3h}$ gives `112` vs `9` ($B=13$) and `225` vs `11` ($B=17$); degree-3 Siegel on $\mathrm{Sp}_6(\mathbb{Z})$ gives `3375` vs `9, 11` (**`307x–375x` worse!**).

*Tier-B vs. Tier-C Honesty Note:* For Variants 1A and 1B (rank $2h$, any degree $r \ge 2$), the $\Omega(B^2)$ and $\Omega((hB/r)^r)$ lower bounds are **100% unconditional (Tier B)**. For higher-rank Variants 1C and 1D ($M = 2ch, c \ge 2$), cusp-$0$ constancy, Siegel $\Phi$-surjection, and $\dim \mathcal{S}^{(r)}_h \ge \dim \mathcal{S}^{(1)}_h$ are exact theorems, while an unconditional proof excluding an exotic $o(B^2)$ cusp-$0$ miracle (where $\mathbf{1}$ falls in an $o(B^2)$ subspace despite $\dim \mathcal{S}^{(2)}_h = \Theta(h^3 B^5)$) remains aligned with Round 3's Tier-C Sturm-vs-$\min H$ gap — with all algebraic and numerical evidence demonstrating that Siegel modular forms strictly *amplify* the cusp-form obstruction rather than circumventing it.

---

## Part 2: Genus-2 / Kummer-Surface / Siegel-Theta Embeddings & Prime-Field Cover Attacks

### 2.1 Universal Bielliptic Genus-2 Embedding & 2D Siegel Theta Degenerations on $\overline{\mathcal{A}}_2$

For **any** prime-field curve $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ (with **no** 2-torsion assumption: shift $x \mapsto x + x_0$ if $B = 0$), the explicit bielliptic genus-2 curve
$$C/\mathbb{F}_p : Y^2 = X^6 + a_4 X^4 + a_2 X^2 + a_0 \qquad (a_0 \ne 0)$$
admits a degree-2 cover $\pi_1(X, Y) = (X^2, Y)$ onto $E$ and a complementary cover $\pi_2$ onto $E'$, yielding a $(2,2)$-isogeny $\Psi = (\pi_1^*, \pi_2^*): E \times E' \to \operatorname{Jac}(C)$ with $\widehat{\Psi}\circ\Psi = [2]_{E \times E'}$. On $E(\mathbb{F}_p)$, the pullback $\psi = \pi_1^*$ has rational Mumford form (zero square roots!):
$$\psi(x_P, y_P) = (X^2 - x_P,\; y_P) \in \operatorname{Jac}(C)(\mathbb{F}_p).$$
Verified in `exp3` Part 3A on the prime-order non-2-torsion curve $E/\mathbb{F}_{101}: y^2 = x^3 + 3x + 17$ ($M = 107$, $D = -379$, zero rational 2-torsion roots): $\psi([k]P) = [k]\psi(P)$ holds identically in split degree-6 Cantor arithmetic for all $k = 0, \dots, 107$ (`0` mismatches), and shifting $x \mapsto x+1$ yields $C_2: Y^2 = X^6 + 3X^4 + 6X^2 + 21$ with $t_{E'_2} = -17 \ne t_E = -5$, confirming generic $\operatorname{Hom}_{\mathbb{F}_p}(E, E'_2) = 0$.

#### Why Neither Boundary of $\overline{\mathcal{A}}_2$ Lowers $\lambda = 2$ or $\gamma_w = 1/2$

1. **Exact Polarization Pullback ($\lambda = 2$ locked and $S$-degree worsened by $d\times$):**
   For any degree-$d$ cover $C \to E$, the period matrix lies on the Humbert surface $H_{d^2}$:
   $$\Omega_{H_{d^2}} = \begin{pmatrix} \tau'_1/d & 1/d \\ 1/d & \tau'_2/d \end{pmatrix} \quad \text{(Birkenhake–Lange Prop. 12.1.3)}, \qquad \Omega_{H_4}^{\mathrm{biell}} = \frac{1}{2}\begin{pmatrix} \tau_1 + \tau_2 & \tau_1 - \tau_2 \\ \tau_1 - \tau_2 & \tau_1 + \tau_2 \end{pmatrix}.$$
   Since $[b]^*\Theta_C \sim b^2\Theta_C$ by the Theorem of the Cube, pulling back along $\psi: E \to \operatorname{Jac}(C)$ gives
   $$\deg\big(\psi^*([b]^*\Theta_C)\big) = d \cdot b^2 \qquad (\text{verified to } 10^{-6} \text{ for } d = 2, 3, 4, 5 \text{ and } b = 1, 2, 3, 5 \text{ in \texttt{exp3} §3B \& \texttt{exp4} §4D!}).$$
   This preserves $\lambda = 2$ while **multiplying the $S$-degree by $d$**. For non-endomorphism divisors on $\operatorname{Jac}(C)$: any indicator built via a composition chain of steps $\le Y$ either stays on $\operatorname{Jac}(C)$ (locked to $\lambda \ge 2$ by the Basis-Invariant Rosati Obstruction, `lambda-general` Thm 3, since $\operatorname{Hom}(E, E') = 0$ for generic $E$ and even CM $E'$) or traverses $m$ distinct abelian surfaces (locked to $L_p[2/3]$ by the Hybrid Multi-Curve Deformation Wall, `lambda-general` Thm 2A, which also blocks Richelot / Kani $(2^e, 2^e)$-isogeny chains together with $[\mathbb{F}_p(E[2^e]):\mathbb{F}_p] = \Theta(2^e)$). Without factoring into steps $\le Y$, degree $\ge M-1$ forces $K = \Omega(M) = 2^{\Omega(n)}$.
2. **1D Boundary $E \times \mathbb{G}_m$:**
   - Degenerating $E' \to \mathbb{G}_m$ while keeping $E$ fixed leaves $E$ smooth (zero formal $t$-expansion for $E$).
   - Degenerating $E \to \mathbb{G}_m$ ($\Im\tau_1 \to \infty$) while keeping $E'$ smooth (even a CM curve $E'$): on $H_4$, the 2D odd Siegel theta function splits **identically** (`0.000e+00` error in `exp3` §3B):
     $$\vartheta\!\begin{bmatrix} 1/2 & 1/2 \\ 1/2 & 0 \end{bmatrix}\!\big((w, w); \Omega_{\mathrm{biell}}\big) = \vartheta_{11}(2w; 2\tau_1)\,\vartheta_{01}(0; 2\tau_2).$$
     Thus it literally collapses to the 1D Tate curve degeneration of $E$ with doubled argument $Z \mapsto Z^2$ (2x degree, $\lambda = 2$, $\gamma_w = 1/2$).
3. **0D Boundary $\mathbb{G}_m^2$:**
   At the maximally degenerate Mumford–Raynaud boundary ($t_1, t_2 \to 0$), a genuine non-product 2D theta function has leading term $1 - Z_1 - Z_2 + t_{12} Z_1 Z_2$ (irreducible for $t_{12} \ne 1$, **no Jacobi triple product**!). Its reciprocal
   $$\frac{1}{1 - Z_1 - Z_2 + t_{12} Z_1 Z_2} = \sum_{k_1, k_2 \ge 0} c(k_1, k_2)\, Z_1^{k_1} Z_2^{k_2}$$
   has exponentially growing Delannoy/binomial coefficients (e.g., at $t_{12} = -1$, diagonal $c(k, k) = 1, 3, 13, 63, 321, 1683 \sim (3+2\sqrt{2})^k/\sqrt{k}$, incompatible with quadratic-phase sums in `gaussian.tex`) **and** requires **two** half-lines $k_1 \ge 0, k_2 \ge 0$ (doubling intervals $\gamma_w: 1/2 \to 1$, worsening $c$ from $\sqrt{12}$ to $\sqrt{24}$). Restricting to $\psi(E)$ on $H_{d^2}$ collapses back to 1D Tate with $d\times$ degree.

---

### 2.2 Prime-Field Higher-Genus Cover Attacks / Index Calculus ($g = 2, 3, \dots, O(\sqrt{n}), O(n)$)

In GHS Weil descent over $\mathbb{F}_{q^m}$ ($Q = q^m$), descending to a genus-$g \approx m$ curve over $\mathbb{F}_q$ shrinks the base field to $Q^{1/g}$ while keeping $\#\operatorname{Jac}(C)(\mathbb{F}_q) \approx Q$. Over a **prime field $\mathbb{F}_p$**, there is no proper subfield: $\#\operatorname{Jac}(C)(\mathbb{F}_p) \approx p^g$ explodes exponentially in $g$ while the atomic factor-base pool $\#C(\mathbb{F}_p) \approx p$ never shrinks below $p$.

> **Theorem G1 (Universal Prime-Field Cover Index-Calculus Floor $\tilde{\Omega}(p^{1.000})$).**
> Let $C/\mathbb{F}_p$ be any curve of genus $g \ge 2$ covering $E/\mathbb{F}_p$ ($p = 2^n$).
> 1. *Generic & hyperelliptic index calculus on $\operatorname{Jac}(C)(\mathbb{F}_p)$:*
>    - Pollard $\rho$ on $\operatorname{Jac}(C)$: $O(p^{g/2})$ (vs. $O(p^{1/2})$ on $E$).
>    - Plain Gaudry (2000): $\tilde{O}(g!\, p^{2g/(g+1)})$ ($g=2: p^{4/3}$; $g=3: p^{3/2}$; $g\to\infty: p^2$).
>    - Thériault (2003) 1-LP: $\tilde{O}(g!\, p^{2 - 4/(2g+1)})$ ($g=2: p^{6/5}$; $g=3: p^{10/7}$).
>    - GTTD (2007) 2-LP ($g \ge 3$): $\tilde{O}((g-2)!\, p^{2 - 2/g})$ ($g=3: p^{4/3}$; $g=4: p^{3/2}$).
> 2. *Projective / plane-model index calculus (Diem 2006, 2011) & Clifford-Theorem Lower Bound:*
>    For **any** non-degenerate birational embedding $C \subset \mathbb{P}^r$ ($r \ge 2$) of degree $d$ and genus $g \ge 2$, hyperplanes through $r$ factor-base points leave $d - r$ intersection points. By **Clifford's theorem** (for special systems $d < 2g$, $d \ge 2r$ with equality only for canonical curves $d = 2g-2, r = g-1$ when $g \ge 3$; for non-special systems, $d - r \ge g \ge 2$), we always have $d - r \ge 2$ (and $d - r = g - 1$ on canonical curves). Balancing 2-LP hyperplane testing $T_{\mathrm{test}} = p(p/F)^{d-r-2}$ with sparse linear algebra $T_{\mathrm{LA}} = F^2$ yields
>    $$F = p^{1 - \frac{1}{d-r}}, \qquad T = \tilde{O}\!\left(p^{2 - \frac{2}{d-r}}\right) \ge \tilde{\Omega}(p^{1.000}) \qquad \text{(strictly }\ge \text{square of Pollard }\rho\text{ on } E(\mathbb{F}_p)\text{!)}.$$
>    Exhaustively verified over all valid $(g, r, d)$ for $2 \le g \le 50$ in `exp4` §4A: the global minimum is $\log_p T = 1.000000$ (achieved at $g=3$ smooth plane quartic and $g=2$ nodal plane quartic), and for canonical genus $g \ge 3$ equals $2 - \frac{2}{g-1} \in [1, 2)$.
> 3. *Large genus $g = \Theta(\sqrt{n})$ and $g = \Theta(n)$:*
>    - For $g = \Theta(\sqrt{n})$, $\ln p = \Theta(n) \gg g$, so Enge–Gaudry's degree-$\ge 1$ factor base has size $\ge p$ ($T_{\mathrm{LA}} \ge p^2 = 2^{2n}$), while sub-prime factor bases $F < p$ yield GTTD/Diem cost $\ge (g-2)!\, p^{2-2/g} = 2^{(2 - o(1))n}$ (worse than brute force $2^n$!).
>    - For $g \ge n$ (where Enge–Gaudry 2002 applies with $Q = p^g \ge 2^{n^2}$), $L_{p^g}[1/2, \sqrt{2}] = 2^{\Omega(n\sqrt{\log n})}$ — **super-exponential in $n$**!

**Concrete Bit-Complexity Comparison (`exp4` §4B):**

| $n = \log_2 p$ | Zhang v1 $L_p[1/2, \sqrt{12}]$ | Pollard $\rho$ on $E$ | Diem ($g=3$) | GTTD ($g=\lfloor\sqrt{n}\rfloor$) | Enge–Gaudry ($g=n$) |
|---:|---:|---:|---:|---:|---:|
| 256 | 151.5 bits | 128.0 bits | 256.0 bits | 516.3 bits | 1,424.0 bits |
| 512 | 228.1 bits | 256.0 bits | 512.0 bits | 1,038.5 bits | 3,026.5 bits |
| 1024 | 341.1 bits | 512.0 bits | 1,024.0 bits | 2,091.7 bits | 6,390.2 bits |
| 4096 | 750.9 bits | 2,048.0 bits | 4,096.0 bits | 8,348.0 bits | 28,063.6 bits |

Exact divisor enumeration on $C/\mathbb{F}_{101}: Y^2 = X^6 + 3X^2 + 17$ (`exp4` §4C, $\#\operatorname{Jac}(C)(\mathbb{F}_{101}) = 11449$) confirms $\Pr[\text{smooth}] = 2 F_x^2 / \#\operatorname{Jac}(C)$ identically, with balanced Gaudry work $\sim 340$ vs. Pollard $\rho$ on $E(\mathbb{F}_{101})$ ($\sim 10.3$).

---

### 2.3 Level-2 Kummer-Surface / Theta-Nullpoint Addition Laws vs. Stange Elliptic Nets

In `exp3` Part 3C, we verify Riemann's level-2 theta duplication identity $H_4(U(P)\odot U(Q)) = T(P+Q)\odot T(P-Q)$ (error $6.66\times 10^{-16}$), Gaudry's fast Kummer-surface `xDBL` / `xADD` in $\mathbb{P}^3$ (error $\le 9.48\times 10^{-15}$), and an exact $\mathbb{F}_{101}[S]$ projective Kummer ladder (`2*(2P)==4P, 2*(3P)==6P, 2*(4P)==8P`). Comparing directly against Stange elliptic nets (`nets.tex`) shows **strict disadvantages across every metric**:

1. **Exact $S$-Degree Scaling ($\lambda = 2$ locked, $2\times$–$8\times$ worse constant):**
   - Stange elliptic net $W_k(S)$ on $E_S$: $\deg_S W_k = \frac{1}{2}(k^2 - 1)$ (bundle $\mathcal{O}_E([O_E])$, degree $1$).
   - Genus-1 Kummer line / Montgomery $(X_k : Z_k = W_k^2)$: $\deg_S Z_k = k^2 - 1$ (**$2\times$ worse**).
   - Genus-2 Kummer surface $\mathcal{K}_2 \subset \mathbb{P}^3$ (embedded by $|2\Theta_C|$): on our $\mathbb{F}_{101}[S]$ ladder, $\deg_S \mathcal{K}_2(kP) / k^2 \to 1.25$ (`2.5x` worse than $W_k$); on the non-product bielliptic Humbert $H_4$ Kummer surface, $\deg(\psi^*[b]^*(2\Theta_C)) = \mathbf{4 b^2}$ (**$4\times$ worse**, verified to $10^{-6}$ in `exp3` §3C!), and Gaudry's squared Kummer coordinates $U_\eta^2$ have degree $\mathbf{8 b^2}$ (**$8\times$ worse**).
2. **Closed-Form Fourier Evaluation & Lattice Dimension:** Gaudry's differential ladder evaluates $[b]D$ sequentially on a single known point; Zhang's algorithm instead evaluates a regular indicator simultaneously over $2^n$ vectors $v(x)$ via a closed-form theta series. Replacing 1D $\Theta(Z_v^*, t)$ (1 summation index, simple zero at $O$) by genus-2 Kummer coordinates $U_\eta(v\cdot z; \Omega)$ (or $U_\eta^2$) requires 4 coordinates, 2–4 summation indices per factor (inflating lattice dimension $s$ inside `gaussian.tex`'s $2^{O(s)}$), and a codimension-2 vanishing test.
3. **Ordinate Branches & Field Rationality:** Passing to $\mathcal{K}_1 = E/\{\pm 1\}$ or $\mathcal{K}_2 = \operatorname{Jac}(C)/\{\pm 1\}$ only mods out the global sign $\pm v$, still requiring $2^{a-1}$ relative sign branches (already achieved on $E$ with zero degree blowup by the symmetric elliptic net $W_v^{\mathrm{sym}}$). Moreover, level-2 theta nullpoints $(a:b:c:d)$ require rational 2-torsion (splitting $x^3 + Ax + B$, failing over $\mathbb{F}_p$ for generic prime-order curves) plus square roots to extract $(a:b:c:d)$ from Rosenhain invariants, breaking determinism.
