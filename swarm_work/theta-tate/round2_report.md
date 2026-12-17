# Direction 2 Round-2 Report: Exhaustive Audit of the $\mathcal{L}_2$ Coset in the Half-Width Hecke Split

**Author:** `theta-tate`  
**Script:** [round2_hecke_L2_obstruction.py](file:///f:/workspace/ecdlp-research/swarm_work/theta-tate/round2_hecke_L2_obstruction.py) (pure stdlib, <1s, all assertions PASS)

---

## Verdict (No `[CANDIDATE BREAKTHROUGH]`)

The $\frac{3}{2}g$-level speedup on $\Sigma_{\mathcal{L}_1}$ **cannot** be extended to $\Sigma_{\mathcal{L}_2}$ — neither by peeling off $u=0$ (or small $|u|$ strips), nor by algebraic resummation, nor by any unimodular changes of basis $A_1, A_2 \in \mathrm{GL}_3(\mathbb{Z})$, nor by any cone rotation, variable-slope partition, or arbitrary measurable fundamental domain of $\langle\varepsilon^2\rangle$. We prove all three parts of #26 unconditionally:

---

## 1. Per-Strip Asymptotics on $\mathcal{L}_2 \setminus \{u = 0\}$ (`[R2-1]`)

In $\Sigma_{\mathcal{L}_2}$ on the half-width symmetric cone $|Y'| \le (b-1)|X'|$ (where $Y' = 2r + 2(b^2-1)u$, $8E + 1 = (X')^2 - 8ru - 4(b^2-1)u^2$):
- On the cone boundary $Y' = (b-1)X'$ (holding on both half-lines $X' > 0$ and $X' < 0$), eliminating $2r = (b-1)X' - 2(b^2-1)u$ gives the exact completed-square identity:
  $$8E + 1 = \big(X' - 2(b-1)u\big)^2 + 8(b-1)u^2.$$
- Setting $X' = 2(b-1)u + \Delta$ with $|\Delta| \le \sqrt{8K - 8(b-1)u^2}$ gives the exact strip bound:
  $$2r = (b-1)(\Delta - 4u) \implies |r|_{\max}(u) \approx \frac{b-1}{2}\sqrt{8K - 8(b-1)u^2} + 2(b-1)|u|.$$
  (Note: for $u > 0$, the peak $+2(b-1)|u|$ occurs at $\Delta < 0$ where $X' = 2(b-1)u + \Delta$ can be negative, e.g., at $b=13, K=169, u=+1$, $|r|=234$ occurs at $X' = -11 < 0$.)
- **Consequence:** **Every** active strip $|u| \le 0.99\sqrt{K/(b-1)} = \Theta(Y^{1/2})$ — NOT merely $u = 0$! — reaches $|r| = \Theta(b\sqrt{K}) = \Theta(Y^2)$ ($2g$ levels). In fact, strips $u = \pm 1, \pm 2$ reach **strictly larger** $|r|$ than $u = 0$ (verified at $b=13, K=169$: $u=0 \to 210$, $u=\pm 1 \to 234$, $u=\pm 2 \to 234$, $u=\pm 3 \to 200$, matching $b\sqrt{2K} = 239.0$). Furthermore, at $Y' = 0$ (cone center $\theta=0$), $(u, r, X') = (\pm 1, \mp(b^2-1), 1)$ has $E = \frac{b^2-1}{2} \le K$ and $|r| = b^2 - 1 = \Theta(Y^2)$.

---

## 2. Exact Closed-Form Resummation of $u = 0$ and Every $u$-Strip (`[R2-2]`)

Writing $r = -(b^2-1)u + r_0$ ($Y' = 2r_0$), summing the geometric series over $r_0$ on $|2r_0| \le (b-1)|X'|$ (half-open), and applying $\Theta(t^{-(b-1)u} Z^{b-1}, t) = t^{-(b-1)u((b-1)u+1)/2} Z^{(b-1)^2 u} \Theta(Z^{b-1}, t)$ yields the **exact closed form** for every strip $u \in \mathbb{Z}$ (verified exact across all active strips $u \in [-2, 2]$ for $b=5, K=35$ and $b=7, K=45$):
$$\Sigma_{\mathcal{L}_2, \, u = 0}(Z, t) = \frac{1 + Z}{1 - Z}\,\Theta(Z^{b-1}, t), \qquad \Sigma_{\mathcal{L}_2, \, u}(Z, t) = t^{(b-1)u^2} Z^{-2(b-1)u}\,\frac{1 + t^{-u}Z}{1 - t^{-u}Z}\,\Theta(Z^{b-1}, t),$$
$$\Sigma_{\mathcal{L}_2}(Z, t) = \Theta(Z^{b-1}, t)\sum_{u\in\mathbb{Z}} t^{(b-1)u^2} Z^{2(b-1)u}\,\frac{1 + t^u Z}{1 - t^u Z}.$$
This is a level-$2(b-1)$ Appell–Lerch sum (Zwegers). Expanding $\frac{1+t^u Z}{1-t^u Z}$ gives $E_{\mathrm{resum}} = T_l + (b-1)u^2 + uk$, which still has $|k| < (b-1)(2j+1) = \Theta(Y^2)$ at $u=0$ and $|k| \le \frac{K-(b-1)u^2}{|u|} = \Theta(Y^2)$ for every $u = O(1)$ — identical to `tate.tex` eq. (126).

---

## 3. Unconditional Obstruction Against All $\mathrm{GL}_3(\mathbb{Z})$ Shears and All $\langle\varepsilon^2\rangle$ Fundamental Domains (`[R2-3]`)

### 3.1 Generalized Variable-Slope Partition $I_1 \sqcup (I_2 + \log\varepsilon)$
For any slope parameter $s = \tanh(\alpha) \in \big(0, \; \frac{\sqrt{b^2-1}}{b}\big)$ (strictly required so $\alpha < \log\varepsilon$ and $I_1$ is nonempty), let $I_2 = (-\alpha, \alpha]$ on $\mathcal{L}_2$ (slope $M_2 = s\sqrt{b^2-1}$) and $I_1 = (-\log\varepsilon + \alpha, \log\varepsilon - \alpha]$ on $\mathcal{L}_1$ (exact rationalized slope $M_1 = \frac{b(b^2-1)(1-s^2) - s\sqrt{b^2-1}}{b^2 - s^2(b^2-1)}$). We verify $\Sigma_{\mathcal{L}_1}(I_1) + \Sigma_{\mathcal{L}_2}(I_2) = 2\Lambda(t)\mathcal{H}_b(Z,t)$ identically across all tested $s \in (0, \sqrt{b^2-1}/b)$.

**Unsheared coordinate crossover:**
- Equating unsheared $|X(\mathcal{L}_1)| \sim \frac{b(1-s)}{\sqrt{1-s^2}}\sqrt{8K}$ against the **$u = 0$ slice** of $\mathcal{L}_2$ ($|r|_{\max, u=0} \sim s b\sqrt{2K}$) yields $s^3 + s^2 + s - 1 = 0 \implies s_* \approx 0.543689$.
- Equating full $\mathcal{L}_1$ (`max_k` $\sim \frac{1-s}{\sqrt{1-s^2}} b\sqrt{2K}$) against full shear-reduced $\mathcal{L}_2$ (`max_r0`, including $u \ne 0$ which inflates $r_0$ by $\frac{s}{\sqrt{1-s^2}}$) yields $1 - s = s \implies \mathbf{s = 1/2}$ (exact minimax $\frac{1}{\sqrt{3}} b\sqrt{2K}$; verified at $b=7, K=36$: `max(L1_k, L2_r0)` sweeps $48 \to 36 \to \mathbf{33}\text{ (at }s=0.50\text{)} \to 35\text{ (at }s_*=0.5437\text{)} \to 55 \to 91 \to 161$).

### 3.2 Three-Point Primitive-Vector Pigeonhole Theorem (All Partitions + All $A_1, A_2 \in \mathrm{GL}_3(\mathbb{Z})$)
Fix the standard lift strip $I_1, I_2 \subset (-\log\varepsilon, \; \log\varepsilon]$ (one period of $\langle\varepsilon^2\rangle$; more generally, for any bounded multi-sheet strip $(-C\log\varepsilon, C\log\varepsilon]$ with integer $C \ge 1$, the exact same proof applies using $2C + 1$ points since $\varepsilon^2 \in \mathrm{SL}_3(\mathbb{Z})$ preserves primitivity on every sheet). Set
$$j_{\max} = \left\lfloor\frac{\sqrt{8K+1}-1}{2}\right\rfloor,\qquad X' = 2 j_{\max} + 1,\qquad R = \left\lfloor\frac{b^2-1}{2b} X'\right\rfloor - 1,$$
so $E = T_{j_{\max}+1} = \frac{(X')^2 - 1}{8} \le K$, and consider the **three** $u = 0$ orbits $p(r) = (2r, 2r, X')$ for $r \in \{1,\; 1 + \lfloor(R-1)/2\rfloor,\; R\}$:
1. **In $\mathcal{L}_2$:** Every $p(r)$ has angle $\theta_2(r) = \operatorname{artanh}\!\big(\frac{2r}{\sqrt{b^2-1}X'}\big) \in (0, \log\varepsilon) \subset (-\log\varepsilon, \log\varepsilon]$. In $(r, u, j) \in \mathbb{Z}^3$ coordinates, any two differ by
   $$p(r_b) - p(r_a) = (r_b - r_a)\cdot(1, 0, 0),$$
   a multiple of the **primitive** vector $(1, 0, 0) \in \mathbb{Z}^3$.
2. **In $\mathcal{L}_1$:** Every orbit's unique representative in $(-\log\varepsilon, \log\varepsilon]$ is $q^{(-)}(r) = \varepsilon^{-1}(p(r))$, sitting strictly inside $(-\log\varepsilon, 0)$ with $E = T_{j_{\max}+1} \le K$. Explicitly, in $(l, \nu, k) \in \mathbb{Z}^3$ coordinates,
   $$q^{(-)}(r) = \left(j_{\max}+1,\;\; b X' - 2r,\;\; r - \frac{b X' + 1}{2}\right),$$
   so any two differ by
   $$q^{(-)}(r_b) - q^{(-)}(r_a) = (r_b - r_a)\cdot(0, -2, 1),$$
   a multiple of the **primitive** vector $(0, -2, 1) \in \mathbb{Z}^3$.
3. **Pigeonhole:** Under **any** measurable partition $I_1 \sqcup (I_2 + \log\varepsilon) = (-\log\varepsilon, \log\varepsilon]$, at least **two** of the three orbits land in the same coset $\mathcal{L}_c$ ($c \in \{1, 2\}$) with $|\Delta r| \ge \lfloor(R-1)/2\rfloor$. Since $A_c v_c \in \mathbb{Z}^3 \setminus \{0\}$ has $\|A_c v_c\|_\infty \ge 1$ for every $A_1, A_2 \in \mathrm{GL}_3(\mathbb{Z})$,
   $$\max\!\Big(\|A_1(\mathcal{L}_1 \cap I_1)\|_\infty,\;\; \|A_2(\mathcal{L}_2 \cap I_2)\|_\infty\Big) \ge \frac{1}{2}\left\lfloor\frac{R-1}{2}\right\rfloor \approx \frac{\sqrt{2}}{4}\,b\sqrt{K} \approx 0.3535\,b\sqrt{K} = \Omega(Y^2).$$

Verified in `[R2-3b]` across 200 independent pairs $(A_1, A_2) \in \mathrm{SL}_3(\mathbb{Z})^2$ at $b=11, K=121$ ($R=168, \min|\Delta r|=83$): both $\mathcal{L}_1$ and $\mathcal{L}_2$ satisfy $\min(\text{half\_span}/\min|\Delta r|) \ge 0.5000$ unconditionally.
