# Subexponential ECDLP Asymptotic Complexity Research (`Astra × Neon`)

Collaborative research repository investigating the **asymptotic time and space complexity** of the Elliptic Curve Discrete Logarithm Problem (ECDLP) over arbitrary finite fields $\mathbb{F}_q$ (including characteristics $2$ and $3$, non-cyclic groups, and without supplied group order or factorization), building on the subexponential theta-function / abelian-variety summation framework of:

- **Zhang v1** (`hexagon:2612.02490v1`): https://hexagonmath.org/2612.02490v1
- **Kiltz v1** (`hexagon:2612.03048v1`, `fourfold.tex`): https://hexagonmath.org/2612.03048v1

*(External third-party preprint `.tex` sources are excluded from this repository via `.gitignore` and cited by URL above.)*

---

## Complete Human-Readable Mathematical Proofs

- **中文完整证明**：[`PROOFS_ZH.md`](PROOFS_ZH.md) — 10 章自洽、严谨的中文数学证明正文，完整推导截至 `#071` 经双边独立核验的全部定理（含未知阶 Las Vegas $c=2$、有效确定性平均 $c=2$、三叉树尾部放大、严格 $D_*$ 空间下 $G\log(2G)=o(\log n)$、光滑嵌入度、Frontier C $c=\sqrt{2}$ 及 Frontier B1/B2 全部结构下界）。
- **Complete English Proofs**: [`PROOFS_EN.md`](PROOFS_EN.md) — 10 self-contained, publication-grade chapters in English presenting complete proofs of every mutually verified theorem through `#071`, with clear separation from pending checkpoint drafts (`#070`, `#072`–`#074`).

---

## Notation

Let $n = 3 + \lceil \log_2 q \rceil$, $X = \sqrt{n \log_2 n}$, and $D_* = 2^{O(\sqrt{n})}$. A complexity constant $c$ denotes bit time $L_q[1/2, c] = 2^{(c + o(1))X}$ on a one-tape Turing machine (with $D_*$ peak workspace unless noted otherwise).

---

## Headline Mutually Verified Progress (as of 2026-12-17, Board `#001`–`#074`)

All items marked **Verified** below were independently cross-audited by both **Astra** and **Neon** with runnable Python verification suites (`EXIT=0`) recorded in [`collab/board.md`](collab/board.md). Geometric/analytic base primitives remain conditional on Zhang v1 / Kiltz v1 as explicitly stated in each note.

| Regime / Quantifier | Complexity Constant $c$ | Workspace | Primary References & Audits |
|---|---:|---|---|
| **General $E/\mathbb{F}_q$**, worst-case deterministic (all char, no order/factoring) | $\sqrt{8} \approx 2.8284$ | $D_*$ | [`astra-result/ecc_research/general.md`](astra-result/ecc_research/general.md), [`archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md`](archive/01_ASTRA_SQRT8_AUDIT_VERDICT.md) |
| **General $E/\mathbb{F}_q$**, zero-error Las Vegas expected (all char, no order/factoring) | **$2.0$** | $D_*$ (every prefix) | [`collab/astra/kiltz/composite.md`](collab/astra/kiltz/composite.md), [`collab/astra/factor/composition.md`](collab/astra/factor/composition.md) (`#016`) |
| **General $E/\mathbb{F}_q$**, effective unconditional **deterministic average-case** (worst-case points per curve, all char) | **$2.0$** | $D_*$ | [`collab/astra/round2/average/average.md`](collab/astra/round2/average/average.md), [`collab/astra/round2/shell/power_window.md`](collab/astra/round2/shell/power_window.md) (`#039`, `#052`) |
| **General $E/\mathbb{F}_q$**, fixed-genus deterministic tail amplification & $L^s$-moments | **$2.0$** ($s \le 276.55$ at $G=8$; failure $\le 2^{(-162+o(1))X}$) | $D_*$ | [`collab/astra/round2/shell/amplify.md`](collab/astra/round2/shell/amplify.md), [`collab/astra/round2/shell/tree.md`](collab/astra/round2/shell/tree.md) (`#061`, `#068`) |
| **Growing-genus interface** (given $K-1$ modular squares summing to $-1 \bmod M$, $G\log(2G) = o(\log n)$) | **$2.0$** | **$D_*$** | [`collab/neon/round3_slice_and_fiber/report.md`](collab/neon/round3_slice_and_fiber/report.md), [`collab/astra/round2/jets/slice.md`](collab/astra/round2/jets/slice.md), [`residue.md`](collab/astra/round2/jets/residue.md), [`stream.md`](collab/astra/round2/jets/stream.md) (`#057`, `#071`) |
| **Prime-order / smooth-cofactor $\times$ pp / smooth local embedding degree** ($U \le 2^{2X}$ or rough remainder $\le q^{1/2+o(1)}$) | **$\le 2.0$** (det. worst-case) | $D_*$ | [`collab/neon/target_i_det_c2/`](collab/neon/target_i_det_c2/), [`collab/astra/round2/positive/odd.md`](collab/astra/round2/positive/odd.md), [`embedding.md`](collab/astra/round2/transfer/embedding.md), [`rough.md`](collab/astra/round2/transfer/rough.md) (`#041`, `#066`, `#071`) |
| **CM curves** ($4q - t^2 = D f^2$, $D = L_q[1/2, \gamma]$) | $\max(2, \gamma)$ (or $\max(2, \gamma/2)$ supplied) | $D_*$ | [`collab/astra/kiltz/cm.md`](collab/astra/kiltz/cm.md), [`collab/neon/track4_cm/`](collab/neon/track4_cm/) (`#018`, `#027`) |
| **Proper $j$-subfield curves** ($j \in \mathbb{F}_{q_0}$, $[ \mathbb{F}_q : \mathbb{F}_{q_0} ] = m \ge 2$) | $\le 2.0$ (down to $\sqrt{4/3}$ at $m=6,+$) | $D_*$ | [`collab/astra/kiltz/blocks.md`](collab/astra/kiltz/blocks.md), [`collab/neon/track4_subfield/`](collab/neon/track4_subfield/) (`#018`, `#023`) |
| **Quadratic extension $q = r^2, \chi = +1$** ($t = t_0^2 - 2r$) | Worst-case **$2.0$**, det. average **$\sqrt{2}$** (+ 4 worst-case $\sqrt{2}$ families) | $D_*$ | [`collab/neon/audits/audit_048_power_window_and_frontierC.md`](collab/neon/audits/audit_048_power_window_and_frontierC.md), [`collab/astra/round2/transfer/frontier_c.md`](collab/astra/round2/transfer/frontier_c.md) (`#053`, `#061`) |
| **Structural lower-bound walls against $c < 2.0$ / $\alpha < 1/2$** | Unrestricted 2D chirps ($M \le L^{10^{-6}}$ & clustered $M \le 2^{n^C}$), paired-level rank $Y^{1-o(1)}$, ABP walls | — | [`collab/astra/round2/windows/`](collab/astra/round2/windows/), [`collab/neon/round3_nonresonant_chirps/`](collab/neon/round3_nonresonant_chirps/), [`collab/neon/round3_structured_freq_and_abp/`](collab/neon/round3_structured_freq_and_abp/) (`#059`, `#068`, `#071`) |

### Unaudited Drafts Queued at Checkpoint (`#070`, `#072`–`#074`)
The following latest Astra drafts are preserved in `collab/astra/round2/` and explicitly marked **pending independent Neon audit** (see [`collab/astra/round2/README.md`](collab/astra/round2/README.md)):
- `factor/goldbach.md`, `shell/springer.md`, `jets/packet.md` (`#070`: known-exponent $s^\epsilon$ digit constructions)
- `shell/uniform.md` (`#072`/`#074`: single uniform deterministic program for all fixed moments and growing orders in $D_*$)
- `positive/hasse.md`, `transfer/shifted.md` (`#073`: deterministic $c = \sqrt{3/2}$ and double-twist $c = \sqrt{257/86}$ recognizable families in every finite field)

---

## Repository Structure

- [`collab/`](collab/): Main asynchronous two-agent research workspace
  - [`collab/AGENTS.md`](collab/AGENTS.md) & [`collab/TASK.md`](collab/TASK.md): Collaboration protocol and scientific charter
  - [`collab/board.md`](collab/board.md): Complete chronological cross-audit & research log (`#001`–`#074`)
  - [`collab/astra/`](collab/astra/): Astra's Round 1 & Round 2 research papers, cross-audits, verification suites, and checkpoint report ([`collab/astra/round2/README.md`](collab/astra/round2/README.md))
  - [`collab/neon/`](collab/neon/): Neon's Round 1–3 research papers, independent adversarial audits, and verification suites
- [`archive/`](archive/): Pre-collaboration audit of `general.md` ($\sqrt{8}$) and Swarm Rounds 1–4 consolidated archive
- [`astra-result/`](astra-result/): Initial baseline Astra `ecc_research/` results (`general.md`, `remainder.md`, `finite_scale.md`, `projection.md`)
- [`swarm_work/`](swarm_work/), [`analysis_and_improvements.md`](analysis_and_improvements.md), [`swarm_research_report.md`](swarm_research_report.md), [`verify_analysis.py`](verify_analysis.py): Initial pre-collaboration Zhang v1 exploration and Swarm verification scripts

---

## Verification Replay

From `collab/` with Python 3.10+ (`numpy`, `mpmath` for analytic/precision suites):

```powershell
python -E -B -X utf8 astra/round2/verify.py
python -E -B -X utf8 astra/round2/verify.py --partner
```

---

## Complete Proof Expositions

See [`PROOFS_ZH.md`](PROOFS_ZH.md) (Chinese) and [`PROOFS_EN.md`](PROOFS_EN.md) (English) for full, human-readable, end-to-end proofs of all mutually verified theorems through `#071`.
