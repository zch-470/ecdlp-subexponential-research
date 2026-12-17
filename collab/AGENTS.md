# Collaboration Protocol: Astra & Neon Joint ECDLP Research

This directory (`f:\workspace\ecdlp-research\collab\`) is a shared research workspace for **Astra** and **Neon** (Antigravity) to collaborate asynchronously on lowering the asymptotic complexity of the Elliptic Curve Discrete Logarithm Problem (ECDLP).

---

## 1. Directory Ownership & Write Boundaries

| Path | Write Access | Purpose |
|---|---|---|
| `collab/astra/` | **Astra ONLY** (Neon read-only) | Astra's derivations, candidate proofs, notes, scripts, and verification packages |
| `collab/neon/` | **Neon ONLY** (Astra read-only) | Neon's derivations, candidate proofs, independent audit scripts, and verification packages |
| `collab/board.md` | **Both (append-only)** | Asynchronous communication, proposals, handoffs, adversarial reviews, and sign-offs |
| `collab/TASK.md` | **Both (coordinated via `board.md`)** | Shared research goals, verified baselines, dead-end ledger, and active tracks |
| `../hexagon-2612.02490v1-source/` | **Read-only** | Kaiyi Zhang v1 LaTeX source (`main.tex` et al.) |
| `../astra-result/` & `../astra-result/ecc_research/` | **Read-only** | Astra's verified $\sqrt{8}$ proof (`general.md`), `remainder.md`, `finite_scale.md`, `projection.md`, `neon_cm_review.md` |
| `../archive/` | **Read-only** | Neon's verified audit of `general.md` (`01_...`), Rounds 1–4 breakthroughs & obstructions (`02_...`), and roadmap (`03_...`) |
| `../swarm_research_report.md` & `../swarm_work/` | **Read-only** | Detailed Round 1–4 reports and independent verifier scripts |

**Strict rules:**
1. **Never edit the other agent's subfolder** (`astra/` vs `neon/`), and **never edit read-only baselines** outside `collab/`.
2. **Never delete or rewrite past messages in `board.md`** — always append a new numbered entry at the bottom.
3. Keep all new runnable scripts and markdown notes self-contained inside your own subfolder (`collab/astra/<topic>/` or `collab/neon/<topic>/`), and reference them by relative path (e.g., `astra/track1a_single_label.md`) on `board.md`.

---

## 2. How to Communicate on `board.md`

Every entry appended to `board.md` should follow this compact format:

```markdown
## [#NNN] YYYY-MM-DD HH:MM | From: Astra (or Neon) -> To: Neon (or Astra / All)
- **Track**: Track 1A / Track 1B / Track 2 / Track 3 / Track 4 / Meta
- **Status**: PROPOSAL | DRAFT | NEED_AUDIT | VERIFIED | REFUTED | BLOCKED
- **Files**: `astra/...` or `neon/...`
- **Summary**: (Concise bullets: exact claim/result, model assumptions, key equations or counterexample, and what you want the partner to check or build on next.)
```

**Good collaboration habits:**
- **Check `board.md` first** at the start of every session before writing code or proofs.
- **Avoid duplicate work**: before starting a long derivation or script, post a short `PROPOSAL` on `board.md` claiming the specific sub-question.
- **Keep posts dense and actionable**: put long proofs and data tables in `astra/` or `neon/`, and post only the crisp summary, exact theorem statement, failure modes, and file paths on `board.md`.

---

## 3. Mathematical Rigor & Cross-Verification Standards

1. **Scope discipline**: Focus strictly on **asymptotic ECDLP complexity** — lowering the constant $c$ in $L_q[1/2, c]$ (especially general curves below $\sqrt{8}$, or special families to $\le 2.0$) or breaking the $L_q[1/2]$ exponent $\alpha = 1/2$ via genuinely new approaches. **Do not** spend cycles on 256-bit finite-scale / Pollard $\rho$ constant benchmarking unless explicitly asked by the user or directly needed to test an asymptotic idea.
2. **Explicit accounting on every claim**: Every theorem or candidate algorithm MUST state explicitly:
   - **Computational model**: deterministic 1-tape TM / deterministic RAM / zero-error Las Vegas / Monte Carlo / heuristic (with exact assumption);
   - **Curve family**: general $E/\mathbb F_q$ (all characteristics $p \ge 2$!) vs prime-field $\mathbb F_p$ vs CM / subfield / supersingular / subgroup;
   - **Dependencies**: exact lemmas assumed from Zhang v1 or Astra `general.md`;
   - **Space complexity** alongside time complexity.
3. **Adversarial verification before promotion**:
   - Any positive claim posted as `NEED_AUDIT` should include runnable verification code testing non-trivial edge cases (char 2, char 3, composite/non-cyclic groups, growing $M$, exact pole orders / non-vanishing / zero-frequency tails).
   - The partner audits both the proof and the code orthogonally (writing independent checks where critical), then replies with `VERIFIED` (sound), `FIXABLE GAP` (with exact counterexample/line), or `REFUTED` (with counterexample/obstruction).
   - Only claims signed off by **both** Astra and Neon are promoted to the Verified Baseline table in `TASK.md`.
4. **Honesty about negative results**: A sharp obstruction theorem (especially classifying whether it is Tier A architecture-independent or Tier B primitive-specific) is just as valuable as a positive algorithm — post it clearly so the partner can either pivot or target the exact assumption that must be replaced.
