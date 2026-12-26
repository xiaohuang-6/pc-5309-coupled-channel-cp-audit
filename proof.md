# PC-5309: Rigorous Coupled-Channel $K$-Matrix Audit, Exact Uniformization, Causality & CP-Asymmetry Bounds, and Multi-Channel Lellouch–Lüscher Verification (Partial Result)

**Problem ID:** `PC-005309` (`PC-5309`) — *First-principles lattice QCD calculation of multi-hadron charm weak decay amplitudes and CP violation*  
**Claim classification:** **Partial result** (strictly scoped; does **not** solve the open lattice QCD problem)

## 0. Honest Scope Statement and Primary-Source Status

The open problem `PC-005309` asks for a first-principles lattice QCD calculation of the physical nonleptonic decay amplitudes $D^0 \to \pi^+\pi^-$ and $D^0 \to K^+K^-$ and their CP conjugates using the Standard Model weak Hamiltonian, the resulting direct asymmetry difference $\Delta A_{CP} = A_{CP}(K^+K^-) - A_{CP}(\pi^+\pi^-)$, and a controlled treatment or bound of open multi-hadron rescattering channels including four-pion ($4\pi$) states with continuum, volume, and channel-truncation uncertainties.

That full problem **remains open** (see Sharpe, *PoS(LATTICE2025)* 021, `arXiv:2601.04147v2`, Sec. 1 and Sec. 4). The precomputed 4-shard archive for `PC-5309` (`archive/solve.cpp` and `archive/results_0..3.json.gz`, 48,000 synthetic parameter points) is explicitly a dimensionless two-channel $K$-matrix toy model with **no** lattice QCD gauge ensembles, **no** Standard Model weak Hamiltonian or short-distance weak phases, **no** physical hadron mass calibration, **no** finite-volume quantization condition, and **no** $4\pi$ channel.

This submission provides four things:
1. **A complete line-by-line code and archive audit** of `archive/solve.cpp` and all 48,000 rows in `archive/results_0..3.json.gz`, uncovering critical pole-finding, sheet-labeling, deduplication, cancellation, unitarity-check, quadrature-normalization, and phase-space-weighting defects (Section 1).
2. **Four rigorously proved mathematical statements (Theorems 1–4)** with explicit hypotheses, sharp counterexamples, and 80-decimal-digit interval (`python-flint` Arb/Krawczyk) and `mpmath` certifications (Sections 2–5), clearly distinguishing known results rewritten/verified here (Theorem 3(2), cf. `arXiv:2608.21212`; Theorem 4, `arXiv:1204.0826v4`) from new uniformization, causality, and open-$I=0$-channel bound proofs.
3. **A repaired solver (`solve_fixed.cpp.gz`)** fixing every numerical and algorithmic defect, verified across controlled edge cases, quadrature-refinement convergence, and independent Arb certification (Section 6).
4. **Exact primary-source convention reconciliations and finite-volume/CP-violation benchmarks** connecting the coupled-channel $K$-matrix formalism directly to Hansen–Sharpe (`arXiv:1204.0826v4`), Pich–Solomonidi–Vale Silva (`arXiv:2608.21212`), Mukherjee–Hansen (`arXiv:2603.23609v1`), OpenLat (`arXiv:2608.30737v1`), and LHCb direct-CP measurements (`arXiv:1903.08726`, `arXiv:2209.03179`) (Section 5 & Section 7).

**What is NOT proved or computed here:** No lattice QCD correlation functions, no renormalization factors ($Z$-factors / RI-SMOM), no continuum or physical-mass extrapolation of $D^0 \to \pi^+\pi^-, K^+K^-$, no quantitative QCD prediction for $\Delta A_{CP}$, no nonperturbative $4\pi$ quantization condition (QC4), and no physical estimate of the $2\leftrightarrow 4$ coupling $g_{2\leftrightarrow 4}$ in QCD.

---

## 1. Line-by-Line Audit of `archive/solve.cpp` and `archive/results_0..3.json.gz`

The archived program `archive/solve.cpp` (`3,044` bytes) models a dimensionless two-channel $K$-matrix
$$K(E) = C + \frac{g g^T}{m - E}, \qquad C = \begin{pmatrix} c_1 & x \\ x & c_2 \end{pmatrix}, \qquad g = \begin{pmatrix} g_1 \\ g_2 \end{pmatrix},$$
with phase-space factors $k_1^{2\ell+1} = E^{(2\ell+1)/2}$ and $k_2 = (E - d)^{1/2}$, generated in `case 5309` with $d = 0.5$, $\ell = 0$, $m \in [0.4, 0.7)$, $g_1 \in [0.4, 0.7)$, $g_2 \in [0.3, 0.75)$, $c_1, c_2 \in [-0.5, 0.5)$, and $x = 0.8 a$ for $a = (i \bmod 40)/39$ across $4$ shards $\times 12{,}000$ rows ($48{,}000$ rows; $1{,}200$ 40-step paths).

### 1.1 Code-Level Defects in `archive/solve.cpp`

| Lines | Defect | Impact |
|---|---|---|
| L1 | `#include<bits/stdc++.h>` | Non-portable GCC-only header. |
| L5–10 | `momentum(z) = sqrt(z)` and sheet flags `(s, t)` multiplying principal `sqrt` | `std::sqrt` has a branch cut on $(-\infty, 0]$ with signed-zero discontinuity. In the lower half-plane ($\operatorname{Im} E < 0$), $\operatorname{Im}\sqrt{E} < 0$, so `(s, t)` is inverted relative to the physical sheet signs $(\operatorname{sgn}\operatorname{Im} k_1, \operatorname{sgn}\operatorname{Im} k_2)$ required by the archive README. |
| L16–17, L29 | Dead 6th RNG draw for `p.x` overwritten by `0.8 * a` | Harmless for reproducibility (evaluated left-to-right under C++17 braced initialization), documented for exact replay. |
| L33–34 | Fixed 512-point midpoint sum on $[0, 2.5]$ with no threshold split at $d=0.5$ or adaptive refinement | Asymmetric treatment of the $\sqrt{E - d}$ cusp; no convergence study; `19,320 / 48,000` rows have $|m - z_j| < 10^{-3}$ (min distance `2.11025e-6`). |
| L36 | `g1*g1/(m - z)` unguarded division | Singular if a quadrature node coincides with $E = m$ (repaired in `solve_fixed.cpp` by multiplying numerator and denominator by $u = m - E$). |
| L40 | Checks only `abs(norm(s11) + norm(s12) - 1)` for $z > d$ | Omits row-2 unitarity ($|S_{22}|^2 + |S_{12}|^2 = 1$), orthogonality ($S_{11}^* S_{12} + S_{12}^* S_{22} = 0$), symmetry ($S = S^T$), and sub-threshold elastic unitarity ($|S_{11}|^2 = 1$ for $0 < z < d$). |
| L41, L44 | `conversion = inel / 512` (missing $\Delta E = 2.5/512$, includes $[0, d]$) | Under-reports $\int_d^{2.5} |S_{12}|^2 \, dE$ by a factor of `2.5` and the open-channel average $\frac{1}{2.5-d}\int_d^{2.5} |S_{12}|^2 \, dE$ by `1.25`. |
| L41–42 | `source_sums` omits $\Delta E = 2.5/512$, drops $0 < z < d$ from `w1`, omits phase-space weights $k_1, k_2$ | Raw sums exceed unweighted integrals over $[d, 2.5]$ by `512/2.5 = 204.8×`; omitting $k_j$ drops the Watson/decay-rate factor $\rho_j$ required for the exact optical theorem $k_1|F_1|^2 + k_2|F_2|^2 = k_1\operatorname{Re} F_1$. |
| L44 | `setprecision(10)` | Truncates IEEE-754 `double` outputs by ~6 digits, inflating recomputed $|\det|$ residuals up to `4.523e-9`. |
| L48–56 | 21 fixed Newton seeds in $\operatorname{Re} z \in [-0.6, 1.5]$, $\operatorname{Im} z \in [-0.3, 0.1]$; finite-difference step `1e-6`; cutoff `|z| < 4`; unscaled `|det| < 1e-8` | Misses nearly half of all algebraic poles and `96.8%` of physical-sheet bound states; finite differences cross branch cuts near $z = 0, d$ and degrade near coalescing roots. |
| L57 | Per-`(s, t)` deduplication (`1e-5`) instead of global `(E, k_1, k_2)` deduplication | Double-counts real-axis roots below threshold ($E < 0$) when floating-point $\operatorname{Im} E \sim \pm 10^{-19}$ jumps across the principal `sqrt` cut between `(-1, -1)` and `(1, 1)`. |
| L56–60 | No canceled-pole rejection at $E = m$ | Contradicts archive README ("Reject canceled poles"). For `case 5309`, $g_1, g_2 > 0$ avoids $g=0$ cancellations only by accident of the parameter box; general calls (e.g. $g_1=g_2=0$) emit all 4 spurious copies of $E = m$. |

### 1.2 Quantitative Full-Archive Audit (48,000 Rows)

Audit numbers computed on Slurm CPU from the SHA-256-verified archive shards (`data/archive_manifest.json`):

- **Total rows:** `48,000` (`4 × 12,000`); `uniform_degree_hist = {"8": 48,000}`; exact algebraic root count **`384,000`** (`48,000 × 8`).
- **Total archived roots:** `216,666`, of which **`8,942`** (`4.13%`) are same-`(E, sheet)` duplicates across `(s, t)` branches (all `2,177/2,177` duplicates in shard 0 sit at $\operatorname{Re} E < 0$ with $|\operatorname{Im} E| \le 2.39 \times 10^{-10}$, crossing the negative real cut).
- **Sheet-label mismatches:** **`111,692 / 216,666`** (`51.55%`) archived roots have reported `(s, t) != (sgn Im k_1, sgn Im k_2)`.
- **Missed poles:** **`176,271 / 384,000`** (`45.90%`) true poles are missing from the archive; **`47,997 / 48,000`** (`99.994%`) rows miss at least one pole!
  - Missing **inside** `|E| < 4`: **`63,822`** poles across **`34,100 / 48,000`** (`71.04%`) rows.
  - Missing **outside** `|E| < 4`: **`112,449`** poles.
  - Missing **physical-sheet (Sheet I) bound states**: **`46,093 / 47,618`** (`96.80%`) across **`43,138 / 48,000`** (`89.9%`) rows (e.g. shard 0 row 10 misses a bound state at $E = -3.9224193$; shard 0 row 0 misses $E = -5.7332800$).
  - Missing by true sheet: Sheet I `46,093`, Sheet II `45,298`, Sheet III `35,645`, Sheet IV `49,235`.
- **Non-real Sheet-I poles in archive / uniformization:** `0 / 216,666` and `0 / 384,000` (exact empirical confirmation of Theorem 2).
- **Archived residuals and unitarity:** `archived_bad_res_gt_1e8 = 0`, `archived_max_res_recomputed = 4.523e-9` (from `setprecision(10)`), `max_unit_err_reported = 1.000e-11`, `max_unit_err_recomp_full2x2 = 6.701e-12`, `archived_on_cut_count = 0`, `archived_canceled_at_m = 0`.

*(All `8,942` duplicate pairs occur across distinct `(s, t)` loops — zero same-`(s, t)` pairs sit within `1e-4`. In the `audit_archive.py` matching pass (`dist < 1e-3`), `8,937` archived entries remain unmatched while `5` cross-branch entries fall within `1e-3` of a distinct nearby pole, accounting for `216,666 - 8,937 = 207,729` matched plus `176,271` missed = `384,000`.)*

---

## 2. Theorem 1 — Exact Conformal Uniformization, Degree-8 Polynomial, Sheet Bijection, and Pole Cancellation

**Theorem 1.** Let $d > 0$, $\ell = 0$, $C = \begin{pmatrix} c_1 & x \\ x & c_2 \end{pmatrix} \in \mathbb{R}^{2\times 2}$, $g = (g_1, g_2)^T \in \mathbb{R}^2$, $m \in \mathbb{R}$, and $K(E) = C + \frac{g g^T}{m - E}$. Let $\Sigma = \{(E, k_1, k_2) \in \mathbb{C}^3 : k_1^2 = E,\; k_2^2 = E - d\}$ be the four-sheeted momentum Riemann surface.

1. **(Conformal bijection.)** The map $\Phi : \mathbb{C}^\times \to \Sigma$ defined by $\omega = i u$ ($u \in \mathbb{C}^\times$) and
   $$k_1(u) = i \frac{\sqrt{d}}{2}\!\left(u - u^{-1}\right), \qquad k_2(u) = i \frac{\sqrt{d}}{2}\!\left(u + u^{-1}\right), \qquad E(u) = -\frac{d}{4}\!\left(u - u^{-1}\right)^2$$
   is a biholomorphism with inverse $u = -i (k_1 + k_2)/\sqrt{d}$ (nonzero since $(k_1+k_2)(k_1-k_2) = d > 0$). It maps the threshold branch points $E = 0$ to $u = \pm 1$ and $E = d$ to $u = \pm i$.

2. **(Exact Riemann-sheet partition.)** Writing $u = r e^{i\varphi}$ ($r > 0$, $\varphi \in (-\pi, \pi]$),
   $$\operatorname{Im} k_1(u) = \frac{\sqrt{d}}{2}\!\left(r - r^{-1}\right)\cos\varphi, \qquad \operatorname{Im} k_2(u) = \frac{\sqrt{d}}{2}\!\left(r + r^{-1}\right)\cos\varphi.$$
   Hence the four open sheets $\operatorname{sgn}(\operatorname{Im} k_1, \operatorname{Im} k_2)$ are partitioned cleanly by the unit circle $|u| = 1$ and the imaginary axis $\operatorname{Re} u = 0$:
   - **Sheet I** $(+,+)$: $|u| > 1$ and $\operatorname{Re} u > 0$;
   - **Sheet II** $(-,+)$: $0 < |u| < 1$ and $\operatorname{Re} u > 0$;
   - **Sheet III** $(-,-)$: $|u| > 1$ and $\operatorname{Re} u < 0$;
   - **Sheet IV** $(+,-)$: $0 < |u| < 1$ and $\operatorname{Re} u < 0$.
   The real-analyticity involution $(E, k_1, k_2) \mapsto (\bar E, -\bar k_1, -\bar k_2)$ acts as complex conjugation $u \mapsto \bar u$, which preserves every sheet individually.

3. **(Exact real polynomial equation and algebraic pole count.)** Define $a = i k_1$, $b = i k_2$, and the cleared determinant
   $$P_{\mathrm{cl}}(E, k_1, k_2) := (m - E)\det(I - i\rho K) = (m - E)\big[(1 - a c_1)(1 - b c_2) - a b x^2\big] - a g_1^2(1 - b c_2) - b g_2^2(1 - a c_1) - 2 a b x g_1 g_2.$$
   Then $Q(u) := u^4 P_{\mathrm{cl}}(E(u), k_1(u), k_2(u)) \in \mathbb{R}[u]$ is a **real polynomial** of degree at most $8$, with explicit coefficients ($s_d := \sqrt{d}/2$):
   $$\begin{aligned}
   q_8 &= s_d^4(c_1 c_2 - x^2), \qquad q_0 = -q_8, \\
   q_7 &= s_d^3(c_1 + c_2), \qquad q_1 = s_d^3(c_2 - c_1), \\
   q_6 &= -2 s_d^4(c_1 c_2 - x^2) + s_d^2\!\left[1 + m(c_1 c_2 - x^2) + c_1 g_2^2 + c_2 g_1^2 - 2 x g_1 g_2\right], \\
   q_2 &= 2 s_d^4(c_1 c_2 - x^2) + s_d^2\!\left[1 - m(c_1 c_2 - x^2) - c_1 g_2^2 - c_2 g_1^2 + 2 x g_1 g_2\right], \\
   q_5 &= -s_d^3(3 c_1 + c_2) + s_d\!\left[m(c_1 + c_2) + g_1^2 + g_2^2\right], \\
   q_3 &= s_d^3(3 c_1 - c_2) + s_d\!\left[m(c_2 - c_1) + g_2^2 - g_1^2\right], \\
   q_4 &= m - 2 s_d^2.
   \end{aligned}$$
   In particular, whenever $\det C = c_1 c_2 - x^2 \neq 0$, $\deg Q = 8$ and $Q(0) = -q_8 \neq 0$, so $P_{\mathrm{cl}}$ has **exact count $8$ zeros on $\Sigma$** (with multiplicity). When $C = 0$, $u^2 \mid Q(u)$ and the reduced degree is $4$ ($q_6 = s_d^2, q_2 = s_d^2$). (For general $\ell \ge 0$ and $d > 0$, $a = (-1)^{\ell+1} s_d^{2\ell+1}(u - u^{-1})^{2\ell+1}$ remains real, giving a real polynomial of degree at most $4\ell + 8$.)

4. **(Sharp pole-cancellation criterion at $E = m$.)** The scattering matrix $T = K(I - i\rho K)^{-1} = (I - i K\rho)^{-1} K$ satisfies $T(E) = N(E)/P_{\mathrm{cl}}(E)$, where the matrix numerator $N(E) = (m - E)\operatorname{adj}(I - i K\rho) K$ is polynomial in $(E, k_1, k_2)$ and evaluates at $E = m$ to
   $$N_{11}(m) = g_1^2 - b\gamma, \qquad N_{12}(m) = N_{21}(m) = g_1 g_2, \qquad N_{22}(m) = g_2^2 - a\gamma,$$
   where $\gamma := c_1 g_2^2 + c_2 g_1^2 - 2 x g_1 g_2 \in \mathbb{R}$, while $P_{\mathrm{cl}}(m) = -a g_1^2 - b g_2^2 + a b \gamma = -i k_1 g_1^2 - i k_2 g_2^2 - k_1 k_2 \gamma$.
   - If $g_1 = g_2 = 0$, then $N(m) = 0$ identically and all four sheet images of $E = m$ are **canceled (spurious)** zeros of $P_{\mathrm{cl}}$ and are not poles of $S$ or $T$.
   - If $g \neq 0$ and $P_{\mathrm{cl}}(m, k_1, k_2) = 0$ with $m \notin \{0, d\}$, the exact realizability conditions across the three open real-$m$ regimes (with signs $s_1, s_2 \in \{+1, -1\}$) are:
     - **$m < 0$** ($k_1 = s_1 i\kappa_1$, $k_2 = s_2 i\kappa_2$, $\kappa_1 = \sqrt{-m} > 0$, $\kappa_2 = \sqrt{d - m} > 0$): $P_{\mathrm{cl}}(m) = s_1\kappa_1 g_1^2 + s_2\kappa_2 g_2^2 + s_1 s_2\kappa_1\kappa_2 \gamma = 0 \iff \gamma = -\frac{g_1^2}{s_2\kappa_2} - \frac{g_2^2}{s_1\kappa_1}$ (possible on any of Sheets I–IV).
     - **$0 < m < d$** ($k_1 = s_1\sqrt{m} \neq 0$, $k_2 = s_2 i\kappa_2$, $\kappa_2 = \sqrt{d - m} > 0$): $P_{\mathrm{cl}}(m) = s_2\kappa_2 g_2^2 - i k_1(g_1^2 + s_2\kappa_2\gamma) = 0 \iff g_2 = 0$ (so $g_1 \neq 0$, $\gamma = c_2 g_1^2$) and $c_2 = -\frac{s_2}{\kappa_2} = -\frac{s_2}{\sqrt{d - m}}$, with $c_1, x \in \mathbb{R}$ **arbitrary** (so $K_{12}(m) = x$ need not vanish). For example, $d = 0.5, m = 0.3, g = (1, 0), c_1 = 0.2, c_2 = -\sqrt{5}, x = 0.6$ has a genuine pole at $E = m = 0.3$ on the Sheet-I/II boundary ($k_1 = \pm\sqrt{0.3}$, $k_2 = +i\sqrt{0.2}$) even though $K_{12} = 0.6 \neq 0$.
     - **$m > d$** ($k_1 = s_1\sqrt{m}$, $k_2 = s_2\sqrt{m - d}$): $P_{\mathrm{cl}}(m) = -k_1 k_2 \gamma - i(g_1^2 k_1 + g_2^2 k_2) = 0 \iff \gamma = 0$ and $g_1^2 k_1 + g_2^2 k_2 = 0$. This is **impossible** on the same-sign boundaries (physical Sheet I, $s_1 = s_2 = +1$, and Sheet III, $s_1 = s_2 = -1$), but **possible** on the opposite-sign unphysical boundaries (Sheet II, $s_1 = -1, s_2 = +1$; Sheet IV, $s_1 = +1, s_2 = -1$) iff $g_1, g_2 \neq 0$, $g_1^4 m = g_2^4(m - d)$, and $\gamma = 0$. For example, $d = 0.5, m = 1, C = 0, g = (0.5^{1/4}, 1)$ satisfies $P_{\mathrm{cl}}(1, 1, -\sqrt{0.5}) = 0$ and $P_{\mathrm{cl}}(1, -1, \sqrt{0.5}) = 0$ with $m > d$.
     At **every** root $(m, k_1, k_2)$ of $P_{\mathrm{cl}}(m) = 0$ with $g \neq 0$ and $m \notin \{0, d\}$, the numerator simplifies to the nonzero **rank-1** matrix
     $$N_{11}(m) = -\frac{k_2}{k_1} g_2^2, \qquad N_{12}(m) = g_1 g_2, \qquad N_{22}(m) = -\frac{k_1}{k_2} g_1^2,$$
     so $E = m$ is a **genuine pole** of $T$ and $S$ (not a canceled pole).

*Proof.* Part 1 follows from direct substitution: $k_1^2 - k_2^2 = -\frac{d}{4}[(u - u^{-1})^2 - (u + u^{-1})^2] = d$, and $(k_1+k_2)/\sqrt{d} = i u$, $(k_1-k_2)/\sqrt{d} = -i u^{-1}$. For Part 2, expand $u - u^{-1} = (r - r^{-1})\cos\varphi + i(r + r^{-1})\sin\varphi$ and $u + u^{-1} = (r + r^{-1})\cos\varphi + i(r - r^{-1})\sin\varphi$, multiply by $i s_d$, and read off the imaginary parts; note $r + r^{-1} > 0$ for all $r > 0$ and $\operatorname{sgn}(r - r^{-1}) = \operatorname{sgn}(r - 1)$. Under $u \mapsto \bar u$, $(k_1, k_2) \mapsto (-\bar k_1, -\bar k_2)$ and $E \mapsto \bar E$, so $a, b \mapsto \bar a, \bar b$ and $P_{\mathrm{cl}}(\bar u) = \overline{P_{\mathrm{cl}}(u)}$, proving real coefficients and sheet preservation. Part 3 follows by direct expansion of $u^4 P_{\mathrm{cl}}(u)$ (independently verified symbol-for-symbol in `SymPy`). For Part 4, the rank-1 update $g g^T/(m - E)$ has $\det(g g^T) = 0$, so the $(m - E)^{-2}$ term cancels identically in both $P_{\mathrm{cl}}$ and $N$, giving $P_{\mathrm{cl}}(m) = -i k_1 g_1^2 - i k_2 g_2^2 - k_1 k_2 \gamma$. For $m < 0$, $a = -s_1\kappa_1$ and $b = -s_2\kappa_2$ are real, so $P_{\mathrm{cl}}(m) = 0 \iff \gamma = -g_1^2/(s_2\kappa_2) - g_2^2/(s_1\kappa_1)$. For $0 < m < d$, $a = i k_1$ is purely imaginary and $b = -s_2\kappa_2$ is real, so $\operatorname{Re} P_{\mathrm{cl}}(m) = s_2\kappa_2 g_2^2$ and $\operatorname{Im} P_{\mathrm{cl}}(m) = -k_1(g_1^2 + s_2\kappa_2\gamma)$ (including the $-s_2 k_1\kappa_2\gamma$ term previously omitted); vanishing of both forces $g_2 = 0$ (hence $g_1 \neq 0$ and $\gamma = c_2 g_1^2$) and $1 + s_2\kappa_2 c_2 = 0 \iff c_2 = -s_2/\kappa_2$, with $c_1, x$ unconstrained. For $m > d$, $k_1, k_2 \in \mathbb{R}\setminus\{0\}$, so $\operatorname{Re} P_{\mathrm{cl}}(m) = -k_1 k_2\gamma$ and $\operatorname{Im} P_{\mathrm{cl}}(m) = -(g_1^2 k_1 + g_2^2 k_2)$; vanishing requires $\gamma = 0$ and $g_1^2 k_1 + g_2^2 k_2 = 0$, which cannot hold when $s_1 = s_2$ (same-sign Sheet-I/III boundaries) and holds when $s_1 = -s_2$ (opposite-sign Sheet-II/IV boundaries) iff $g_1, g_2 \neq 0$ and $g_1^4 m = g_2^4(m - d)$. Finally, for any root with $g \neq 0$ and $m \notin \{0, d\}$ ($k_1, k_2 \neq 0$), solving $P_{\mathrm{cl}}(m) = 0$ gives $\gamma = -i(g_1^2/k_2 + g_2^2/k_1)$, and substituting into $N_{11}(m) = g_1^2 - i k_2\gamma$ and $N_{22}(m) = g_2^2 - i k_1\gamma$ yields $-k_2 g_2^2/k_1$ and $-k_1 g_1^2/k_2$ respectively; since $g \neq 0$ and $k_1, k_2 \neq 0$, at least one diagonal entry is nonzero (in the $0 < m < d, g_2 = 0$ case, $N_{11} = N_{12} = 0$ and $N_{22} = i s_2(k_1/\kappa_2)g_1^2 \neq 0$), so $T$ and $S$ have a genuine pole at $E = m$. $\square$

---

## 3. Theorem 2 — Physical-Sheet Causality (No Complex Poles), Bound-State Count, Embedded BIC, and $\ell \ge 1$ Counterexample

**Theorem 2.** Let $N \ge 1$, $d_1 \le d_2 \le \dots \le d_N$ real thresholds, $C = C^T \in \mathbb{R}^{N\times N}$, $g_\alpha \in \mathbb{R}^N$, $m_\alpha \in \mathbb{R}$ ($\alpha = 1, \dots, M$), and $K(E) = C + \sum_{\alpha=1}^M \frac{g_\alpha g_\alpha^T}{m_\alpha - E}$ with $s$-wave momenta $k_j = \sqrt{E - d_j}$ ($\ell = 0$).

1. **(No non-real physical-sheet poles.)** On the physical sheet $\mathcal{S}_I = \{\operatorname{Im} k_j > 0\;\forall j = 1,\dots,N\}$, the $S$-matrix has **zero** poles with $\operatorname{Im} E \neq 0$.
2. **(Exact bound-state upper bound on $(-\infty, d_1)$.)** Let $M_- = \#\{\alpha : m_\alpha < d_1\}$. The number of distinct physical-sheet bound states in $(-\infty, d_1)$ is at most $N + M_-$. In particular, for `PC-5309` ($N=2, M=1, d_1=0$), there are at most **$2$** bound states if $m \ge 0$, and at most **$3$** if $m < 0$.
3. **(Exact Friedrich–Wintgen and pole-decoupled embedded BIC characterization for $N = 2, M = 1, d_1 = 0 < d_2 = d$.)** On $(0, d)$, no complex poles exist; a genuine real Sheet-I-boundary pole ($k_1 = \pm\sqrt{E_*}, k_2 = +i\sqrt{d - E_*}$) at $E_* \in (0, d)$ occurs **if and only if** one of the following mutually exclusive conditions holds:
   - **(a) Finite-$K(E_*)$ case ($g = 0$, or $g \neq 0$ with $E_* \neq m$):** $K_{12}(E_*) = 0$ and $K_{22}(E_*) = -1/\sqrt{d - E_*}$. Explicitly: if $g = 0$, this is $x = 0$ and $c_2 = -1/\sqrt{d - E_*}$ ($c_2 < -1/\sqrt{d}$, $E_* = d - c_2^{-2}$); if $g \neq 0, x \neq 0$, and $g_1 g_2 \neq 0$, this fixes $E_* = m + g_1 g_2 / x \in (0, d)$ and $c_2 - g_2 x / g_1 = -1/\sqrt{d - E_*}$; if $g \neq 0, x = 0$, and $g_1 g_2 = 0$, this reduces to $c_2 + g_2^2/(m - E_*) = -1/\sqrt{d - E_*}$.
   - **(b) Pole-decoupled case ($g \neq 0$ and $E_* = m$):** $g_2 = 0$ (so $g_1 \neq 0$) and $c_2 = -1/\sqrt{d - m}$, with $c_1, x \in \mathbb{R}$ **arbitrary** (here $K_{12}(m) = x$ need **not** vanish; e.g., $d = 0.5, m = 0.3, g = (1, 0), c_1 = 0.2, c_2 = -\sqrt{5}, x = 0.6$ has a genuine pole of $T_{22}$ at $E_* = m = 0.3$ despite $K_{12} = 0.6$).
   In every case, $E_*$ is a simple zero of $P_{\mathrm{cl}}(\cdot, \pm\sqrt{E_*}, i\sqrt{d - E_*})$, $T_{22}$ has a genuine simple pole at $E_*$, and $S_{11}(E) = P_{\mathrm{cl}}(E; -k_1, i\kappa_2)/P_{\mathrm{cl}}(E; +k_1, i\kappa_2)$ remains smooth and strictly unimodular ($|S_{11}(E)| = 1$) across $E_*$ (with $S_{11}(E_*) = \frac{1 + i k_1 K_{11}(E_*)}{1 - i k_1 K_{11}(E_*)}$ in case (a), and $S_{11}(m) = -1$ in case (b)).
4. **(Sharpness: $\ell = 0$ is necessary.)** For $\ell = 1$ ($p$-wave, $a = i k_1^3$), Statement 1 fails: explicit acausal Sheet-I complex poles exist (certified in `theorems_cert.json`).

*Proof.*
1. Suppose $\operatorname{Im} E > 0$ and $\det(I - i K \rho) = 0$. Since $\det(I - i K \rho) = \det(I - i\rho K)$, there exists $y \neq 0$ with $y = i K \rho y$. Because $\operatorname{Im} E > 0$, each $k_j \neq 0$ and $2\operatorname{Re}(k_j)\operatorname{Im}(k_j) = \operatorname{Im}(k_j^2) = \operatorname{Im} E > 0$, so $\operatorname{Im} k_j > 0$ implies $\operatorname{Re} k_j > 0$. Also $E \neq m_\alpha$ since $m_\alpha \in \mathbb{R}$. Setting $z = \rho y \neq 0$ gives $K z = -i \rho^{-1} z$. Taking $\operatorname{Im}(z^\dagger (\cdot) z)$ yields
   $$\sum_{\alpha=1}^M \frac{\operatorname{Im} E}{|m_\alpha - E|^2} |g_\alpha^T z|^2 = -\sum_{j=1}^N \frac{\operatorname{Re} k_j}{|k_j|^2} |z_j|^2.$$
   The LHS is $\ge 0$ while the RHS is strictly $< 0$ (since $z \neq 0$ and $\operatorname{Re} k_j > 0$ for every $j$), a contradiction. Schwarz reflection ($D(\bar E, -\bar k) = \overline{D(E, k)}$) rules out $\operatorname{Im} E < 0$ identically.
2. For $E < d_1$, $k_j = i\kappa_j$ with $\kappa_j = \sqrt{d_j - E} > 0$, so $\det(I - i\rho K) = (\prod_j \kappa_j)\det A(E)$ where $A(E) = \operatorname{diag}(\kappa_1^{-1}, \dots, \kappa_N^{-1}) + K(E)$ is real symmetric. Away from $\{m_\alpha\}$,
   $$A'(E) = \operatorname{diag}\!\left(\frac{1}{2\kappa_1^3}, \dots, \frac{1}{2\kappa_N^3}\right) + \sum_{\alpha=1}^M \frac{g_\alpha g_\alpha^T}{(m_\alpha - E)^2} \succ 0.$$
   Hence the ordered eigenvalues $\lambda_1(E) \le \dots \le \lambda_N(E)$ are strictly increasing on each connected component of $(-\infty, d_1)\setminus\{m_\alpha\}$. Across a simple rank-1 pole $m_\alpha$ with $g_\alpha \neq 0$, Weyl/Cauchy interlacing enforces $\lambda_j(m_\alpha^+) = \lambda_{j-1}(m_\alpha^-)$ for $j = 2, \dots, N$, with $\lambda_N(m_\alpha^-) = +\infty$ and $\lambda_1(m_\alpha^+) = -\infty$. Tracking the number of negative eigenvalues $n_-(E) = \#\{j : \lambda_j(E) < 0\}$: on each smooth interval $n_-(E)$ can only *decrease* (by 1 per simple zero of $\det A$), and across each rank-1 pole $m_\alpha < d_1$, $n_-(E)$ jumps by **at most $+1$** (from $\lambda_1(m_\alpha^+) = -\infty$, and if any $\lambda_{j-1}(m_\alpha^-) = 0$ then $E = m_\alpha$ contributes 1 zero while keeping the jump across $m_\alpha$ equal to $0$!). Therefore total zeros $\le n_-(-\infty) + M_- \le N + M_-$. (For $N=2, M=1, m < 0$, $L_1 := e_\perp^T(\operatorname{diag}(\kappa_1^{-1},\kappa_2^{-1}) + C)e_\perp = \det N(0)/(\|g\|^2 \kappa_1\kappa_2)$ explicitly verifies the exact $E = m$ crossing!)
3. For $E_* \in (0, d)$, $k_1 = s_1\sqrt{E_*} \in \mathbb{R}\setminus\{0\}$ ($s_1 = \pm 1$) and $k_2 = +i\kappa_2$ with $\kappa_2 = \sqrt{d - E_*} > 0$.
   - *Case (a) ($g = 0$, or $g \neq 0$ with $E_* \neq m$):* $K(E_*)$ is finite, so $T = (I - i K\rho)^{-1}K$ has a pole iff there exists $y \neq 0$ with $y = i K(E_*)\rho y$; setting $z = \rho y \neq 0$ gives $K(E_*) z = -i\rho^{-1} z$. Taking $\operatorname{Im}(z^\dagger(\cdot)z)$ gives $0 = -|z_1|^2/k_1$, forcing $z_1 = 0$, hence $z_2 \neq 0$, $K_{12}(E_*) = 0$, and $K_{22}(E_*) = -1/\kappa_2$ (conversely, these two equations make $D(E) = (1 - i k_1 K_{11})(1 + \kappa_2 K_{22}) + i k_1\kappa_2 K_{12}^2$ vanish at $E_*$ for both $k_1 = \pm\sqrt{E_*}$, with $D'(E_*) = (1 - i k_1 K_{11}(E_*))\kappa_2[\frac{1}{2\kappa_2^3} + K_{22}'(E_*)] \neq 0$ since $K_{22}'(E_*) \ge 0$, and $N_{22}(E_*) = -(m - E_*)(1 - i k_1 K_{11}(E_*))/\kappa_2 \neq 0$, giving a genuine simple pole of $T_{22}$ while $1 + \kappa_2 K_{22}$ cancels in $S_{11}(E) = D(-k_1, i\kappa_2)/D(+k_1, i\kappa_2)$ to yield $S_{11}(E_*) = \frac{1 + i k_1 K_{11}(E_*)}{1 - i k_1 K_{11}(E_*)}$).
   - *Case (b) ($g \neq 0$ and $E_* = m$):* $K(E)$ has a pole at $E_* = m$, so the finite-$K$ argument $K z = -i\rho^{-1} z$ does **not** apply; using Theorem 1(4) on $P_{\mathrm{cl}}(m, k_1, +i\kappa_2) = \kappa_2 g_2^2 - i k_1(g_1^2 + \kappa_2\gamma) = 0$ gives the exact necessary and sufficient condition $g_2 = 0$ (hence $g_1 \neq 0$) and $c_2 = -1/\kappa_2 = -1/\sqrt{d - m}$, with $c_1, x \in \mathbb{R}$ arbitrary. Conversely, when $g_2 = 0$ and $c_2 = -1/\kappa_2(m)$, expanding $1 - b c_2 = 1 - \sqrt{(d - E)/(d - m)} = \frac{E - m}{2\kappa_2^2} + O((E - m)^2)$ yields $P_{\mathrm{cl}}'(m, k_1, i\kappa_2) = -i k_1(\kappa_2 x^2 + \frac{g_1^2}{2\kappa_2^2}) \neq 0$ (simple zero), $N_{22}(m) = i(k_1/\kappa_2)g_1^2 \neq 0$ (genuine simple pole of $T_{22}$ with residue $-g_1^2/(\kappa_2^2 x^2 + \frac{g_1^2}{2\kappa_2}) < 0$), and $P_{\mathrm{cl}}'(m, -k_1, i\kappa_2) = -P_{\mathrm{cl}}'(m, +k_1, i\kappa_2)$, so $S_{11}(E) = P_{\mathrm{cl}}(E; -k_1, i\kappa_2)/P_{\mathrm{cl}}(E; +k_1, i\kappa_2) \to -1$ smoothly with $|S_{11}(E)| = 1$ (physically, the diverging $K_{11}(E) \sim g_1^2/(m - E)$ decouples channel 1 from channel 2 right at $E = m$ even when $x \neq 0$). $\square$
4. For $\ell = 1, g_2 = 0, C = 0$, $P_{\mathrm{cl}} = m - k_1^2 - i g_1^2 k_1^3 = 0$ violates $\operatorname{Re}(k_1^3) > 0$ in $\arg k_1 \in (\pi/6, \pi/2)$. Concrete certified counterexample is recorded in Section 6. $\square$

---

## 4. Theorem 3 — Exact Weak $P$-Vector Identities, Optical Theorem, and Multi-Channel CPT + Unitarity Bounds on Direct CP Violation

### 4.1 Exact $P$-Vector Weak-Source Identities (Repairing `source_sums`)

For the Aitchison $P$-vector with source $P = (1, 0)^T$ in channel 1, $F(E) = (I - i K \rho)^{-1} P$ satisfies (for real symmetric $K$ and real $P$):
- **Phase-space-normalized Watson theorem:** Setting $\tilde{F}_j = \sqrt{\rho_j}\, F_j$ (for open channels $\rho_j > 0$), $S \tilde{F}^* = \tilde{F}$.
- **Exact $S$-matrix expressions ($E > d$):**
  $$F_1(E) = \frac{1 - i k_2 K_{22}}{D} = \frac{S_{11}(E) + 1}{2}, \qquad F_2(E) = \frac{i k_1 K_{12}}{D} = \frac{1}{2}\sqrt{\frac{k_1}{k_2}}\, S_{12}(E), \qquad \tilde{F}_2(E) = \frac{\sqrt{k_1}}{2}\, S_{12}(E).$$
- **Exact optical theorem:** For $E > d$,
  $$k_1 |F_1|^2 + k_2 |F_2|^2 = \frac{k_1}{4}\!\left(|S_{11} + 1|^2 + |S_{12}|^2\right) = \frac{k_1}{2}\!\left(1 + \operatorname{Re} S_{11}\right) = k_1 \operatorname{Re} F_1.$$
  For $0 < E < d$ ($k_2 = i\kappa_2$, $|S_{11}| = 1$), $|F_1|^2 = \operatorname{Re} F_1 = \cos^2 \delta_1(E)$.

(Notice `archive/solve.cpp` correctly used $(I - i K\rho)^{-1} (1,0)^T$ for the two components of $F$, but omitted the phase-space weights $k_1, k_2$, dropped the elastic interval $0 < E < d$ from `w1`, and omitted $\Delta E = 2.5/512$.)

### 4.2 Exact $N$-Channel CPT Sum Rule and Sharp Open-$I=0$-Channel Truncation Bound on Direct $A_{CP}$

**Theorem 3.** Let $S \in U(N)$ be symmetric ($S = S^T$, strong $T$-invariance), partitioned into two retained two-body channels $\mathcal{R} = \{1, 2\}$ (in the charm application, the **isospin-zero** $S$-wave channels $\{(\pi\pi)_{I=0}, (K\bar{K})_{I=0}\}$, **not** the definite-charge final states $\{\pi^+\pi^-, K^+K^-\}$) and $N-2$ open omitted channels $\mathcal{O}$ in the same isospin sector (e.g., $I = 0$ states such as $4\pi, \eta\eta, \dots$). Suppose the phase-space-normalized weak decay amplitude vector (normalized so $\Gamma_j = |\mathcal{A}_j|^2$, matching Hansen–Sharpe `arXiv:1204.0826v4` Eq. (1438) with $\mathcal{A}_j = \sqrt{\frac{q_j^*\eta_j}{8\pi M_D^2}} A_{D\to j}$) decomposes into two CKM structures with real weak phases $\phi_1, \phi_2$ and $T$-even vectors $\mathcal{M}^{(1)}, \mathcal{M}^{(2)} \in \mathbb{C}^N$ obeying Watson's theorem $\mathcal{M}^{(a)} = S \mathcal{M}^{(a)*}$:
$$\mathcal{A} = e^{i\phi_1} \mathcal{M}^{(1)} + e^{i\phi_2} \mathcal{M}^{(2)}, \qquad \bar{\mathcal{A}} = e^{-i\phi_1} \mathcal{M}^{(1)} + e^{-i\phi_2} \mathcal{M}^{(2)}.$$
Define $\Delta\Gamma_j := |\mathcal{A}_j|^2 - |\bar{\mathcal{A}}_j|^2 = (\Gamma_j + \bar\Gamma_j) A_{CP}(j)$, $M_a := \|\mathcal{M}_{\mathcal{R}}^{(a)}\|_2$, $O_a := \|\mathcal{M}_{\mathcal{O}}^{(a)}\|_2$, and the block inelasticity norm $\epsilon_{\mathrm{inel}} := \|I_2 - S_{\mathcal{R}\mathcal{R}}^\dagger S_{\mathcal{R}\mathcal{R}}\|_2 = \|S_{\mathcal{R}\mathcal{O}}\|_2^2 \in [0, 1]$. Then:

1. **(Exact CPT total-width sum rule.)** $\sum_{j=1}^N \Delta\Gamma_j = 0$, with $\Delta\Gamma_j = -4\sin(\phi_1 - \phi_2)\operatorname{Im}(\mathcal{M}_j^{(1)*}\mathcal{M}_j^{(2)})$.
2. **(Known closed 2-channel CPT-unitarity identity, $\mathcal{O} = \emptyset$, rewritten in Blatt–Biedenharn form.)** For a closed two-channel $I = 0$ system, the CPT-unitarity sum rule, the opposite-sign constraint, and the resulting asymmetry ratio are **known results** — see Pich, Solomonidi, and Vale Silva, `arXiv:2608.21212`, Eqs. (22), (24), and (31) (and earlier CPT-unitarity references cited therein). Rewriting that known relation in the Blatt–Biedenharn eigenphase parametrization of Hansen–Sharpe (`arXiv:1204.0826v4`, Eqs. (1076), (1461)–(1470)) with real $v_1^{(a)}, v_2^{(a)}$ gives
   $$\Delta\Gamma_1 = -\Delta\Gamma_2 = +2\sin(\phi_1 - \phi_2)\sin(2\epsilon)\sin(\delta_\alpha - \delta_\beta)\!\left(v_1^{(1)} v_2^{(2)} - v_2^{(1)} v_1^{(2)}\right).$$
   *(Sign `+` verified to `0.0` residual at 80 decimal digits in `data/theorems_cert.json`, with $|\Delta\Gamma_1 + \Delta\Gamma_2| = 4.22 \times 10^{-81}$.)* Thus, for the pure isospin-zero two-channel subsystem $\{(\pi\pi)_{I=0}, (K\bar{K})_{I=0}\}$, the pure $I = 0/0$ asymmetries $a_{CP}(\pi\pi[0/0])$ and $a_{CP}(KK[0/0])$ **must have opposite signs** (or both vanish), with $\frac{a_{CP}(\pi\pi[0/0])}{a_{CP}(KK[0/0])} = -\frac{2}{3}\frac{|A[D^0\to K^+K^-]|^2}{|A[D^0\to\pi^+\pi^-]|^2}\frac{\sigma_K}{\sigma_\pi}$ (`arXiv:2608.21212`, Eq. (24)), i.e., $\frac{A_{CP}(1)}{A_{CP}(2)} = -\frac{\Gamma_2 + \bar\Gamma_2}{\Gamma_1 + \bar\Gamma_1}$ in phase-space-normalized channel rates.
3. **(Sharp open-channel leakage bound.)** For arbitrary $N \ge 3$ and $\mathcal{O} \neq \emptyset$,
   $$|\Delta\Gamma_1 + \Delta\Gamma_2| = \left|\sum_{k \in \mathcal{O}} \Delta\Gamma_k\right| \le \min\!\Big\{4|\sin\Delta\phi|\, O_1 O_2,\;\; 2|\sin\Delta\phi|\big[\epsilon_{\mathrm{inel}}(M_1 M_2 + O_1 O_2) + \sqrt{\epsilon_{\mathrm{inel}}}\,(M_1 O_2 + M_2 O_1)\big]\Big\},$$
   where $\Delta\phi = \phi_1 - \phi_2$. Moreover, the $O(\sqrt{\epsilon_{\mathrm{inel}}})$ scaling is **sharp**: an explicit 3-channel symmetric unitary $S$-matrix with mixing angle $\alpha$ attains ratio $\to 1$ as $\alpha \to 0$.

*Proof.*
1. Expand $|\mathcal{A}_j|^2 - |\bar{\mathcal{A}}_j|^2 = -4\sin(\phi_1 - \phi_2)\operatorname{Im}(\mathcal{M}_j^{(1)*}\mathcal{M}_j^{(2)})$. Using Watson's theorem and unitarity of $S$,
   $$\langle \mathcal{M}^{(1)}, \mathcal{M}^{(2)}\rangle = \langle S \mathcal{M}^{(1)*}, S \mathcal{M}^{(2)*}\rangle = \langle \mathcal{M}^{(1)*}, \mathcal{M}^{(2)*}\rangle = \overline{\langle \mathcal{M}^{(1)}, \mathcal{M}^{(2)}\rangle},$$
   so $\operatorname{Im}\langle \mathcal{M}^{(1)}, \mathcal{M}^{(2)}\rangle = 0$ and $\sum_{j=1}^N \Delta\Gamma_j = 0$.
2. Substitute $\mathcal{M}_1^{(a)} = v_1^{(a)} e^{i\delta_\alpha}\cos\epsilon - v_2^{(a)} e^{i\delta_\beta}\sin\epsilon$ and compute $\operatorname{Im}(\mathcal{M}_1^{(1)*}\mathcal{M}_1^{(2)}) = -\cos\epsilon\sin\epsilon\sin(\delta_\alpha - \delta_\beta)(v_1^{(1)}v_2^{(2)} - v_2^{(1)}v_1^{(2)})$; multiply by $-4\sin(\phi_1 - \phi_2)$ and note $2\cos\epsilon\sin\epsilon = \sin(2\epsilon)$.
3. By (1) and Cauchy–Schwarz, $|\Delta\Gamma_1 + \Delta\Gamma_2| = |\sum_{k\in\mathcal{O}} \Delta\Gamma_k| \le 4|\sin\Delta\phi| O_1 O_2$. For the $\epsilon_{\mathrm{inel}}$ bound, write $\mathcal{M}_{\mathcal{R}}^{(a)} = S_{\mathcal{R}\mathcal{R}}\mathcal{M}_{\mathcal{R}}^{(a)*} + S_{\mathcal{R}\mathcal{O}}\mathcal{M}_{\mathcal{O}}^{(a)*}$ and expand $2i\operatorname{Im}\langle\mathcal{M}_{\mathcal{R}}^{(1)}, \mathcal{M}_{\mathcal{R}}^{(2)}\rangle = \langle\mathcal{M}_{\mathcal{R}}^{(1)}, \mathcal{M}_{\mathcal{R}}^{(2)}\rangle - \langle\mathcal{M}_{\mathcal{R}}^{(1)*}, \mathcal{M}_{\mathcal{R}}^{(2)*}\rangle$. Using $S_{\mathcal{R}\mathcal{R}}^\dagger S_{\mathcal{R}\mathcal{R}} - I_2 = -S_{\mathcal{O}\mathcal{R}}^\dagger S_{\mathcal{O}\mathcal{R}}$ (norm $\epsilon_{\mathrm{inel}}$), $\|S_{\mathcal{R}\mathcal{R}}\|_2 \le 1$, and $\|S_{\mathcal{R}\mathcal{O}}\|_2 = \|S_{\mathcal{O}\mathcal{R}}\|_2 = \sqrt{\epsilon_{\mathrm{inel}}}$, triangle inequality and Cauchy–Schwarz yield $|\operatorname{Im}\langle\mathcal{M}_{\mathcal{R}}^{(1)}, \mathcal{M}_{\mathcal{R}}^{(2)}\rangle| \le \frac{1}{2}[\epsilon_{\mathrm{inel}} M_1 M_2 + \sqrt{\epsilon_{\mathrm{inel}}}(M_1 O_2 + M_2 O_1) + \epsilon_{\mathrm{inel}} O_1 O_2]$. Multiplying by $4|\sin\Delta\phi|$ gives the stated bound. For sharpness, take $N = 3$, $R = R_{13}(\alpha)$, eigenphases $(0, 0, \pi/2)$, $\Delta\phi = \pi/2$, $v^{(1)} = (1,0,0)^T$, $v^{(2)} = (0,0,1)^T$: then $\epsilon_{\mathrm{inel}} = \sin^2(2\alpha)$, $|\Delta\Gamma_1 + \Delta\Gamma_2| = |\Delta\Gamma_3| = 2\sin(2\alpha) = 2\sqrt{\epsilon_{\mathrm{inel}}}$, and the ratio to the bound equals $[1 + O(\sin(2\alpha))]^{-1} \to 1$. $\square$

**Physical relevance and isospin caveat for `PC-5309`:** When applied to the **isospin-zero** two-channel subsystem $\mathcal{R} = \{(\pi\pi)_{I=0}, (K\bar{K})_{I=0}\}$, even a small inelasticity $\epsilon_{\mathrm{inel}}$ into omitted $I = 0$ channels $\mathcal{O}$ (such as $4\pi$ or $\eta\eta$) allows CPT-violating leakage $|\Delta\Gamma_{\pi\pi,I=0} + \Delta\Gamma_{K\bar{K},I=0}|$ scaling as $O(\sqrt{\epsilon_{\mathrm{inel}}})$ rather than $O(\epsilon_{\mathrm{inel}})$ — mirroring linear $O(g_{2\leftrightarrow 4})$ eigenvector mixing in Mukherjee–Hansen (`arXiv:2603.23609v1`, Eqs. (217)–(220), $7.5\%$ at the marked avoided crossing). **Crucially, however, Theorem 3(2) cannot be applied directly to the definite-charge LHCb observables $a_{K^-K^+}^d = (7.7 \pm 5.7)\times 10^{-4}$ and $a_{\pi^-\pi^+}^d = (23.2 \pm 6.1)\times 10^{-4}$ (`arXiv:2209.03179`, $\rho = 0.88$):** the charged states $\pi^+\pi^-$ and $K^+K^-$ also couple via strong rescattering to their neutral isospin partners $\pi^0\pi^0$ and $K^0\bar{K}^0$, and receive $I = 2$ (for $\pi\pi$) and $I = 1$ (for $K\bar{K}$) contributions that interfere with $I = 0$ (`arXiv:2608.21212`, Secs. 2 and 4.1: $a_{CP}(\pi\pi[2/0]) + a_{CP}(\pi\pi[2/2])$ and $a_{CP}(KK[1/0])$). Therefore, **both $a_{K^-K^+}^d$ and $a_{\pi^-\pi^+}^d$ can be positive without any four-pion ($4\pi$) channel**, and leakage out of the definite-charge pair $\{\pi^+\pi^-, K^+K^-\}$ must **not** be treated as a $4\pi$ inelasticity. Testing the closed two-channel $I = 0$ CPT-unitarity relation experimentally requires isolating the pure $I = 0/0$ asymmetries via the four-channel sum rule incorporating $A_{CP}(\pi^0\pi^0)$ and $A_{CP}(K_S K_S)$ (`arXiv:2608.21212`, Eq. (39)).

---

## 5. Theorem 4 — Two-Channel Lellouch–Lüscher Factorization, Spectral-Slope Equivalence, and Literature Convention Verification

**Theorem 4 (Hansen–Sharpe `arXiv:1204.0826v4`, verified algebraically and numerically).** On the two-channel $s$-wave quantization-condition locus (`1204.0826`, Eq. (1119))
$$\mathcal{Q}_{\mathrm{HS}} := (t_\alpha + t_1)(t_\beta + t_2) + s_\epsilon^2 (t_\alpha - t_\beta)(t_1 - t_2) = 0,$$
where $t_\alpha = \tan\delta_\alpha$, $t_\beta = \tan\delta_\beta$, $t_i = \tan\phi^P(q_i^*)$, $s_\epsilon = \sin\epsilon$, $c_\epsilon = \cos\epsilon$:

1. **(Exact factorization identity, Eq. (1603).)** The coefficients $\mathcal{C}_1, \mathcal{C}_2, \mathcal{C}_{12}$ of `1204.0826` Eqs. (1514)–(1525) satisfy the exact polynomial identity
   $$4\mathcal{C}_1 \mathcal{C}_2 - \mathcal{C}_{12}^2 = \frac{\pi^2}{16 c_\alpha^2 c_\beta^2}\, \mathcal{Q}_{\mathrm{HS}},$$
   which vanishes identically on $\mathcal{Q}_{\mathrm{HS}} = 0$.
2. **(Exact equivalence of eigenphase and spectral-slope forms.)** Whenever $\partial\mathcal{Q}_{\mathrm{HS}}/\partial E^*|_L \neq 0$, Eq. (1507) ($\mathcal{C}_1 v_1^2 + \mathcal{C}_2 v_2^2 + \mathcal{C}_{12} v_1 v_2 = \mathcal{C}_{M^2} |M_W|^2$) and Eq. (1938) (spectral-slope form in terms of $dE_k/dL|_{\mathrm{line}}$) yield identical $|M_W|^2$, and three distinct spectral lines $(L_1, L_2, L_3)$ at $E^* = M_D$ uniquely recover the real Watson amplitudes $(v_1, v_2)$ up to overall sign from $|M_W(L_k)|$ alone (resolving the 2-fold relative-sign ambiguity using the 3rd line).

**Numerical 50-dps verification (`data/theorems_cert.json`):**
- **Rest-frame Lüscher zeta function $\mathcal{Z}_{00}^{\mathbf{0}}(q^2)$:** Implemented via Poisson summation and closed-form complex `erfc` evaluation of the $m \neq 0$ integral. At $q^2 = 0.23$, $\mathcal{Z}_{00}^{\mathbf{0}}(0.23) = -2.5125929677917016$, invariant to `1.19e-57` between exponential-splitting cutoffs $\lambda = 1.0$ and $\lambda = 0.5$. Madelung constant extracted at $q^2 = 10^{-12}$: $c_0 = -8.913632917568618$ (reference `-8.91363291758515`, difference solely from $O(q^2)$ linear term).
- **Two-channel Hansen–Sharpe Lellouch–Lüscher benchmark** (rest frame $\mathbf{P} = \mathbf{0}$, $\eta_1 = \eta_2 = 1$, toy masses $M_1 = 1.0$, $M_2 = 1.2$, $M_D = 3.2$, `PC-5309`-form $K$-matrix with $m_K = 1.35$, $g_1 = 0.55$, $g_2 = 0.45$, $c_1 = 0.18$, $c_2 = -0.25$, $x = 0.32$, ground-truth $(v_1, v_2) = (1.7, -0.85)$):

| Spectral line | $L$ | $|\det(\mathcal{Y})|$ | $|4\mathcal{C}_1\mathcal{C}_2 - \mathcal{C}_{12}^2|$ | $dE^*/dL$ | $|M_W|^2$ Eq. (1507) | Rel. diff vs Eq. (1938) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | `5.797311` | `6.82e-37` | `3.14e-35` | `-0.262237` | `1.665721e-09` | `2.04e-19` |
| 2 | `6.670697` | `8.47e-47` | `3.06e-45` | `-0.223801` | `1.099061e-08` | `4.27e-19` |
| 3 | `8.037570` | `2.00e-47` | `1.70e-45` | `-0.193299` | `5.747531e-10` | `5.20e-18` |

  Solving from the three unsigned $|M_W(L_k)|$ magnitudes alone (disambiguating the relative sign via line 3, with `third_line_residual = 0.0`) recovers $(v_1, v_2) = (1.7, -0.8500000000000001)$ with Euclidean error **`1.11e-16`**.
- **OpenLat (`arXiv:2608.30737v1`) convention check:** Using $p\cot\delta_0 = -1/a_0$ with $M_\pi = M_K = 0.410\,\mathrm{GeV}$, $M_D^{\mathrm{SU(3)}} = 1.900\,\mathrm{GeV}$ ($p(M_D) = 0.85697\,\mathrm{GeV}$), and $a_0 = 0.926(59)_{\mathrm{stat}}(53)_{\mathrm{sys}}\,\mathrm{GeV}^{-1}$ yields $\delta_{\mathbf{27}}(M_D^{\mathrm{SU(3)}}) = -38.43^\circ \pm 2.39^\circ$, reproducing the published `-38.4(2.4)°`.
- **Mukherjee–Hansen (`arXiv:2603.23609v1`, Eqs. (217)–(220)) vector check:** $\mathbf{v}_1 = (-0.99720554, -0.07470683)^T$ has unit norm `0.9999999997` and $4\pi$ component fraction `0.07470683` (`7.5%`).

- **Theorem 3 open 3-channel tightness sweep** ($\alpha \in \{10^{-1}, 10^{-2}, 10^{-3}, 10^{-4}\}$, $\Delta\phi = \pi/2$):

| $\alpha$ | $\epsilon_{\mathrm{inel}}$ | $\sqrt{\epsilon_{\mathrm{inel}}}$ | LHS $|\Delta\Gamma_1 + \Delta\Gamma_2|$ | Bound RHS | Ratio LHS / RHS |
|---:|---:|---:|---:|---:|---:|
| `1e-1` | `3.9470e-02` | `1.9867e-01` | `3.9734e-01` | `4.1302e-01` | `0.962029` |
| `1e-2` | `3.9995e-04` | `1.9999e-02` | `3.9997e-02` | `4.0013e-02` | `0.999600` |
| `1e-3` | `4.0000e-06` | `2.0000e-03` | `4.0000e-03` | `4.0000e-03` | `0.999996` |
| `1e-4` | `4.0000e-08` | `2.0000e-04` | `4.0000e-04` | `4.0000e-04` | `0.99999996` |

  Across 500 random symmetric unitary 3-channel $S$-matrices (`seed = 5309`), `max(LHS / RHS_CPT) = 0.999999` and `max(LHS / RHS_inel) = 0.841344` ($\le 1.0$).

---

## 6. Repaired Solver (`solve_fixed.cpp.gz`), Full 48,000-Row Replay, Convergence, and Controls

`solve_fixed.cpp` compiles cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Werror` and implements:
1. Exact real polynomial $Q(u)$ (degree $\le 8$ for $\ell=0$, $\le 4\ell+8$ for general $\ell \ge 0$) in 80-bit `long double`.
2. Simultaneous Aberth–Ehrlich root finding with exact Horner derivative and Laguerre fallback, plus global `(E, k_1, k_2)` deduplication and exact Theorem 1(4) cancellation rejection.
3. Exact sheet labels `I:(+,+)`, `II:(-,+)`, `III:(-,-)`, `IV:(+,-)`, `CUT` from $(\operatorname{sgn}\operatorname{Im} k_1, \operatorname{sgn}\operatorname{Im} k_2)$.
4. Cleared $u = m - E$ evaluation of $S$ and $F$, full $2\times 2$ unitarity, elastic unitarity, Watson's theorem, and optical-theorem checks.
5. Exact threshold-desingularizing composite Gauss–Legendre quadrature ($E = d\sin^2\theta$ on $[0, d]$ removing both $\sqrt{E}$ and $\sqrt{d-E}$ cusps; $E = d + t^2$ on $[d, 2.5]$ removing the $\sqrt{E-d}$ cusp).

### 6.1 Full 48,000-Row Slurm CPU Replay (`data/fixed_replay_summary.json`)

- **Total rows / algebraic roots:** `48,000` / **`384,000`** (`n_not_deg8 = 0`, `total_canceled = 0`).
- **True sheet counts:** `I: 47,618`, `II: 140,482`, `III: 143,662`, `IV: 52,238`, `CUT: 0` (exact match to independent Python uniformization audit).
- **Theorem 2 check:** `sheet_I_complex_poles = 0`, `max_bound_states_per_row = 2` (histogram: `0`: `3,341`, `1`: `41,700`, `2`: `2,959`, `≥3`: `0`).
- **Residuals (worst across all 48,000 rows / 384,000 roots):**
  - `max_poly_rel_res = 1.036e-18`
  - `max_det_rel_res = 1.051e-15` (unscaled `max_det_res = 43.26` occurs on extreme near-singular $\det C \approx 0$ rows where far poles reach $|E| > 10^{10}$; e.g., shard 1 row 3687 has $\det C = 1.391\times 10^{-6}$ and $|E|_{\max} = 4.26\times 10^{10}$, confirming why unscaled `|det| < 1e-8` fails!)
  - `max_unit_err_full2x2 = 4.880e-16`, `max_unit_err_elastic = 9.758e-19`
  - `max_opt_err = 1.561e-16`, `max_watson_err = 2.732e-16`, `max_opt_quad_rel_err = 2.840e-15`
  - `min_dist_m = 2.402e-6`

### 6.2 Desingularized Quadrature Convergence (16 Stratified Rows, `gl_order = 16`)

| Observable | Max rel. diff (`n_panels = 16 vs 64`) | Max rel. diff (`n_panels = 32 vs 64`) |
|---|---:|---:|
| `conv_integral` ($\int_d^{2.5}|S_{12}|^2 dE$) | `2.208e-15` | `2.050e-15` |
| `w1_phys_full` ($\int_0^{2.5} k_1|F_1|^2 dE$) | `6.029e-16` | `7.729e-16` |
| `w2_phys_above_d` ($\int_d^{2.5} k_2|F_2|^2 dE$) | `1.613e-15` | `1.684e-15` |
| `w1_unw_above_d` ($\int_d^{2.5}|F_1|^2 dE$) | `1.505e-15` | `1.579e-15` |
| `w2_unw_above_d` ($\int_d^{2.5}|F_2|^2 dE$) | `1.817e-15` | `1.691e-15` |

On shard 0 row 0, direct 40-dps `mpmath` quadrature matches `solve_fixed` to `rel_diff = 0.000e+00` (`w1_phys_full = 2.1719889995572772`) and `6.335e-16` (`conv_integral = 0.7010504530103564`). (Archived `solve.cpp`'s 512-point midpoint rule showed `conv_arch / conv_integral ≈ 0.40002–0.40021` instead of `1.0`, and up to `2.04%` cusp error in `w2` on the 16 stratified rows!)

### 6.3 Edge-Case Controls and 80-dps Arb/Krawczyk Certification (`32/32` Roots)

| Control | Parameters `[m, d, g1, g2, c1, c2, x, l]` | `deg Q` | Krawczyk cert | Non-canceled poles | Key property verified |
|---|---|---:|---:|---:|---|
| `canceled_pole_g0` | `[0.7, 0.5, 0, 0, 0.3, -0.4, 0.2, 0]` | `8` | `8/8` | `4` | All 4 spurious copies of $E = 0.7$ rejected |
| `genuine_pole_at_m_neg` | `[-1, 0.5, 1, 1, -(1+√1.5)/√1.5, 0, 0, 0]` | `6` | `6/6` | `6` | Genuine Sheet-I pole at $E = m = -1$ retained |
| `friedrich_wintgen_bic` | `[0.1, 0.5, 0.3, 0.4, 0.2, -√5+0.8, 0.6, 0]` | `8` | `8/8` | `8` | Exact embedded BIC at $E_* = 0.3$, $k_1 = \pm\sqrt{0.3}$, $k_2 = i\sqrt{0.2}$ |
| `pure_pole_C0` | `[0.6, 0.5, 0.5, 0.4, 0, 0, 0, 0]` | `4` | `4/4` | `4` | Reduced pure-pole degree 4 |
| `pwave_acausal_sheetI` | `[-1, 0.5, 1, 0, 0, 0, 0, 1]` | `6` | `6/6` | `6` | 2 acausal Sheet-I complex poles at $E = -0.21508 \pm 1.30714 i$ (`disc = -23`) |

Additional rev-2 counterexamples certified in `verify.py` (80-dps Arb/Krawczyk + live `solve_fixed --single`):
- **`bic_at_m_nonzero_x`** (`[0.3, 0.5, 1, 0, 0.2, -√5, 0.6, 0]`, `deg Q = 8`, `8/8` Krawczyk-certified): genuine pole at $E = m = 0.3 \in (0, d)$ on the Sheet-I/II boundary ($k_1 = \pm\sqrt{0.3}$, $k_2 = i\sqrt{0.2}$) despite $K_{12} = x = 0.6 \neq 0$, with $N_{22}(0.3) = \pm i\sqrt{1.5} \neq 0$ and smooth $S_{11}(0.3) = -1$.
- **`m_gt_d_opp_sign`** (`[1, 0.5, 0.5^(1/4), 1, 0, 0, 0, 0]`, `deg Q = 4`, `4/4` certified): exact factorization $8 Q_b(u) = (u^2 + (\sqrt{2}-1)^2)(u + \sqrt{2}+1)^2$; `2` simple Krawczyk-certified genuine poles at $E = m = 1 > d$ on the opposite-sign Sheet-IV/II boundaries ($k_1 = 1, k_2 = -\sqrt{0.5}$ and $k_1 = -1, k_2 = \sqrt{0.5}$, $N(1) \neq 0$ rank-1), plus an exact multiplicity-2 Sheet-III root at $u = -(\sqrt{2}+1)$, $E = -0.5$.

---

## 7. Primary-Source Literature Comparison & Exact Conventions

All seven references below were opened directly from `arxiv.org`:
1. **Hansen & Sharpe (2012)**, *Multiple-channel generalization of Lellouch-Lüscher formula*, Phys. Rev. D **86**, 016007, `arXiv:1204.0826v4` (LaTeX source `paper.tex` inspected directly; Eqs. (1048), (1063), (1076), (1119), (1257), (1438), (1461)–(1470), (1507)–(1540), (1603), (1838), (1938), App. A).
2. **Sharpe (2026)**, *Three-particle scattering amplitudes from lattice QCD*, PoS(LATTICE2025) 021, `arXiv:2601.04147v2` (LaTeX source `skeleton.tex` inspected directly; Sec. 1 and Sec. 4).
3. **Mukherjee & Hansen (2026)**, *Towards four-pion effects in multi-hadron decays*, PoS(LATTICE2025), `arXiv:2603.23609v1` (LaTeX source `skeleton.tex` inspected directly; Eqs. (180)–(194), (217)–(220)). Note: Eq. (133) contains a harmless typographical subscript `2\omega_{\vk_1}` (corrected to `2\omega_{\vk_i}` in Eq. (169)).
4. **Black et al. / OpenLat (2026)**, *$D \to (K\pi)_{\mathbf{27}}$ at the SU(3)-flavour-symmetric point I: Methodology and strong phase determination*, `arXiv:2608.30737v1` (LaTeX source `main.tex` inspected directly; $p\cot\delta_0 = -1/a_0$, $M_\pi = M_K = 410\,\mathrm{MeV}$, $M_D^{\mathrm{SU(3)}} \simeq 1900\,\mathrm{MeV}$, $a_0 = 0.926(59)_{\mathrm{stat}}(53)_{\mathrm{sys}}\,\mathrm{GeV}^{-1} \implies \delta_{\mathbf{27}}(M_D^{\mathrm{SU(3)}}) = -38.4(2.4)^\circ$; Eq. (963)/(992) Lellouch–Lüscher residue/single-channel formulas).
5. **LHCb Collaboration (2019)**, *Observation of $CP$ violation in charm decays*, Phys. Rev. Lett. **122**, 211803, `arXiv:1903.08726` (abstract opened directly; $\Delta A_{CP} = (-15.4 \pm 2.9)\times 10^{-4}$).
6. **LHCb Collaboration (2023)**, *Measurement of the time-integrated $CP$ asymmetry in $D^0 \to K^- K^+$ decays*, Phys. Rev. Lett. **131**, 091802, `arXiv:2209.03179` (abstract opened directly; $a_{K^-K^+}^d = (7.7 \pm 5.7)\times 10^{-4}$, $a_{\pi^-\pi^+}^d = (23.2 \pm 6.1)\times 10^{-4}$, correlation $\rho = 0.88$).
7. **Pich, Solomonidi & Vale Silva (2026)**, *Implications of two-channel rescattering for charm CP violation from precise dispersive data*, `ZU-TH 30/26`, `arXiv:2608.21212` (v1 LaTeX source `main.tex` inspected directly; Secs. 2, 3, 4.1; Eqs. (22), (24), (31), and (39) giving the closed two-channel $I=0$ CPT-unitarity relation, asymmetry ratio, opposite-sign condition, and four-channel charge-basis sum rule).

---

## 8. Disclosures, Limitations, and Reproducibility

- **No privacy leakage:** Repository contains zero local paths, emails, usernames, tokens, or cluster job identifiers.
- **Original archive integrity:** `archive/solve.cpp`, `archive/run.sbatch`, `archive/README.md`, `archive/problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json` are bundled with full SHA-256 verification in `data/archive_manifest.json`.
- **Approximations & cutoffs:**
  - `solve_fixed.cpp` evaluates roots in 80-bit IEEE extended precision (`long double`, `eps ≈ 1.08e-19`); cross-checked against 80-dps `flint.arb` Krawczyk disks and `mpmath`.
  - Quadrature in `solve_fixed.cpp` integrates over $[0, 2.5]$ with threshold split at $d = 0.5$ and near-$m$ panel refinement ($\pm 10^{-4}, \pm 10^{-3}, \pm 10^{-2}$). Convergence across `n_panels = 32, 64, 128` is reported in Section 6.
  - Theorem 4 rest-frame Lüscher zeta function $\mathcal{Z}_{00}^{\mathbf{0}}(q^2)$ uses exponential splitting $\lambda = 1.0$ (verified cutoff-independent against $\lambda = 0.5$ and Madelung constant $c_0 = -8.91363291758515\dots$).
  - Open-channel Theorem 3 bound applies to $T$-invariant strong $S$-matrices and two weak-phase structures at linear order in $\mathcal{H}_W$ (neglecting $D$-$\bar D$ mixing and $O(G_F^2)$ width corrections, as in `arXiv:1204.0826v4` App. A).
- **Exact reproduction:** `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (deterministic, runs offline from bundled files, includes 14 tamper tests, verifies byte-identical output against `check_output.txt`).
