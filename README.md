# PC-5309: Coupled-Channel $K$-Matrix Audit, Exact Uniformization, Causality & Direct-CP Bounds, and Multi-Channel Lellouch–Lüscher Verification (Partial Result)

**Status:** **Partial result** (does **not** solve the open lattice QCD problem `PC-005309`).  
**Problem:** [PC-5309 — First-principles lattice QCD calculation of multi-hadron charm weak decay amplitudes and CP violation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-005309)

## Scope and Honest Disclosure

`PC-005309` asks for a first-principles lattice QCD calculation of $D^0 \to \pi^+\pi^-$ and $D^0 \to K^+K^-$ weak decay amplitudes, their CP conjugates, $\Delta A_{CP}$, and controlled continuum/volume/channel-truncation uncertainties including four-pion ($4\pi$) channels. That frontier problem remains **open** (`arXiv:2601.04147v2`, Sec. 1 and Sec. 4).

This repository bundles, audits, and repairs the precomputed 48,000-row dimensionless two-channel $K$-matrix archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`), proves four rigorous results (Theorems 1–4 in [proof.md](proof.md)), and reconciles conventions with the primary literature:
- **Hansen & Sharpe (2012)**, *Phys. Rev. D* **86**, 016007 (`arXiv:1204.0826v4`)
- **Sharpe (2026)**, *PoS(LATTICE2025)* 021 (`arXiv:2601.04147v2`)
- **Mukherjee & Hansen (2026)**, *PoS(LATTICE2025)* (`arXiv:2603.23609v1`)
- **Black et al. / OpenLat (2026)** (`arXiv:2608.30737v1`)
- **LHCb (2019)**, *Phys. Rev. Lett.* **122**, 211803 (`arXiv:1903.08726`)
- **LHCb (2023)**, *Phys. Rev. Lett.* **131**, 091802 (`arXiv:2209.03179`)
- **Pich, Solomonidi & Vale Silva (2026)**, `ZU-TH 30/26` (`arXiv:2608.21212`)

No lattice QCD ensembles, weak-Hamiltonian renormalization, physical mass calibration, $4\pi$ quantization condition (QC4), or Standard Model $\Delta A_{CP}$ prediction are computed here.

## Headline Findings

1. **Full 48,000-row archive audit (`archive/results_0..3.json.gz`):**
   - Exact algebraic pole count via conformal uniformization: **`384,000`** (`48,000 × 8`, `deg Q = 8` for every row).
   - Archived roots: `216,666`, with **`176,271 / 384,000` (`45.9%`) missed poles** (`47,997 / 48,000` rows miss ≥1 pole; **`63,822`** missed inside `|E| < 4`; **`46,093 / 47,618` (`96.8%`)** of physical-sheet bound states missed).
   - **`111,692 / 216,666` (`51.55%`)** archived roots have mislabeled Riemann-sheet signs (`(s, t) != (sgn Im k_1, sgn Im k_2)`).
   - **`8,942`** duplicate entries of identical `(E, sheet)` poles across branch cuts (`Re E < 0`).
   - Missing $\Delta E = 2.5/512$, omitted $[0, d]$ elastic channel-1 contribution, omitted phase-space weights $k_j$, unguarded `1/(m - E)`, `setprecision(10)` truncation, incomplete unitarity check, and no canceled-pole rejection at $E = m$.
2. **Rigorous Theorems 1–4 ([proof.md](proof.md)):**
   - **Theorem 1:** Biholomorphic uniformization $u = -i(k_1+k_2)/\sqrt{d}$ mapping all 4 sheets onto $\mathbb{C}^\times$ partitioned by $|u|=1$ and $\operatorname{Re} u = 0$, exact real degree-8 polynomial $Q(u) \in \mathbb{R}[u]$, and sharp rank-1 residue criterion at $E = m$ across all three regimes $m < 0$ (any sheet, $\gamma = -g_1^2/(s_2\kappa_2) - g_2^2/(s_1\kappa_1)$), $0 < m < d$ ($g_2 = 0, c_2 = -s_2/\sqrt{d-m}$ with arbitrary $c_1, x$, e.g. $d=0.5, m=0.3, g=(1,0), c_1=0.2, c_2=-\sqrt{5}, x=0.6$), and $m > d$ (impossible on Sheet-I/III boundaries, possible on opposite-sign Sheet-II/IV boundaries iff $\gamma = 0, g_1^4 m = g_2^4(m-d)$, e.g. $d=0.5, m=1, C=0, g=(0.5^{1/4}, 1)$).
   - **Theorem 2:** Exact physical-sheet (Sheet I) no-complex-pole causality theorem for arbitrary $N$-channel $s$-wave ($\ell=0$) real symmetric $C$ + positive-residue pole sums, sharp bound-state cap $N + M_-$ ($\le 2$ for `PC-5309` with $m \ge 0$), exact complete `iff` characterization of embedded BICs on $(0, d)$ covering both the finite-$K(E_*)$ case ($K_{12}(E_*) = 0, K_{22}(E_*) = -1/\sqrt{d-E_*}$) and the pole-decoupled $E_* = m, g \neq 0$ case ($g_2 = 0, c_2 = -1/\sqrt{d-m}$, arbitrary $c_1, x$), and analytic/Arb-certified $p$-wave ($\ell = 1$) Sheet-I complex-pole counterexample ($\kappa^3 - \kappa^2 + 1 = 0$, $\Delta = -23$).
   - **Theorem 3:** Exact $P$-vector optical/Watson identities, known closed 2-channel $I=0$ CPT-unitarity asymmetry identity (`arXiv:2608.21212`, Eqs. (22), (24), (31)) rewritten in Blatt–Biedenharn form, and sharp open-$I=0$-channel $O(\sqrt{\epsilon_{\mathrm{inel}}})$ leakage bound (tightness ratio `> 0.999999` at $\alpha = 10^{-4}$; applies to omitted $I=0$ channels coupled to $\{(\pi\pi)_{I=0}, (K\bar{K})_{I=0}\}$, **not** a $4\pi$ proxy for the definite-charge pair $\{\pi^+\pi^-, K^+K^-\}$, which also couples to $\pi^0\pi^0, K^0\bar{K}^0$ and receives $I=2, 1$ interferences).
   - **Theorem 4:** Exact algebraic proof & 50-dps verification of Hansen–Sharpe `arXiv:1204.0826v4` factorization ($4\mathcal{C}_1\mathcal{C}_2 = \mathcal{C}_{12}^2$), eigenphase vs. spectral-slope LL equivalence (`< 1e-17`), 3-line $(v_1, v_2)$ recovery (`< 1e-14`), OpenLat `arXiv:2608.30737v1` phase shift ($\delta_{\mathbf{27}} = -38.43^\circ \pm 2.39^\circ$ vs. `-38.4(2.4)°`), and Mukherjee–Hansen `arXiv:2603.23609v1` Eq. (217)–(220) mixing norm (`7.47%`).
3. **Repaired solver (`solve_fixed.cpp.gz`):**
   - Compiles cleanly with `g++ -O3 -std=c++17 -Wall -Wextra -Werror`.
   - Aberth–Ehrlich solver in 80-bit `long double` on $Q(u)$ recovers all `384,000 / 384,000` poles (`max_poly_rel_res ≤ 1.04e-18`, `max_det_rel_res ≤ 1.05e-15`, `max_unit_err_full2x2 ≤ 4.88e-16`, `0` non-real Sheet-I poles, `max_bound_states_per_row = 2`).
   - Exact trigonometric/parabolic threshold desingularization ($E = d\sin^2\theta$ on $[0, d]$, $E = d + t^2$ on $[d, 2.5]$) drives composite Gauss–Legendre convergence to machine precision (`~1e-15` vs. `40`-dps `mpmath`).

## Repository Contents

- `archive/` — Original `solve.cpp`, `README.md`, `problem.json`, and lossless `gzip -9 -n` copies of `results_0..3.json`. (Original Slurm submission script omitted to avoid publishing cluster account/path metadata; its compute parameters were `-N 1 -c 128 --ntasks=1 --array=0-3 -t 01:00:00`, `OMP_NUM_THREADS=128`, `./solve 5309 $i results_$i.json`.)
- `solve_fixed.cpp.gz` — Repaired C++17 solver (supports `--replay`, `--single`, and `--controls`).
- `proof.md` — Complete mathematical proofs, line-by-line code audit, literature comparisons, and disclosures.
- `log.md` — Chronological research and verification log.
- `summary.json` — Machine-readable canonical summary matching `verify.py`'s `SUMMARY_JSON` line.
- `data/` — `archive_manifest.json`, `archive_audit.json`, `fixed_replay_summary.json`, `theorems_cert.json`.
- `verify.py`, `verify.sh`, `check_output.txt` — Offline deterministic verification suite (with 14 tamper tests) and captured stdout.
- `trace/events.jsonl` — Redacted research trace (`pc-trace/1`-compatible JSONL with timestamps).

## Reproduction

Requires `g++` (C++17) and Python 3 with `numpy`, `scipy`, `mpmath`, and `python-flint` (Arb).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Running twice produces byte-identical output matching `check_output.txt`, with `TAMPER_TESTS_REJECTED=14/14`.
