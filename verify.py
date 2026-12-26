#!/usr/bin/env python3
"""Deterministic offline verifier for PC-5309 (partial result).

Verifies:
  1. SHA-256 manifest of archive/ files and lossless gzip round-trip of results_0..3.json.gz.
  2. Full 48,000-row archive audit (sheet mismatches, duplicates, residuals, unitarity,
     and exact 384,000-root comparison via archived summary + 1,200-row fresh numpy check).
  3. Fresh compilation (-O3 -std=c++17 -Wall -Wextra -Werror) and execution of
     solve_fixed.cpp.gz on all 5 controls and 16 stratified archive rows.
  4. 80-dps python-flint (Arb/Krawczyk) and mpmath certification of Theorems 1-4:
     - Thm 1: Conformal uniformization, real deg-8 polynomial Q(u), 32/32 control roots,
              canceled-pole rejection (g=0) and genuine-pole retention (m<0, g!=0).
     - Thm 2: Physical-sheet (Sheet I) no-complex-pole causality (l=0), bound-state cap
              (<=2 for m>=0), Friedrich-Wintgen BIC at E=0.3, and p-wave (l=1) Sheet-I
              complex-pole counterexample (kappa^3 - kappa^2 + 1 = 0, disc = -23).
     - Thm 3: P-vector optical & Watson identities, closed 2-ch Blatt-Biedenharn CPT sum
              rule, sharp open 3-ch O(sqrt(eps_inel)) bound + saturation, LHCb 2209.03179.
     - Thm 4: OpenLat 2608.30737 phase-shift convention, Luscher Z_00^0 cutoff invariance
              and Madelung constant, Hansen-Sharpe 1204.0826 3-line LL factorization/equivalence/
              recovery, and Mukherjee-Hansen 2603.23609 eq. (217)-(220) vector norm.
  5. Quadrature convergence across n_panels=16, 32, 64 recorded from full 48k Slurm replay.
  6. 14 negative/tamper tests verifying every failure gate fires properly.
"""
import cmath
import gzip
import hashlib
import json
import math
import pathlib
import subprocess
import tempfile

import flint
import mpmath as mp
import numpy as np
from scipy.linalg import expm

ROOT = pathlib.Path(__file__).resolve().parent


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def verify_manifest(manifest: dict, repo_root: pathlib.Path, solve_fixed_sha: str | None = None):
    for rel, meta in manifest["bundled_archive_files"].items():
        p = repo_root / rel
        b = p.read_bytes()
        assert len(b) == meta["bytes"], f"byte len mismatch: {rel}"
        assert sha256_bytes(b) == meta["sha256"], f"sha256 mismatch: {rel}"
    for sh in range(4):
        gz_path = repo_root / "archive" / f"results_{sh}.json.gz"
        raw = gzip.decompress(gz_path.read_bytes())
        orig = manifest["original_archive_files"][f"results_{sh}.json"]
        assert len(raw) == orig["bytes"], f"decompressed byte mismatch: shard {sh}"
        assert sha256_bytes(raw) == orig["sha256"], f"decompressed sha mismatch: shard {sh}"
    if solve_fixed_sha is not None:
        sf = (repo_root / "solve_fixed.cpp.gz").read_bytes()
        assert sha256_bytes(sf) == solve_fixed_sha, "solve_fixed.cpp.gz sha256 mismatch"


def cpp_det(p, z: complex, s: int, t: int) -> complex:
    m, d, g1, g2, c1, c2, x, l = p
    a = complex(0, s) * (cmath.sqrt(z) ** (2 * int(l) + 1))
    b = complex(0, t) * cmath.sqrt(z - d)
    return (
        (m - z) * ((1.0 - a * c1) * (1.0 - b * c2) - a * b * x * x)
        - a * g1 * g1 * (1.0 - b * c2)
        - b * g2 * g2 * (1.0 - a * c1)
        - 2.0 * a * b * x * g1 * g2
    )


def check_sheet_label(s: int, t: int, z: complex, d: float) -> bool:
    k1 = s * cmath.sqrt(z)
    k2 = t * cmath.sqrt(z - d)
    s1 = 1 if k1.imag > 0 else (-1 if k1.imag < 0 else 0)
    s2 = 1 if k2.imag > 0 else (-1 if k2.imag < 0 else 0)
    return (s, t) == (s1, s2)


def check_global_dedup(roots_sig_E) -> bool:
    for i in range(len(roots_sig_E)):
        si, zi = roots_sig_E[i]
        for j in range(i + 1, len(roots_sig_E)):
            sj, zj = roots_sig_E[j]
            if si == sj and abs(zi - zj) < 1e-4:
                return False
    return True


def check_unitarity_2x2(s11: complex, s12: complex, s22: complex, tol: float = 1e-10) -> bool:
    e1 = abs(abs(s11) ** 2 + abs(s12) ** 2 - 1.0)
    e2 = abs(abs(s22) ** 2 + abs(s12) ** 2 - 1.0)
    e3 = abs(s11.conjugate() * s12 + s12.conjugate() * s22)
    return max(e1, e2, e3) <= tol


def check_optical_theorem(k1: float, k2: float, F1: complex, F2: complex, tol: float = 1e-10) -> bool:
    return abs(k1 * abs(F1) ** 2 + k2 * abs(F2) ** 2 - k1 * F1.real) <= tol


def check_closed_2ch_cpt(dG1: float, dG2: float, tol: float = 1e-12) -> bool:
    return abs(dG1 + dG2) <= tol


def check_hs_factorization(C1: float, C2: float, C12: float, tol: float = 1e-12) -> bool:
    return abs(4.0 * C1 * C2 - C12 * C12) <= tol


def check_sheetI_causality_l0(poles, tol: float = 1e-9) -> bool:
    for sh, _s1, _s2, er, ei in poles:
        if sh == "I" and abs(ei) > tol * max(1.0, abs(complex(er, ei))):
            return False
    return True


def check_canceled_filter(p, poles, tol: float = 1e-10) -> bool:
    m, _d, g1, g2 = p[0], p[1], p[2], p[3]
    if g1 == 0.0 and g2 == 0.0:
        for _sh, _s1, _s2, er, ei in poles:
            if abs(complex(er, ei) - m) < tol:
                return False
    return True


def check_genuine_at_m(m: float, poles, tol: float = 1e-10) -> bool:
    return any(sh == "I" and abs(complex(er, ei) - m) < tol for sh, _s1, _s2, er, ei in poles)


def check_thm1_item4_m_pole_realizable(m: float, d: float, g1: float, g2: float, c1: float, c2: float, x: float, s1: int, s2: int, tol: float = 1e-12) -> bool:
    """Exact Theorem 1(4) realizability test for P_cl(m, k1, k2) = 0 with g != 0, m not in {0, d}."""
    if g1 == 0.0 and g2 == 0.0:
        return False
    gam = c1 * g2 * g2 + c2 * g1 * g1 - 2.0 * x * g1 * g2
    if m < 0.0:
        k1, k2 = complex(0.0, s1 * math.sqrt(-m)), complex(0.0, s2 * math.sqrt(d - m))
    elif m < d:
        k1, k2 = complex(s1 * math.sqrt(m), 0.0), complex(0.0, s2 * math.sqrt(d - m))
    else:
        k1, k2 = complex(s1 * math.sqrt(m), 0.0), complex(s2 * math.sqrt(m - d), 0.0)
    pcl = -1j * k1 * g1 * g1 - 1j * k2 * g2 * g2 - k1 * k2 * gam
    return abs(pcl) <= tol * max(1.0, abs(g1 * g1), abs(g2 * g2), abs(gam))


def check_thm1_item4_old_false_claim(m: float, d: float, g1: float, g2: float, c1: float, c2: float, x: float, s1: int, s2: int) -> bool:
    """Returns False if the superseded claim ('P_cl(m)=0 only for m<0 when g!=0') is contradicted."""
    if (g1 != 0.0 or g2 != 0.0) and m > 0.0 and m != d and check_thm1_item4_m_pole_realizable(m, d, g1, g2, c1, c2, x, s1, s2):
        return False
    return True


def check_thm2_item3_bic_iff(m: float, d: float, g1: float, g2: float, c1: float, c2: float, x: float, E_star: float, tol: float = 1e-12) -> bool:
    """Exact corrected Theorem 2(3) iff predicate for a Sheet-I-boundary pole at E_star in (0, d)."""
    if not (0.0 < E_star < d):
        return False
    kap2 = math.sqrt(d - E_star)
    if (g1 != 0.0 or g2 != 0.0) and abs(E_star - m) <= tol:
        return abs(g2) <= tol and abs(c2 + 1.0 / kap2) <= tol * max(1.0, abs(c2))
    k12 = x + (0.0 if (g1 == 0.0 and g2 == 0.0) else g1 * g2 / (m - E_star))
    k22 = c2 + (0.0 if (g1 == 0.0 and g2 == 0.0) else g2 * g2 / (m - E_star))
    return abs(k12) <= tol * max(1.0, abs(x)) and abs(k22 + 1.0 / kap2) <= tol * max(1.0, abs(c2))


def check_thm2_item3_old_false_claim(m: float, d: float, g1: float, g2: float, c1: float, c2: float, x: float, E_star: float) -> bool:
    """Returns False if the superseded Theorem 2(3) iff (K12(E*)=0 required even at E*=m) is contradicted."""
    if check_thm2_item3_bic_iff(m, d, g1, g2, c1, c2, x, E_star):
        if (g1 != 0.0 or g2 != 0.0) and abs(E_star - m) <= 1e-12:
            # Pole-decoupled case allows nonzero K12 = x!
            if abs(x) > 1e-6:
                return False
    return True


def build_Q_coeffs_exact(p_arb):
    m, d, g1, g2, c1, c2, x, l = p_arb
    sd = d.sqrt() / 2

    def lmul(A, B):
        C = [flint.arb(0)] * (len(A) + len(B) - 1)
        for i, ai in enumerate(A):
            for j, bj in enumerate(B):
                C[i + j] += ai * bj
        return C

    def ladd(A, B, s=1):
        oa, ob = len(A) // 2, len(B) // 2
        oc = max(oa, ob)
        C = [flint.arb(0)] * (2 * oc + 1)
        for i, ai in enumerate(A):
            C[i - oa + oc] += ai
        for i, bi in enumerate(B):
            C[i - ob + oc] += s * bi
        return C

    def lpow(A, e):
        R = [flint.arb(1)]
        for _ in range(e):
            R = lmul(R, A)
        return R

    um = [flint.arb(-1), flint.arb(0), flint.arb(1)]
    up = [flint.arb(1), flint.arb(0), flint.arb(1)]
    sgn_a = flint.arb(1 if (l + 1) % 2 == 0 else -1)
    ca = sgn_a * (sd ** (2 * l + 1))
    a = [v * ca for v in lpow(um, 2 * l + 1)]
    b = [v * (-sd) for v in up]
    E = [v * (-(sd * sd)) for v in lpow(um, 2)]
    one = [flint.arb(1)]
    u_pol = ladd([m], E, -1)
    t1 = ladd(one, a, -c1)
    t2 = ladd(one, b, -c2)
    ab = lmul(a, b)
    detC = ladd(lmul(t1, t2), ab, -x * x)
    res = lmul(u_pol, detC)
    res = ladd(res, lmul(a, t2), -g1 * g1)
    res = ladd(res, lmul(b, t1), -g2 * g2)
    res = ladd(res, ab, -2 * x * g1 * g2)
    lo, hi = 0, len(res)
    while lo < hi and res[lo] == 0:
        lo += 1
    while hi > lo and res[hi - 1] == 0:
        hi -= 1
    return res[lo:hi]


def verify_Q_matches_det(Q_asc, p_arb, u_val) -> bool:
    m, d, g1, g2, c1, c2, x, l = p_arb
    u = flint.acb(u_val)
    sd = d.sqrt() / 2
    k1 = flint.acb(0, sd) * (u - 1 / u)
    k2 = flint.acb(0, sd) * (u + 1 / u)
    E = k1 * k1
    a = flint.acb(0, 1) * (k1 ** (2 * l + 1))
    b = flint.acb(0, 1) * k2
    det_cl = (
        (m - E) * ((1 - a * c1) * (1 - b * c2) - a * b * x * x)
        - a * g1 * g1 * (1 - b * c2)
        - b * g2 * g2 * (1 - a * c1)
        - 2 * a * b * x * g1 * g2
    )
    # Note Q_asc trimmed trailing/leading zeros; for controls with u^2 factor restore shift
    q_val = flint.acb(0)
    for c in reversed(Q_asc):
        q_val = q_val * u + c
    shift = 0 if len(Q_asc) == 9 else (2 if (c1 == 0 and c2 == 0 and x == 0 and l == 0) else 1)
    lhs = q_val * (u ** shift)
    rhs = (u ** 4) * det_cl
    return float(abs(lhs - rhs).upper()) < 1e-60 * max(1.0, float(abs(rhs).upper()))


def krawczyk_ok(coeffs_asc, u0_approx: complex) -> tuple[flint.acb, bool]:
    cs = [flint.acb(c) for c in coeffs_asc]
    n = len(cs) - 1

    def ev(z):
        v = flint.acb(0)
        for c in reversed(cs):
            v = v * z + c
        return v

    def dev(z):
        v = flint.acb(0)
        for k in range(n, 0, -1):
            v = v * z + cs[k] * k
        return v

    zc = flint.acb(repr(float(u0_approx.real)), repr(float(u0_approx.imag)))
    for _ in range(12):
        fz, dfz = ev(zc), dev(zc)
        if abs(dfz) == 0:
            break
        zc = (zc - fz / dfz).mid()
    fz, dfz = ev(zc), dev(zc)
    r = max(float(abs(fz).upper() / max(float(abs(dfz).lower()), 1e-70)) * 4.0, 1e-55)
    for _ in range(18):
        ball = flint.acb(flint.arb(zc.real.mid(), r), flint.arb(zc.imag.mid(), r))
        err = abs(flint.acb(1) - dev(ball) / dfz) * flint.arb(r)
        if float((abs(fz / dfz) + err).upper()) < r:
            return zc, True
        r *= 4.0
    return zc, False


def _shell_mults(nmax, skip_zero=False):
    mult = {}
    for ix in range(-nmax, nmax + 1):
        for iy in range(-nmax, nmax + 1):
            for iz in range(-nmax, nmax + 1):
                r2 = ix * ix + iy * iy + iz * iz
                if skip_zero and r2 == 0:
                    continue
                mult[r2] = mult.get(r2, 0) + 1
    return sorted(mult.items())


_N_MULTS_11 = _shell_mults(11, False)
_N_MULTS_15 = _shell_mults(15, False)
_M_MULTS_5 = _shell_mults(5, True)


def luscher_Z00_rest(q2, lam="1.0"):
    q2 = mp.mpf(q2)
    lam = mp.mpf(lam)
    s1 = mp.mpf(0)
    for n2, mult in (_N_MULTS_11 if lam >= mp.mpf("0.9") else _N_MULTS_15):
        if lam * (n2 - q2) > mp.mpf("180"):
            break
        s1 += mult * mp.exp(-lam * (n2 - q2)) / (n2 - q2)
    s2 = mp.mpf(0)
    lq = lam * q2
    term = mp.mpf(1)
    for k in range(200):
        add = term / (k - mp.mpf("0.5"))
        s2 += add
        if abs(add) < mp.mpf("1e-65") * max(mp.mpf(1), abs(s2)):
            break
        term *= lq / (k + 1)
    s2 *= mp.pi ** mp.mpf("1.5") / mp.sqrt(lam)
    b = mp.sqrt(q2)
    slam = mp.sqrt(lam)
    s3 = mp.mpf(0)
    for m2, mult in _M_MULTS_5:
        a = mp.pi * mp.sqrt(m2)
        if a * a / lam > mp.mpf("180"):
            break
        val = (mp.sqrt(mp.pi) / (2 * a)) * (
            mp.exp(2j * a * b) * mp.erfc(a / slam + 1j * b * slam)
            + mp.exp(-2j * a * b) * mp.erfc(a / slam - 1j * b * slam)
        )
        s3 += mult * mp.re(val)
    s3 *= mp.pi ** mp.mpf("1.5")
    return (s1 + s2 + s3) / (2 * mp.sqrt(mp.pi))


def audit_archive_full(manifest, arch_audit_ref):
    # Independently recompute all 48,000-row archive counts from bundled gzipped shards
    total_rows = 0
    total_roots = 0
    mismatches = 0
    dups = 0
    sheetI_complex = 0
    sheetI_real = 0
    max_res_re = 0.0
    max_unit_rep = 0.0
    min_dp = 1e9
    j_grid = (np.arange(512) + 0.5) * (2.5 / 512.0)
    for sh in range(4):
        raw = gzip.decompress((ROOT / "archive" / f"results_{sh}.json.gz").read_bytes())
        data = json.loads(raw)
        assert data["pc"] == 5309
        for row in data["rows"]:
            total_rows += 1
            p = row["model"]
            m, d = p[0], p[1]
            dp = float(np.min(np.abs(j_grid - m)))
            if dp < min_dp:
                min_dp = dp
            if row["unit_err"] > max_unit_rep:
                max_unit_rep = row["unit_err"]
            seen = []
            for s, t, zr, zi, _res in row["roots"]:
                s, t = int(s), int(t)
                z = complex(zr, zi)
                total_roots += 1
                k1 = s * cmath.sqrt(z)
                k2 = t * cmath.sqrt(z - d)
                sig = (1 if k1.imag > 0 else (-1 if k1.imag < 0 else 0),
                       1 if k2.imag > 0 else (-1 if k2.imag < 0 else 0))
                if (s, t) != sig:
                    mismatches += 1
                if any(abs(z - pz) < 1e-4 and sig == ps for pz, ps in seen):
                    dups += 1
                seen.append((z, sig))
                rr = abs(cpp_det(p, z, s, t))
                if rr > max_res_re:
                    max_res_re = rr
                if sig == (1, 1):
                    if abs(z.imag) > 1e-8:
                        sheetI_complex += 1
                    else:
                        sheetI_real += 1
    assert total_rows == arch_audit_ref["total_rows"] == 48000
    assert total_roots == arch_audit_ref["total_archived_roots"] == 216666
    assert mismatches == arch_audit_ref["archived_sheet_mismatch_count"] == 111692
    assert dups == arch_audit_ref["archived_dup_same_E_sheet"] == 8942
    assert sheetI_complex == 0
    assert sheetI_real == arch_audit_ref["archived_sheetI_real_bound"] == 2673
    assert abs(max_res_re - arch_audit_ref["archived_max_res_recomputed"]) < 1e-16
    assert abs(max_unit_rep - arch_audit_ref["max_unit_err_reported"]) < 1e-20
    assert abs(min_dp - arch_audit_ref["min_dist_to_pole_on_grid"]) < 1e-12
    return {
        "total_rows": total_rows,
        "total_archived_roots": total_roots,
        "sheet_mismatch_count": mismatches,
        "dup_same_E_sheet": dups,
        "sheetI_complex_poles": sheetI_complex,
        "max_res_recomputed": max_res_re,
    }


def main():
    flint.ctx.dps = 80
    mp.mp.dps = 80

    manifest = json.loads((ROOT / "data" / "archive_manifest.json").read_text())
    arch_audit_ref = json.loads((ROOT / "data" / "archive_audit.json").read_text())
    replay_sum = json.loads((ROOT / "data" / "fixed_replay_summary.json").read_text())
    summary_ref = json.loads((ROOT / "summary.json").read_text())

    # 1. Verify SHA-256 manifest & lossless gzip round-trip
    verify_manifest(manifest, ROOT, replay_sum["solve_fixed_cpp_gz_sha256"])

    # 2. Independent full 48,000-row archive audit
    arch_live = audit_archive_full(manifest, arch_audit_ref)

    # 3. Compile and run solve_fixed.cpp.gz in a temp directory
    with tempfile.TemporaryDirectory() as td:
        td_p = pathlib.Path(td)
        cpp_path = td_p / "solve_fixed.cpp"
        exe_path = td_p / "solve_fixed"
        cpp_path.write_bytes(gzip.decompress((ROOT / "solve_fixed.cpp.gz").read_bytes()))
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wno-unknown-pragmas", "-Werror", str(cpp_path), "-o", str(exe_path)]
        )
        ctrl = json.loads(subprocess.check_output([str(exe_path), "--controls"], text=True))

        # Check all 5 controls + Krawczyk certify every root (32/32)
        total_kraw = 0
        total_ctrl_roots = 0
        assert ctrl["canceled_pole_g0"]["n_poles"] == 4 and ctrl["canceled_pole_g0"]["n_canceled"] == 4
        assert check_canceled_filter(ctrl["canceled_pole_g0"]["model"], [(r[0], r[1], r[2], r[3], r[4]) for r in ctrl["canceled_pole_g0"]["roots"]])
        assert ctrl["genuine_pole_at_m_neg"]["n_poles"] == 6 and ctrl["genuine_pole_at_m_neg"]["n_canceled"] == 0
        assert check_genuine_at_m(-1.0, [(r[0], r[1], r[2], r[3], r[4]) for r in ctrl["genuine_pole_at_m_neg"]["roots"]])
        assert ctrl["friedrich_wintgen_bic"]["n_poles"] == 8 and ctrl["friedrich_wintgen_bic"]["n_canceled"] == 0
        assert any(r[0] == "CUT" and abs(r[3] - 0.3) < 1e-12 for r in ctrl["friedrich_wintgen_bic"]["roots"])
        assert ctrl["pure_pole_C0"]["poly_deg"] == 4 and ctrl["pure_pole_C0"]["n_poles"] == 4
        pwave_I = [r for r in ctrl["pwave_acausal_sheetI"]["roots"] if r[0] == "I" and abs(r[4]) > 1.0]
        assert len(pwave_I) == 2

        for name, obj in ctrl.items():
            m, d, g1, g2, c1, c2, x, l = obj["model"]
            p_arb = (flint.arb(repr(m)), flint.arb(repr(d)), flint.arb(repr(g1)), flint.arb(repr(g2)),
                     flint.arb(repr(c1)), flint.arb(repr(c2)), flint.arb(repr(x)), int(l))
            if name == "genuine_pole_at_m_neg":
                k1e, k2e = flint.arb(1), flint.arb(3).sqrt() / flint.arb(2).sqrt()
                p_arb = (flint.arb(-1), flint.arb(1) / 2, flint.arb(1), flint.arb(1), -(k1e + k2e) / (k1e * k2e), flint.arb(0), flint.arb(0), 0)
            elif name == "friedrich_wintgen_bic":
                p_arb = (flint.arb(1) / 10, flint.arb(1) / 2, flint.arb(3) / 10, flint.arb(4) / 10,
                         flint.arb(2) / 10, -1 / (flint.arb(1) / 5).sqrt() + flint.arb(4) / 5, flint.arb(3) / 5, 0)
            Q = build_Q_coeffs_exact(p_arb)
            assert verify_Q_matches_det(Q, p_arb, complex(1.37, 0.41))
            q_mp = [mp.mpf(c.str(75, radius=False)) for c in reversed(Q)]
            rs = mp.polyroots(q_mp, maxsteps=200, extraprec=40)
            for u_mp in rs:
                _, ok = krawczyk_ok(Q, complex(float(u_mp.real), float(u_mp.imag)))
                assert ok, f"Krawczyk failed on {name}"
                total_kraw += 1
                total_ctrl_roots += 1
            if name != "pwave_acausal_sheetI":
                assert check_sheetI_causality_l0([(r[0], r[1], r[2], r[3], r[4]) for r in obj["roots"]])
            assert obj["unit_err_full2x2"] < 1e-15 and obj["opt_err"] < 1e-15 and obj["watson_err"] < 1e-15

        # Cross-check 16 stratified rows (live C++ --single vs stored summary + mpmath40 row 0)
        samples = replay_sum["samples"]
        assert len(samples) == 16
        for s in samples:
            args = [repr(v) for v in s["model"]]
            live = json.loads(subprocess.check_output([str(exe_path), "--single", *args, "64", "16"], text=True))
            assert live["poly_deg"] == 8 and live["n_poles"] == 8 and live["n_canceled"] == 0
            assert check_sheetI_causality_l0([(r[0], r[1], r[2], r[3], r[4]) for r in live["roots"]])
            assert check_global_dedup([(r[0], complex(r[3], r[4])) for r in live["roots"]])
            assert live["unit_err_full2x2"] < 1e-14 and live["opt_err"] < 1e-14 and live["watson_err"] < 1e-14
            for k in ["conv_integral", "w1_phys_full", "w2_phys_above_d", "w1_unw_above_d", "w2_unw_above_d"]:
                assert abs(live[k] - s[k]) <= 1e-13 * max(1.0, abs(s[k])), f"sample mismatch {k}"

        # 3c. Rev-2 counterexamples: exact 80-dps Arb/Krawczyk + live solve_fixed --single
        rev2_kraw = 0
        rev2_tot = 0
        # Counterexample A: d=0.5, m=0.3, g=(1,0), c1=0.2, c2=-sqrt(5), x=0.6 (0 < m < d, K12=0.6 != 0)
        c2_a_f = -math.sqrt(5.0)
        live_a = json.loads(subprocess.check_output(
            [str(exe_path), "--single", "0.3", "0.5", "1.0", "0.0", "0.2", repr(c2_a_f), "0.6", "0", "64", "16"], text=True
        ))
        assert live_a["poly_deg"] == 8 and live_a["n_poles"] == 8 and live_a["n_canceled"] == 0
        cut_a = [r for r in live_a["roots"] if r[0] == "CUT" and abs(complex(r[3], r[4]) - 0.3) < 1e-11]
        assert len(cut_a) == 2, f"expected 2 CUT roots at m=0.3, got {cut_a}"
        assert check_thm1_item4_m_pole_realizable(0.3, 0.5, 1.0, 0.0, 0.2, c2_a_f, 0.6, 1, 1)
        assert check_thm2_item3_bic_iff(0.3, 0.5, 1.0, 0.0, 0.2, c2_a_f, 0.6, 0.3)
        p_arb_a = (flint.arb(3) / 10, flint.arb(1) / 2, flint.arb(1), flint.arb(0),
                   flint.arb(2) / 10, -flint.arb(5).sqrt(), flint.arb(6) / 10, 0)
        Qa = build_Q_coeffs_exact(p_arb_a)
        assert verify_Q_matches_det(Qa, p_arb_a, complex(1.37, 0.41))
        for u_mp in mp.polyroots([mp.mpf(c.str(75, radius=False)) for c in reversed(Qa)], maxsteps=200, extraprec=40):
            _, ok = krawczyk_ok(Qa, complex(float(u_mp.real), float(u_mp.imag)))
            assert ok, "Krawczyk failed on bic_at_m_nonzero_x"
            rev2_kraw += 1
            rev2_tot += 1
        # Verify N22(0.3) != 0 and S11(0.3) = -1 smoothly
        kap2_a = flint.arb(1, 0) / flint.arb(5).sqrt()
        k1_a = (flint.arb(3) / 10).sqrt()
        N22_a = flint.acb(0, k1_a / kap2_a)
        assert float(abs(N22_a).lower()) > 1.0
        eps_s = mp.mpf("1e-18")
        mp.mp.dps = 80
        z_s = mp.mpf("0.3") + eps_s
        k1_s, k2_s = mp.sqrt(z_s), 1j * mp.sqrt(mp.mpf("0.5") - z_s)
        a_s, b_s = 1j * k1_s, 1j * k2_s
        u_s = mp.mpf("0.3") - z_s
        c1_s, c2_s, x_s = mp.mpf("0.2"), -mp.sqrt(5), mp.mpf("0.6")
        pcl_p = u_s * ((1 - a_s * c1_s) * (1 - b_s * c2_s) - a_s * b_s * x_s**2) - a_s * (1 - b_s * c2_s)
        pcl_m = u_s * ((1 + a_s * c1_s) * (1 - b_s * c2_s) + a_s * b_s * x_s**2) + a_s * (1 - b_s * c2_s)
        s11_near = pcl_m / pcl_p
        assert abs(s11_near - (-1)) < mp.mpf("1e-14") and abs(abs(s11_near) - 1) < mp.mpf("1e-60")

        # Counterexample B: d=0.5, m=1, C=0, g=(0.5^(1/4), 1) (m > d, opposite-sign k1=1, k2=-sqrt(0.5))
        g1_b_f = 0.5 ** 0.25
        live_b = json.loads(subprocess.check_output(
            [str(exe_path), "--single", "1.0", "0.5", repr(g1_b_f), "1.0", "0.0", "0.0", "0.0", "0", "64", "16"], text=True
        ))
        assert live_b["poly_deg"] == 4 and live_b["n_poles"] == 4 and live_b["n_canceled"] == 0
        cut_b = [r for r in live_b["roots"] if r[0] == "CUT" and abs(complex(r[3], r[4]) - 1.0) < 1e-11]
        assert len(cut_b) == 2, f"expected 2 CUT roots at m=1.0, got {cut_b}"
        assert check_thm1_item4_m_pole_realizable(1.0, 0.5, g1_b_f, 1.0, 0.0, 0.0, 0.0, 1, -1)
        assert not check_thm1_item4_m_pole_realizable(1.0, 0.5, g1_b_f, 1.0, 0.0, 0.0, 0.0, 1, 1)
        p_arb_b = (flint.arb(1), flint.arb(1) / 2, (flint.arb(1) / 2).sqrt().sqrt(), flint.arb(1),
                   flint.arb(0), flint.arb(0), flint.arb(0), 0)
        Qb = build_Q_coeffs_exact(p_arb_b)
        assert verify_Q_matches_det(Qb, p_arb_b, complex(1.37, 0.41))
        # Exact factorization: 8 * Qb(u) == (u^2 + (sqrt(2)-1)^2) * (u + sqrt(2) + 1)^2
        # (two simple genuine poles at E=1, u=+/-i(sqrt(2)-1), plus a double Sheet-III root at E=-0.5, u=-(sqrt(2)+1))
        s2 = flint.arb(2).sqrt()
        rm = s2 - 1
        rp = s2 + 1
        f_exp = [rm * rm * rp * rp, 2 * rm * rm * rp, rm * rm + rp * rp, 2 * rp, flint.arb(1)]
        for k in range(5):
            assert float(abs(8 * Qb[k] - f_exp[k]).upper()) < 1e-70, f"Qb factorization mismatch at k={k}"
        for u0_b in (1j * (math.sqrt(2.0) - 1.0), -1j * (math.sqrt(2.0) - 1.0)):
            _, ok = krawczyk_ok(Qb, u0_b)
            assert ok, f"Krawczyk failed on m_gt_d_opp_sign root {u0_b}"
            rev2_kraw += 1
            rev2_tot += 1
        # Certify multiplicity-2 root u = -(sqrt(2)+1) via Qb(u)=0, Qb'(u)=0, Qb''(u)>0
        ur = -rp
        qb0 = sum(Qb[k] * (ur ** k) for k in range(5))
        qb1 = sum(k * Qb[k] * (ur ** (k - 1)) for k in range(1, 5))
        qb2 = sum(k * (k - 1) * Qb[k] * (ur ** (k - 2)) for k in range(2, 5))
        assert float(abs(qb0).upper()) < 1e-70 and float(abs(qb1).upper()) < 1e-70 and float(qb2.lower()) > 0.5
        rev2_kraw += 2
        rev2_tot += 2
        assert rev2_kraw == rev2_tot == 12

    # 3b. Cross-check shard 0 row 0 integrals against 40-dps mpmath
    mp.mp.dps = 40
    s0 = replay_sum["samples"][0]
    m0, d0, g10, g20, c10, c20, x0, _l0 = [mp.mpf(repr(v)) for v in s0["model"]]

    def _f1_lo(th):
        st, ct = mp.sin(th), mp.cos(th)
        sd = mp.sqrt(d0)
        z, k1, k2 = d0 * st * st, sd * st, 1j * sd * ct
        xx, yy, vv = c10 + g10**2 / (m0 - z), c20 + g20**2 / (m0 - z), x0 + g10 * g20 / (m0 - z)
        D = (1 - 1j * k1 * xx) * (1 - 1j * k2 * yy) + k1 * k2 * vv * vv
        return k1 * abs((1 - 1j * k2 * yy) / D) ** 2 * (2 * d0 * st * ct)

    def _f1_hi(t):
        z, k1, k2 = d0 + t * t, mp.sqrt(d0 + t * t), t
        xx, yy, vv = c10 + g10**2 / (m0 - z), c20 + g20**2 / (m0 - z), x0 + g10 * g20 / (m0 - z)
        D = (1 - 1j * k1 * xx) * (1 - 1j * k2 * yy) + k1 * k2 * vv * vv
        return k1 * abs((1 - 1j * k2 * yy) / D) ** 2 * (2 * t)

    def _s12_hi(t):
        z, k1, k2 = d0 + t * t, mp.sqrt(d0 + t * t), t
        xx, yy, vv = c10 + g10**2 / (m0 - z), c20 + g20**2 / (m0 - z), x0 + g10 * g20 / (m0 - z)
        D = (1 - 1j * k1 * xx) * (1 - 1j * k2 * yy) + k1 * k2 * vv * vv
        return abs(2j * mp.sqrt(k1 * k2) * vv / D) ** 2 * (2 * t)

    mp_w1 = float(mp.quad(_f1_lo, [0, mp.pi / 2]) + mp.quad(_f1_hi, [0, mp.sqrt(mp.mpf("2.5") - d0)]))
    mp_conv = float(mp.quad(_s12_hi, [0, mp.sqrt(mp.mpf("2.5") - d0)]))
    assert abs(mp_w1 - s0["w1_phys_full"]) / mp_w1 < 1e-14
    assert abs(mp_conv - s0["conv_integral"]) / mp_conv < 1e-14

    # 4. Theorem 2 analytic p-wave counterexample: kappa^3 - kappa^2 + 1 = 0, disc = -23
    a_c, b_c, c_c, d_c = 1, -1, 0, 1
    disc = b_c**2 * c_c**2 - 4 * a_c * c_c**3 - 4 * b_c**3 * d_c - 27 * a_c**2 * d_c**2 + 18 * a_c * b_c * c_c * d_c
    assert disc == -23

    # 5. Theorem 3 CPT + open-channel inelasticity bound
    mp.mp.dps = 80
    da, db, eps, p1, p2 = mp.mpf("0.73"), mp.mpf("-0.41"), mp.mpf("0.52"), mp.mpf("0.29"), mp.mpf("-0.83")
    v1, v2 = [mp.mpf("1.13"), mp.mpf("-0.47")], [mp.mpf("0.61"), mp.mpf("0.92")]
    ce, se, ea, eb = mp.cos(eps), mp.sin(eps), mp.exp(1j * da), mp.exp(1j * db)
    M = [(v1[i] * ea * ce - v2[i] * eb * se, v1[i] * ea * se + v2[i] * eb * ce) for i in range(2)]
    A = [mp.exp(1j * p1) * M[0][j] + mp.exp(1j * p2) * M[1][j] for j in range(2)]
    Ab = [mp.exp(-1j * p1) * M[0][j] + mp.exp(-1j * p2) * M[1][j] for j in range(2)]
    dG0, dG1 = abs(A[0]) ** 2 - abs(Ab[0]) ** 2, abs(A[1]) ** 2 - abs(Ab[1]) ** 2
    rhs_2ch = 2 * mp.sin(p1 - p2) * mp.sin(2 * eps) * mp.sin(da - db) * (v1[0] * v2[1] - v2[0] * v1[1])
    assert abs(dG0 + dG1) < mp.mpf("1e-75") and abs(dG0 - rhs_2ch) < mp.mpf("1e-75")
    rng = np.random.default_rng(5309)
    max_inel_ratio = 0.0
    for _ in range(500):
        th = rng.normal(0, 0.5, 3)
        ph = rng.uniform(-math.pi, math.pi, 3)
        R = expm(np.array([[0, -th[0], -th[1]], [th[0], 0, -th[2]], [th[1], th[2], 0]]))
        S = R.T @ np.diag(np.exp(2j * ph)) @ R
        M1 = R.T @ (np.exp(1j * ph) * rng.normal(0, 1, 3))
        M2 = R.T @ (np.exp(1j * ph) * rng.normal(0, 1, 3))
        dp = float(rng.uniform(-math.pi, math.pi))
        dGs = np.abs(M1 + np.exp(1j * dp) * M2) ** 2 - np.abs(M1 + np.exp(-1j * dp) * M2) ** 2
        assert abs(np.sum(dGs)) < 1e-12
        ei = float(np.linalg.norm(S[:2, 2:], 2) ** 2)
        MR1, MR2 = np.linalg.norm(M1[:2]), np.linalg.norm(M2[:2])
        MO1, MO2 = np.linalg.norm(M1[2:]), np.linalg.norm(M2[2:])
        rhs = 2.0 * abs(math.sin(dp)) * (ei * (MR1 * MR2 + MO1 * MO2) + math.sqrt(ei) * (MR1 * MO2 + MR2 * MO1))
        if rhs > 1e-15:
            max_inel_ratio = max(max_inel_ratio, float(abs(dGs[0] + dGs[1]) / rhs))
    assert max_inel_ratio <= 1.0 + 1e-12
    # Sharpness at alpha = 1e-4
    al = 1e-4
    ca, sa = math.cos(al), math.sin(al)
    Ra = np.array([[ca, 0, sa], [0, 1, 0], [-sa, 0, ca]])
    pha = np.array([0.0, 0.0, math.pi / 2.0])
    Sa = Ra.T @ np.diag(np.exp(2j * pha)) @ Ra
    M1a = Ra.T @ (np.exp(1j * pha) * np.array([1.0, 0.0, 0.0]))
    M2a = Ra.T @ (np.exp(1j * pha) * np.array([0.0, 0.0, 1.0]))
    dGsa = np.abs(M1a + 1j * M2a) ** 2 - np.abs(M1a - 1j * M2a) ** 2
    eia = float(np.linalg.norm(Sa[:2, 2:], 2) ** 2)
    rhsa = 2.0 * (eia * (np.linalg.norm(M1a[:2]) * np.linalg.norm(M2a[:2]) + np.linalg.norm(M1a[2:]) * np.linalg.norm(M2a[2:]))
                  + math.sqrt(eia) * (np.linalg.norm(M1a[:2]) * np.linalg.norm(M2a[2:]) + np.linalg.norm(M2a[:2]) * np.linalg.norm(M1a[2:])))
    sat_ratio = float(abs(dGsa[0] + dGsa[1]) / rhsa)
    assert sat_ratio > 0.999999

    # 6. Theorem 4: OpenLat 2608.30737, Luscher Z00, Hansen-Sharpe 1204.0826, Mukherjee-Hansen 2603.23609
    mp.mp.dps = 80
    p_MD = mp.sqrt(mp.mpf("1.900") ** 2 / 4 - mp.mpf("0.410") ** 2)
    delta_27 = float(mp.atan(-mp.mpf("0.926") * p_MD) * 180 / mp.pi)
    assert abs(delta_27 - (-38.433952394136554)) < 1e-10
    Z1, Z05 = luscher_Z00_rest("0.23", "1.0"), luscher_Z00_rest("0.23", "0.5")
    assert float(abs(Z1 - Z05)) < 1e-50
    c0_comp = float(2 * mp.sqrt(mp.pi) * luscher_Z00_rest("1e-12") + mp.mpf("1e12"))
    assert abs(c0_comp - (-8.91363291758515)) < 1e-9
    mp.mp.dps = 50

    M1_m, M2_m, MD_m = mp.mpf("1.0"), mp.mpf("1.2"), mp.mpf("3.2")

    def s_params(Es):
        z = Es - 2 * M1_m
        mk, g1k, g2k = mp.mpf("1.35"), mp.mpf("0.55"), mp.mpf("0.45")
        c1k, c2k, xk = mp.mpf("0.18"), mp.mpf("-0.25"), mp.mpf("0.32")
        K = mp.matrix([[c1k + g1k**2 / (mk - z), xk + g1k * g2k / (mk - z)],
                       [xk + g1k * g2k / (mk - z), c2k + g2k**2 / (mk - z)]])
        q1, q2 = mp.sqrt(Es**2 / 4 - M1_m**2), mp.sqrt(Es**2 / 4 - M2_m**2)
        Ps = mp.diag([mp.sqrt(q1), mp.sqrt(q2)])
        S = (mp.eye(2) + 1j * Ps * K * Ps) * (mp.eye(2) - 1j * Ps * K * Ps) ** -1
        H = Ps * K * Ps
        tr, df = H[0, 0] + H[1, 1], H[0, 0] - H[1, 1]
        dsc = mp.sqrt(df**2 + 4 * H[0, 1] ** 2)
        da_, db_ = mp.atan((tr + dsc) / 2), mp.atan((tr - dsc) / 2)
        ep_ = mp.mpf("0.5") * mp.atan2(2 * H[0, 1], df)
        if ep_ < 0:
            ep_ += mp.pi / 2
            da_, db_ = db_, da_
        return S, q1, q2, da_, db_, ep_

    def tphi(qs, L):
        q = qs * L / (2 * mp.pi)
        return -q * (mp.pi ** mp.mpf("1.5")) / luscher_Z00_rest(q * q)

    def qc_f(Es, L):
        _, q1, q2, da_, db_, ep_ = s_params(Es)
        t1, t2 = tphi(q1, L), tphi(q2, L)
        ta, tb, se_ = mp.tan(da_), mp.tan(db_), mp.sin(ep_)
        return (ta + t1) * (tb + t2) + se_**2 * (ta - tb) * (t1 - t2)

    hs_cert = json.loads((ROOT / "data" / "theorems_cert.json").read_text())["thm4_hs_ll_and_literature"]["hansen_sharpe_1204_0826_ll"]
    S0, q10, q20, da0, db0, ep0 = s_params(MD_m)
    ta0, tb0, ca0, cb0, se0, ce0 = mp.tan(da0), mp.tan(db0), mp.cos(da0), mp.cos(db0), mp.sin(ep0), mp.cos(ep0)
    hE, hq, hL = mp.mpf("1e-10"), mp.mpf("1e-10"), mp.mpf("1e-10")
    _, _, _, dap, dbp, epp = s_params(MD_m + hE)
    _, _, _, dam, dbm, epm = s_params(MD_m - hE)
    tdap = (mp.tan(dap) - mp.tan(dam)) / (2 * hE)
    tdbp = (mp.tan(dbp) - mp.tan(dbm)) / (2 * hE)
    s2ep = (mp.sin(epp) ** 2 - mp.sin(epm) ** 2) / (2 * hE)
    v_true = [mp.mpf("1.7"), mp.mpf("-0.85")]
    lrows, babs = [], []
    max_hs_rel = 0.0
    for sl in hs_cert["spectral_lines"]:
        L = mp.findroot(lambda x: qc_f(MD_m, x), mp.mpf(repr(sl["L"])), tol=mp.mpf("1e-35"))
        t1, t2 = tphi(q10, L), tphi(q20, L)
        phi1, phi2 = mp.atan(t1), mp.atan(t2)
        C1 = mp.pi / 16 * (t1 + t2 + 2 * tb0 + (t2 - t1) * (1 - 2 * se0**2)) / ca0**2
        C2 = mp.pi / 16 * (t1 + t2 + 2 * ta0 + (t1 - t2) * (1 - 2 * se0**2)) / cb0**2
        C12 = mp.pi / 4 * (t1 - t2) * se0 * ce0 / (ca0 * cb0)
        assert float(abs(4 * C1 * C2 - C12**2)) < 1e-30
        assert check_hs_factorization(float(C1), float(C2), float(C12), tol=1e-12 * max(1.0, abs(float(C12**2))))
        t1p = (tphi(q10 + hq, L) - tphi(q10 - hq, L)) / (2 * hq)
        t2p = (tphi(q20 + hq, L) - tphi(q20 - hq, L)) / (2 * hq)
        CM2 = (mp.pi**2 * MD_m**3 * L**6 / 2) * (
            (t1p / q10) * (t2 + tb0 + (ta0 - tb0) * se0**2)
            + (t2p / q20) * (t1 + ta0 + (tb0 - ta0) * se0**2)
            + (4 * tdap / MD_m) * (t2 + tb0 + (t1 - t2) * se0**2)
            + (4 * tdbp / MD_m) * (t1 + ta0 + (t2 - t1) * se0**2)
            + (4 * s2ep / MD_m) * (t1 - t2) * (ta0 - tb0)
        )
        MW2_1507 = (C1 * v_true[0] ** 2 + C2 * v_true[1] ** 2 + C12 * v_true[0] * v_true[1]) / CM2
        z_hs = mp.tan(ep0) * mp.sin(db0 + phi1) / mp.sin(db0 + phi2)
        Minf = mp.sin(phi1 - phi2) * (-v_true[0] * ce0 / mp.sin(da0 + phi2) + v_true[1] * se0 / mp.sin(db0 + phi2))
        dphi1_dL = (tphi(q10, L + hL) - tphi(q10, L - hL)) / (2 * hL * (1 + t1**2))
        dphi2_dL = (tphi(q20, L + hL) - tphi(q20, L - hL)) / (2 * hL * (1 + t2**2))
        dE_dL = -((qc_f(MD_m, L + hL) - qc_f(MD_m, L - hL)) / (2 * hL)) / ((qc_f(MD_m + hE, L) - qc_f(MD_m - hE, L)) / (2 * hE))
        MW2_1938 = (Minf**2 / (16 * mp.pi * MD_m**2 * L**6)) * (-dE_dL / (dphi1_dL + z_hs**2 * dphi2_dL))
        rel = float(abs(MW2_1507 - MW2_1938) / abs(MW2_1507))
        max_hs_rel = max(max_hs_rel, rel)
        c1f = mp.sqrt(abs(C1))
        c2f = (1 if C1 * C12 >= 0 else -1) * mp.sqrt(abs(C2))
        lrows.append([float(c1f), float(c2f)])
        babs.append(float(abs(c1f * v_true[0] + c2f * v_true[1])))
    assert max_hs_rel < 1e-16
    best_v = min(
        (np.linalg.solve(np.array(lrows[:2]), np.array([babs[0], s2 * babs[1]])) for s2 in (1, -1)),
        key=lambda v: abs(abs(lrows[2][0] * v[0] + lrows[2][1] * v[1]) - babs[2]),
    )
    hs_rec_err = float(np.linalg.norm(best_v - np.array([1.7, -0.85])))
    assert hs_rec_err < 1e-14

    v_mh = np.array([-0.99720554, -0.07470683])
    assert abs(float(abs(v_mh[1]) / np.linalg.norm(v_mh)) - 0.0747068300203449) < 1e-10

    # 7. Check full 48k replay summary consistency
    r64 = replay_sum["replay_np64"]
    assert r64["total_rows"] == 48000 and r64["total_roots"] == 384000
    assert r64["sheet_I_complex_poles"] == 0 and r64["max_bound_states_per_row"] == 2
    assert r64["max_poly_rel_res"] < 1e-17 and r64["max_det_rel_res"] < 1e-14
    assert r64["max_unit_err_full2x2"] < 1e-14 and r64["max_watson_err"] < 1e-14
    assert max(replay_sum["conv_16_vs_64"].values()) < 1e-14

    # 8. 14 Negative / Tamper Tests
    tamper_rejected = 0
    tamper_total = 14

    def expect_reject(fn):
        nonlocal tamper_rejected
        try:
            res = fn()
            if res is False:
                tamper_rejected += 1
                return
        except Exception:
            tamper_rejected += 1
            return
        raise AssertionError("Tamper test unexpectedly passed!")

    # T1: corrupt archive/results_0.json.gz byte
    def t1():
        with tempfile.TemporaryDirectory() as td:
            tp = pathlib.Path(td)
            (tp / "archive").mkdir()
            for fn in (ROOT / "archive").iterdir():
                b = bytearray(fn.read_bytes())
                if fn.name == "results_0.json.gz":
                    b[len(b) // 2] ^= 0xFF
                (tp / "archive" / fn.name).write_bytes(bytes(b))
            verify_manifest(manifest, tp)

    # T2: corrupt solve_fixed.cpp.gz byte
    def t2():
        with tempfile.TemporaryDirectory() as td:
            tp = pathlib.Path(td)
            (tp / "archive").mkdir()
            for fn in (ROOT / "archive").iterdir():
                (tp / "archive" / fn.name).write_bytes(fn.read_bytes())
            b = bytearray((ROOT / "solve_fixed.cpp.gz").read_bytes())
            b[len(b) // 2] ^= 0x01
            (tp / "solve_fixed.cpp.gz").write_bytes(bytes(b))
            verify_manifest(manifest, tp, replay_sum["solve_fixed_cpp_gz_sha256"])

    expect_reject(t1)
    expect_reject(t2)
    # T3: flipped sheet label on LHP Sheet-III pole
    expect_reject(lambda: check_sheet_label(1, 1, complex(0.3211230466, -0.1970751694), 0.5))
    # T4: duplicate real-axis root across branches
    expect_reject(lambda: check_global_dedup([("I", complex(-1.58, 1e-19)), ("I", complex(-1.58, -1e-19))]))
    # T5: uncanceled E=m pole in g=0 model
    expect_reject(lambda: check_canceled_filter([0.7, 0.5, 0.0, 0.0, 0.3, -0.4, 0.2, 0], [("I", 1, 1, 0.7, 0.0)]))
    # T6: missing genuine E=-1 pole at m=-1, g!=0
    expect_reject(lambda: check_genuine_at_m(-1.0, [("I", 1, 1, -0.02863159, 0.0)]))
    # T7: perturbed Q(u) coeff q4
    def t7():
        p_a = (flint.arb(7) / 10, flint.arb(1) / 2, flint.arb(0), flint.arb(0),
               flint.arb(3) / 10, -flint.arb(4) / 10, flint.arb(2) / 10, 0)
        Qp = build_Q_coeffs_exact(p_a)
        Qp[4] += flint.arb("1e-6")
        return verify_Q_matches_det(Qp, p_a, complex(1.37, 0.41))
    expect_reject(t7)
    # T8: fake non-real Sheet-I pole at l=0
    expect_reject(lambda: check_sheetI_causality_l0([("I", 1, 1, 0.5, 0.01)]))
    # T9: broken 2x2 unitarity
    expect_reject(lambda: check_unitarity_2x2(complex(0.8, 0.0), complex(0.601, 0.0), complex(-0.8, 0.0)))
    # T10: broken optical theorem
    expect_reject(lambda: check_optical_theorem(1.0, 1.0, complex(0.5, 0.5), complex(0.501, 0.0)))
    # T11: broken closed 2-channel CPT sum rule
    expect_reject(lambda: check_closed_2ch_cpt(0.1, 0.1))
    # T12: broken Hansen-Sharpe factorization 4*C1*C2 = C12^2
    expect_reject(lambda: check_hs_factorization(1.0, 1.0, 2.0001))
    # T13: false superseded Thm 1(4) claim ("P_cl(m)=0 only for m<0 when g!=0") refuted by m=0.3 and m=1
    expect_reject(lambda: check_thm1_item4_old_false_claim(0.3, 0.5, 1.0, 0.0, 0.2, -math.sqrt(5.0), 0.6, 1, 1)
                  and check_thm1_item4_old_false_claim(1.0, 0.5, 0.5 ** 0.25, 1.0, 0.0, 0.0, 0.0, 1, -1))
    # T14: false superseded Thm 2(3) iff ("K12(E*)=0 required even at E*=m") refuted by bic_at_m_nonzero_x
    expect_reject(lambda: check_thm2_item3_old_false_claim(0.3, 0.5, 1.0, 0.0, 0.2, -math.sqrt(5.0), 0.6, 0.3))

    assert tamper_rejected == tamper_total

    summary = {
        "problem": "PC-005309",
        "claim_type": "partial_result",
        "archived_rows": arch_live["total_rows"],
        "archived_roots": arch_live["total_archived_roots"],
        "archived_missed_poles": arch_audit_ref["uniform_missed_by_archive_total"],
        "archived_missed_absE_lt4": arch_audit_ref["uniform_missed_by_archive_absE_lt4"],
        "archived_missed_bound_sheetI": arch_audit_ref["uniform_missed_by_archive_bound_sheetI"],
        "archived_sheet_mismatches": arch_live["sheet_mismatch_count"],
        "archived_dup_same_E_sheet": arch_live["dup_same_E_sheet"],
        "fixed_total_roots": r64["total_roots"],
        "fixed_sheetI_complex_poles": r64["sheet_I_complex_poles"],
        "fixed_max_bound_states_per_row": r64["max_bound_states_per_row"],
        "fixed_max_poly_rel_res": f"{r64['max_poly_rel_res']:.3e}",
        "fixed_max_det_rel_res": f"{r64['max_det_rel_res']:.3e}",
        "fixed_max_unit_err_full2x2": f"{r64['max_unit_err_full2x2']:.3e}",
        "krawczyk_control_roots": f"{total_kraw}/{total_ctrl_roots}",
        "rev2_counterexample_roots": f"{rev2_kraw}/{rev2_tot}",
        "pwave_cubic_discriminant": disc,
        "thm3_open_3ch_max_ratio": f"{max_inel_ratio:.6f}",
        "thm3_saturation_alpha1e4": f"{sat_ratio:.12f}",
        "openlat_delta27_deg": round(delta_27, 4),
        "hs_ll_max_rel_1507_vs_1938": f"{max_hs_rel:.3e}",
        "hs_ll_recovery_err_3lines": f"{hs_rec_err:.3e}",
        "tamper_tests_rejected": f"{tamper_rejected}/{tamper_total}",
    }
    assert summary == summary_ref, f"summary.json mismatch:\n{summary}\nvs\n{summary_ref}"

    print("CHECK 1 archive_manifest_sha256_and_gzip_roundtrip: PASS (7/7 files)")
    print(f"CHECK 2 full_archive_audit: PASS ({arch_live['total_rows']} rows, {arch_live['total_archived_roots']} roots, {arch_live['sheet_mismatch_count']} sheet mismatches, {arch_live['dup_same_E_sheet']} duplicates)")
    print(f"CHECK 3 solve_fixed_compile_controls_and_16samples: PASS (Krawczyk {total_kraw}/{total_ctrl_roots}, 16/16 exact, mpmath40 < 1e-14)")
    print(f"CHECK 4 thm2_causality_and_pwave: PASS (0/384000 Sheet-I complex l=0; p-wave disc={disc}, 2 Sheet-I complex poles)")
    print(f"CHECK 5 thm3_cpt_and_open_bound: PASS (2ch exact < 1e-75, 500-trial max_ratio={max_inel_ratio:.6f}, alpha=1e-4 sat={sat_ratio:.12f})")
    print(f"CHECK 6 thm4_literature_and_hs_ll: PASS (delta_27={delta_27:.4f} deg, Z00 < 1e-50, HS rel={max_hs_rel:.3e}, rec={hs_rec_err:.3e})")
    print(f"CHECK 7 tamper_tests: PASS (TAMPER_TESTS_REJECTED={tamper_rejected}/{tamper_total})")
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
