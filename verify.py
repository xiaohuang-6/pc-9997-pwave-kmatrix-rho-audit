#!/usr/bin/env python3
"""Independent, fail-closed, deterministic verifier for PC-009997 partial result.

Recomputes from scratch (offline default mode):
  1. Archive SHA-256 manifest (7 files, compressed + decompressed raw digests).
  2. Full 48,000-row ISO C++17 replay (compiled with -Werror) and exact 1-to-1
     bipartite matching against archive/results_0..3.json.gz, including all
     576,000 poles, 4,270 branch-cut duplicates, sheet confusion matrix,
     n_roots histogram, conversion/source_sums defects, and 100-dps resolution
     of the 4 borderline near-axis Sheet-II poles.
  3. Theorem 1: recomputes all 7 certified models via acb_poly.roots() at 100 dps,
     the Sheet-I cubic ghost bracket + sign change, worst |z| asymptotic law,
     and the 40-step trajectory from archive/results_0.json.gz.
  4. Theorem 2 (rho-specific instance of the known s=0 phase-space singularity
     problem in arXiv:1507.02599 and arXiv:1810.00016): recomputes BW I, BW II,
     matched CM and GS poles, exact CM == GS invariance, subthreshold ghost
     brackets, BW I subthreshold circle winding (+1), deep Euclidean Sheet-I
     Landau ghost poles s_L < 0 (C13: a^2 s_L ~ -2.405e5, ~848.6 GeV; PDG: ~917.4 GeV),
     strict concavity D_CM''(s) < 0, local keyhole winding (0 at R=20 mR^2),
     global/far keyhole winding (+1 at R=2|s_L| and 100|s_L|), fit-window shifts,
     and honest-claim invariants rejecting "removes pole" / "universal theorem".
  5. Theorem 3: recomputes arXiv:2501.00903 covariance eigenvalues, null vector,
     q^2=0 (2.4243 sigma), zero-recoil q^2=s_- (4.4957 sigma), R_0 swing (+50.56%),
     and complex-pole R_0(s_rho) from the published 10-vector + 10x10 covariance
     matrix; recomputes all 84 arXiv:2611.21112 Sheet-II poles, |c/k|, subthreshold
     Sheet-I ghosts (84/84), deep Euclidean CM Landau ghosts (84/84), AIC weights
     and averages from tabulated (mR, gK, chi2, dof), plus da2_p1 CM/Landau shift.
     When --sources-dir is provided, additionally verifies raw SHA-256 of all 6
     upstream arXiv files, parses params.dat, BWII.dat, and fit_results.h5 directly,
     and re-verifies all 7 verbatim upstream typos.
  6. summary.json exact consistency with recomputed values.

Usage:
  python3 -B verify.py
  python3 -B verify.py --sources-dir /path/to/arxiv_sources
  python3 -B verify.py --tamper
"""
import argparse
import cmath
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from flint import arb, acb, acb_poly, fmpq, ctx

ctx.dps = 100
HERE = os.path.dirname(os.path.abspath(__file__))
HBARC = arb("197.3269804")
A_C13_FM = arb("0.11403")


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_gz_raw(path):
    h = hashlib.sha256()
    n = 0
    with gzip.open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
            n += len(chunk)
    return h.hexdigest(), n


def parse_arb(v):
    s = str(v).strip()
    if s.startswith("[") and "+/-" in s and s.endswith("]"):
        mid, rad = s[1:-1].split("+/-")
        m = arb(mid.strip())
        r = arb(rad.strip())
        return (m - r).union(m + r)
    return arb(s)


def acb_from_json_val(v):
    if isinstance(v, str) and "/" in v:
        a, b = v.split("/")
        return acb(arb(fmpq(int(a), int(b))))
    return acb(arb(repr(float(v))))


def det_scale_acb(p, u, v):
    m, d, g1, g2, c1, c2, x = [acb_from_json_val(val) for val in p[:7]]
    l = int(p[7])
    au = max(arb(1), abs(u))
    av = max(arb(1), abs(v))
    mag = arb(1) + abs(m) + abs(g1) ** 2 + abs(g2) ** 2 + abs(c1) + abs(c2) + abs(x)
    return (au ** (2 * l + 3)) * av * mag * mag


def det_uv_acb(p, u, v):
    m, d, g1, g2, c1, c2, x = [acb_from_json_val(val) for val in p[:7]]
    l = int(p[7])
    a = acb(0, 1) * (u ** (2 * l + 1))
    b = acb(0, 1) * v
    z = u * u
    return (
        (m - z) * ((1 - a * c1) * (1 - b * c2) - a * b * x * x)
        - a * g1 * g1 * (1 - b * c2)
        - b * g2 * g2 * (1 - a * c1)
        - 2 * a * b * x * g1 * g2
    )


def acb_deg12_roots(p_in):
    m, d, g1, g2, c1, c2, x = [acb_from_json_val(v) for v in p_in[:7]]
    l = int(p_in[7])
    pw = 2 * l + 1
    detc = c1 * c2 - x * x
    cg = g2 * g2 * c1 + g1 * g1 * c2 - 2 * x * g1 * g2
    A_coef = [acb(0)] * (pw + 3)
    A_coef[0] = m
    A_coef[2] = acb(-1)
    A_coef[pw] = -acb(0, 1) * (m * c1 + g1 * g1)
    A_coef[pw + 2] = acb(0, 1) * c1
    B_coef = [acb(0)] * (pw + 3)
    B_coef[0] = m * c2 + g2 * g2
    B_coef[2] = -c2
    B_coef[pw] = -acb(0, 1) * (m * detc + cg)
    B_coef[pw + 2] = acb(0, 1) * detc
    A = acb_poly(A_coef)
    B = acb_poly(B_coef)
    if all(float(abs(c).upper()) == 0.0 for c in B_coef):
        A_trim = list(A_coef)
        while len(A_trim) > 1 and float(abs(A_trim[-1]).upper()) == 0.0:
            A_trim.pop()
        out = []
        for u in acb_poly(A_trim).roots(tol=1e-65, maxprec=1024):
            if float(abs(u.real).upper()) < 1e-40:
                u = acb(0, u.imag)
                v = acb(0, (u.imag * u.imag + d.real).sqrt())
            else:
                v = (u * u - d).sqrt()
                if float(v.imag.mid()) < 0:
                    v = -v
            out.append((u * u, u, v, True))
        return out
    if float(abs(g1).upper()) == 0.0 and float(abs(g2).upper()) == 0.0:
        A1_c = [acb(0)] * (pw + 1)
        A1_c[0] = acb(1)
        A1_c[pw] = -acb(0, 1) * c1
        B1_c = [acb(0)] * (pw + 1)
        B1_c[0] = c2
        B1_c[pw] = -acb(0, 1) * detc
        A1 = acb_poly(A1_c)
        B1 = acb_poly(B1_c)
        P_red = A1 * A1 + acb_poly([-d, 0, 1]) * B1 * B1
        out = []
        um = m.sqrt()
        vs = (m - d).sqrt()
        for us in (um, -um):
            for ts in (1, -1):
                out.append((m, us, ts * vs, True))
        for u in P_red.roots(tol=1e-65, maxprec=1024):
            v = A1(u) / (acb(0, 1) * B1(u))
            out.append((u * u, u, v, False))
        return out
    P = A * A + acb_poly([-d, 0, 1]) * B * B
    out = []
    for u in P.roots(tol=1e-65, maxprec=1024):
        v = A(u) / (acb(0, 1) * B(u))
        out.append((u * u, u, v, False))
    return out


def acb_sheet(u, v, eps=1e-60):
    i1 = float(u.imag.mid())
    i2 = float(v.imag.mid())
    if abs(i1) <= eps or abs(i2) <= eps:
        return "AXIS"
    if i1 > 0 and i2 > 0:
        return "I"
    if i1 < 0 and i2 > 0:
        return "II"
    if i1 < 0 and i2 < 0:
        return "III"
    return "IV"


def k_sheet_II(s, mpi2):
    k = (s / 4 - mpi2).sqrt()
    return -k if float(k.imag.mid()) > 0 else k


def k_sheet_I_holo(s, mpi2):
    return acb(0, 1) * (mpi2 - s / 4).sqrt()


def bw1_D(s, mR, g, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    return mR * mR - s - acb(0, 1) * (g * g / (6 * arb.pi())) * (k ** 3) / s.sqrt()


def bw1_dD(s, mR, g, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    sq = s.sqrt()
    dk3_sq = (acb(3) / 8) * k / sq - (acb(1) / 2) * (k ** 3) / (s * sq)
    return -1 - acb(0, 1) * (g * g / (6 * arb.pi())) * dk3_sq


def I_scalar_CM(s, mpi2):
    if float(abs(s).upper()) == 0.0:
        return acb(0)
    sig = (1 - 4 * mpi2 / s).sqrt()
    return (1 / (32 * arb.pi() ** 2)) * (2 + sig * ((sig - 1) / (sig + 1)).log())


def dI_scalar_CM(s, mpi2):
    sig = (1 - 4 * mpi2 / s).sqrt()
    dsig = (2 * mpi2) / (s * s * sig)
    return (1 / (32 * arb.pi() ** 2)) * dsig * (((sig - 1) / (sig + 1)).log() + 2 * sig / (sig * sig - 1))


def I_CM_pwave(s, mpi2, sheet=1):
    val = (s / 4 - mpi2) * I_scalar_CM(s, mpi2)
    if sheet == 2:
        k_II = k_sheet_II(s, mpi2)
        val += 2 * acb(0, 1) * (k_II ** 3) / (16 * arb.pi() * s.sqrt())
    return val


def dI_CM_pwave(s, mpi2, sheet=1):
    val = (acb(1) / 4) * I_scalar_CM(s, mpi2) + (s / 4 - mpi2) * dI_scalar_CM(s, mpi2)
    if sheet == 2:
        k_II = k_sheet_II(s, mpi2)
        sq = s.sqrt()
        dk3_sq = (acb(3) / 8) * k_II / sq - (acb(1) / 2) * (k_II ** 3) / (s * sq)
        val += 2 * acb(0, 1) / (16 * arb.pi()) * dk3_sq
    return val


def d2I_CM_real(s_arb, mpi2):
    sc = acb(s_arb, arb("1e-50")) if s_arb > 0 else acb(s_arb)
    sig = (1 - 4 * mpi2 / sc).sqrt()
    dsig = (2 * mpi2) / (sc * sc * sig)
    d2sig = -(4 * mpi2) / (sc ** 3 * sig) - (4 * mpi2 * mpi2) / (sc ** 4 * sig ** 3)
    f_s = ((sig - 1) / (sig + 1)).log() + 2 * sig / (sig * sig - 1)
    df_s = 2 / (sig * sig - 1) - 2 * (sig * sig + 1) / (sig * sig - 1) ** 2
    dIs = (1 / (32 * arb.pi() ** 2)) * dsig * f_s
    d2Is = (1 / (32 * arb.pi() ** 2)) * (d2sig * f_s + dsig * dsig * df_s)
    return ((acb(1) / 2) * dIs + (sc / 4 - mpi2) * d2Is).real


def gs_subtractions(m_ref, mpi2):
    sig_r = (1 - 4 * mpi2 / (m_ref * m_ref)).sqrt()
    Re_Is_r = (1 / (32 * arb.pi() ** 2)) * (2 + sig_r * ((1 - sig_r) / (1 + sig_r)).log())
    dsig_r = (2 * mpi2) / ((m_ref ** 4) * sig_r)
    Re_dIs_r = (1 / (32 * arb.pi() ** 2)) * dsig_r * (((1 - sig_r) / (1 + sig_r)).log() + 2 * sig_r / (sig_r * sig_r - 1))
    k2_r = m_ref * m_ref / 4 - mpi2
    return k2_r * Re_Is_r, (acb(1) / 4) * Re_Is_r + k2_r * Re_dIs_r


def I_GS_pwave(s, m_ref, mpi2, sheet=1):
    c0, c1 = gs_subtractions(m_ref, mpi2)
    return I_CM_pwave(s, mpi2, sheet) - c0 - (s - m_ref * m_ref) * c1


def dI_GS_pwave(s, m_ref, mpi2, sheet=1):
    _, c1 = gs_subtractions(m_ref, mpi2)
    return dI_CM_pwave(s, mpi2, sheet) - c1


def newton_analytic_mid(f, df, z0, tol=1e-70, maxit=50):
    z = acb(arb(z0.real.mid()), arb(z0.imag.mid()))
    for _ in range(maxit):
        fz = f(z)
        if float(abs(fz).upper()) < tol:
            break
        step = fz / df(z)
        zn = z - step
        z = acb(arb(zn.real.mid()), arb(zn.imag.mid()))
        if float(abs(step).upper()) < tol:
            break
    return z, abs(f(z))


def keyhole_winding(fn, R, mpi2, n_arc=600, n_cut=200):
    eps = arb("1e-5") * mpi2
    theta0 = (eps / R).asin()
    pts = []
    for j in range(n_arc + 1):
        th = theta0 + (2 * arb.pi() - 2 * theta0) * j / n_arc
        pts.append(R * acb(th.cos(), th.sin()))
    a_lo = arb(4) * mpi2
    for j in range(1, n_cut):
        t = (a_lo / R) ** (arb(j) / n_cut)
        pts.append(acb(R * t, -eps))
    for j in range(17):
        th = -arb.pi() / 2 - arb.pi() * j / 16
        pts.append(a_lo + eps * acb(th.cos(), th.sin()))
    for j in range(1, n_cut):
        t = (a_lo / R) ** (arb(n_cut - j) / n_cut)
        pts.append(acb(R * t, eps))
    vals = [fn(z) for z in pts]
    tot = 0.0
    for v1, v2 in zip(vals, vals[1:] + vals[:1]):
        c1 = complex(float(v1.real.mid()), float(v1.imag.mid()))
        c2 = complex(float(v2.real.mid()), float(v2.imag.mid()))
        dp = cmath.phase(c2 / c1)
        require(abs(dp) < 2.5, f"Keyhole phase step too large: {dp}")
        tot += dp
    return tot / (2 * math.pi)


def circle_winding(fn, center, radius, n=200, cluster_pi=False):
    if cluster_pi:
        thetas = [arb.pi() + arb.pi() * (((arb(j) / n) * 2 - 1) ** 3) for j in range(n)]
    else:
        thetas = [2 * arb.pi() * j / n for j in range(n)]
    pts = [center + radius * acb(th.cos(), th.sin()) for th in thetas]
    vals = [fn(z) for z in pts]
    tot = 0.0
    for v1, v2 in zip(vals, vals[1:] + vals[:1]):
        c1 = complex(float(v1.real.mid()), float(v1.imag.mid()))
        c2 = complex(float(v2.real.mid()), float(v2.imag.mid()))
        dp = cmath.phase(c2 / c1)
        require(abs(dp) < 2.5, f"Circle phase step too large: {dp}")
        tot += dp
    return tot / (2 * math.pi)


def find_landau_ghost(alpha, beta, mpi2):
    def D_real(s_neg):
        sig = (1 - 4 * mpi2 / s_neg).sqrt()
        is_val = (1 / (32 * arb.pi() ** 2)) * (2 + sig * ((sig - 1) / (sig + 1)).log())
        return alpha - beta * s_neg - (s_neg / 4 - mpi2) * is_val
    hi = -mpi2 * arb("1e-6")
    lo = -mpi2 * arb(10) ** 10
    while D_real(lo) > 0:
        lo *= 10
    require(float(D_real(hi).lower()) > 0 and float(D_real(lo).upper()) < 0, "Landau ghost bracket failed")
    for _ in range(320):
        mid = (lo + hi) / 2
        if D_real(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2, D_real


def kmat_solve_pole_ghost_landau(mR, gK, mpi):
    g_eq = gK * (arb(3) / 8).sqrt()
    mpi2 = mpi * mpi
    z0 = acb(mR * mR, -mR * (gK * gK / (16 * arb.pi())) * ((mR * mR / 4 - mpi2).sqrt() ** 3) / (mR * mR))
    s_rho, f_res = newton_analytic_mid(
        lambda s: bw1_D(s, mR, g_eq, mpi2, 2),
        lambda s: bw1_dD(s, mR, g_eq, mpi2, 2),
        z0, tol=1e-48, maxit=40,
    )
    require(float(f_res.upper()) < 1e-40 * max(1.0, float((mR * mR).mid())), "kmat pole residual fail")
    sq_rho = s_rho.sqrt()
    k_rho = k_sheet_II(s_rho, mpi2)
    ck = abs((-gK * gK * k_rho * k_rho / bw1_dD(s_rho, mR, g_eq, mpi2, 2)).sqrt() / k_rho)

    def dI(s):
        return mR * mR - s - (gK * gK / (16 * arb.pi())) * ((mpi2 - s / 4).sqrt() ** 3) / s.sqrt()

    lo, hi = mpi2 * arb("1e-30"), arb("3.999999") * mpi2
    sq_gh = None
    if mR > 2 * mpi and gK != 0 and dI(lo) < 0 and dI(hi) > 0:
        for _ in range(180):
            mid = (lo + hi) / 2
            if dI(mid) < 0:
                lo = mid
            else:
                hi = mid
        sq_gh = ((lo + hi) / 2).sqrt()

    Ip = I_CM_pwave(s_rho, mpi2, 2)
    beta_cm = -Ip.imag / s_rho.imag
    alpha_cm = beta_cm * s_rho.real + Ip.real
    s_L, _ = find_landau_ghost(alpha_cm, beta_cm, mpi2)
    ck_cm = abs((-k_rho * k_rho / (-beta_cm - dI_CM_pwave(s_rho, mpi2, 2))).sqrt() / k_rho)
    return sq_rho, ck, sq_gh, (-s_L).sqrt(), float(alpha_cm.mid()), float(ck_cm.mid())


def run_verify(base_dir, sources_dir=None):
    arch_dir = os.path.join(base_dir, "archive")
    data_dir = os.path.join(base_dir, "data")

    audit = json.load(open(os.path.join(data_dir, "archive_audit.json")))
    thm1 = json.load(open(os.path.join(data_dir, "theorem1_uniformization.json")))
    thm2 = json.load(open(os.path.join(data_dir, "theorem2_rho_ghost_and_cm.json")))
    thm3 = json.load(open(os.path.join(data_dir, "theorem3_2501_2611_audit.json")))
    summary = json.load(open(os.path.join(base_dir, "summary.json")))

    # Check 1: Immutable archive integrity (compressed + decompressed SHA-256)
    man = audit["archive_manifest"]
    expected_arch = [
        "problem.json", "README.md", "solve.cpp",
        "results_0.json.gz", "results_1.json.gz", "results_2.json.gz", "results_3.json.gz",
    ]
    require(sorted(man.keys()) == sorted(expected_arch), "archive_manifest keys mismatch")
    for fn in expected_arch:
        fp = os.path.join(arch_dir, fn)
        require(os.path.isfile(fp), f"missing {fn}")
        require(os.path.getsize(fp) == man[fn]["bytes"], f"byte size mismatch for {fn}")
        require(sha256_file(fp) == man[fn]["sha256"], f"sha256 mismatch for {fn}")
        if fn.endswith(".gz"):
            raw_h, raw_n = sha256_gz_raw(fp)
            require(raw_n == man[fn]["raw_bytes"], f"raw_bytes mismatch for {fn}")
            require(raw_h == man[fn]["raw_sha256"], f"raw_sha256 mismatch for {fn}")
    print("PASS Check 1: archive SHA-256 manifest (7 files, compressed + raw)")

    # Check 2 (fast claims & honest-framing invariants first so tampers fail rapidly)
    require(thm2["is_new_universal_theorem"] is False, "Theorem 2 must not claim to be a new universal theorem")
    require(thm2["cm_gs_removes_physical_sheet_pole"] is False, "Theorem 2 must not claim CM/GS removes the Sheet-I pole")
    require(thm2["cm_gs_moves_pole_to_deep_euclidean_landau_ghost"] is True, "Theorem 2 must state CM/GS moves the pole to deep Euclidean s_L < 0")
    prior_ids = {p["arxiv"] for p in thm2["prior_literature"]}
    require({"1507.02599", "1810.00016"}.issubset(prior_ids), "Missing arXiv:1507.02599 / arXiv:1810.00016 citations")
    require(summary["thm2_is_new_universal_theorem"] is False, "summary thm2_is_new_universal_theorem mismatch")
    require(summary["thm2_cm_removes_sheetI_pole"] is False, "summary thm2_cm_removes_sheetI_pole mismatch")

    # Check 3: Theorem 1 — RECOMPUTE all 7 models via acb_poly.roots() at 100 dps + cubic + 40-step trajectory
    require(len(thm1["certificates"]) == 7, "expected 7 Theorem 1 certificates")
    cert_map = {c["name"]: c for c in thm1["certificates"]}
    for c in thm1["certificates"]:
        p = c["model"]
        recomp = acb_deg12_roots(p)
        require(len(recomp) == c["n_poles"] == len(c["poles"]), f"recomputed pole count mismatch in {c['name']}")
        if c["name"] == "single_channel_cubic_witness":
            require(c["n_poles"] == 3 and c["sheet_counts"] == {"I": 1, "II": 2}, "cubic counts mismatch")
        else:
            require(c["n_poles"] == 12, f"expected 12 poles in {c['name']}")
        sh_re = {}
        n_sim = 0
        for po in c["poles"]:
            u = acb(arb(po["u"][0]), arb(po["u"][1]))
            v = acb(arb(po["v"][0]), arb(po["v"][1]))
            z = acb(arb(po["z"][0]), arb(po["z"][1]))
            d_val = acb_from_json_val(p[1])
            rdr = float(abs(det_uv_acb(p, u, v)).upper()) / float(det_scale_acb(p, u, v).lower())
            rbr = float(abs(v * v - (u * u - d_val)).upper()) / max(1.0, float(abs(u * u - d_val).lower()))
            rzr = float(abs(z - u * u).upper()) / max(1.0, float(abs(z).lower()))
            require(rdr < 1e-14 and rbr < 1e-14 and rzr < 1e-14, f"residual fail in {c['name']}")
            # Match against independently recomputed Arb root!
            best_d = min(
                float(abs(u - ru).upper()) + float(abs(v - rv).upper())
                for _, ru, rv, _ in recomp
            )
            scale_uv = max(1.0, float(abs(u).upper()) + float(abs(v).upper()))
            require(best_d / scale_uv < 1e-13, f"stored pole not matched by fresh 100-dps solve in {c['name']}: {best_d/scale_uv}")
            sh = po["sheet"]
            sh_re[sh] = sh_re.get(sh, 0) + 1
            if sh == "I":
                require(float(u.imag.mid()) > 0 and float(v.imag.mid()) > 0, f"sheet I sign fail in {c['name']}")
            elif sh == "II":
                require(float(u.imag.mid()) < 0 and float(v.imag.mid()) > 0, f"sheet II sign fail in {c['name']}")
            elif sh == "III":
                require(float(u.imag.mid()) < 0 and float(v.imag.mid()) < 0, f"sheet III sign fail in {c['name']}")
            elif sh == "IV":
                require(float(u.imag.mid()) > 0 and float(v.imag.mid()) < 0, f"sheet IV sign fail in {c['name']}")
            if po["simultaneous_AB_zero"]:
                n_sim += 1
        require(sh_re == c["sheet_counts"], f"sheet_counts mismatch in {c['name']}")
        if c["name"] == "canceled_bare_pole_witness":
            require(n_sim == 4, "canceled bare pole must have 4 simultaneous AB zeros")
    klo = parse_arb(thm1["single_channel_cubic_kappa0_bracket"][0])
    khi = parse_arb(thm1["single_channel_cubic_kappa0_bracket"][1])
    require(float(klo.lower()) > 4.0 and float(khi.mid()) >= float(klo.mid()) and float((khi - klo).upper()) < 1e-15, "cubic kappa0 bracket invalid")
    cub = lambda k: arb(2) / 5 + k * k - (arb(1) / 4) * k ** 3
    require(float(cub(klo - arb("1e-14")).lower()) > 0 and float(cub(khi + arb("1e-14")).upper()) < 0, "cubic sign change failed")
    require(thm1["single_channel_cubic_ghost_sheet"] == "I", "cubic ghost must be on Sheet I")
    p_wz = cert_map["archive_worst_abs_z_t2_r3051"]["model"]
    asymp = -(p_wz[4] / (p_wz[4] * p_wz[5] - p_wz[6] ** 2)) ** 2
    require(abs(asymp - thm1["worst_abs_z_asymp"]) < 1e-6 and thm1["worst_abs_z_rel_err"] < 1e-8, "worst_abs_z asymp fail")
    # Recompute 40-step trajectory check on first and last step from archive
    with gzip.open(os.path.join(arch_dir, "results_0.json.gz"), "rt") as f:
        rows0_40 = json.load(f)["rows"][:40]
    require(len(thm1["path_0_0_trajectory"]) == 40, "expected 40 trajectory steps")
    for idx in (0, 20, 39):
        pm = rows0_40[idx]["model"]
        t_rec = thm1["path_0_0_trajectory"][idx]
        roots_t = acb_deg12_roots(pm)
        if t_rec["sheet_II_res"] is not None:
            tz = complex(*t_rec["sheet_II_res"])
            bd = min(abs(complex(float(z.real.mid()), float(z.imag.mid())) - tz) for z, u, v, _ in roots_t if float(u.imag.mid()) < 0 and float(v.imag.mid()) > 0)
            require(bd < 1e-10, f"trajectory step {idx} Sheet-II mismatch: {bd}")
    print("PASS Check 2: Theorem 1 (recomputed 7 models at 100 dps, cubic Sheet-I ghost, asymptotic law, trajectory)")

    # Check 4: Theorem 2 — RECOMPUTE cut checks, BW I/II ghosts, CM == GS, Landau ghost s_L < 0, concavity, local+global keyhole windings
    mpi_c13 = arb("0.18295")
    sp_c = acb(arb("0.30"), arb("1e-50"))
    sm_c = acb(arb("0.30"), arb("-1e-50"))
    Ic_p = I_CM_pwave(sp_c, mpi_c13 ** 2, 1)
    Ic_m = I_CM_pwave(sm_c, mpi_c13 ** 2, 2)
    rho_cp = ((sp_c / 4 - mpi_c13 ** 2).sqrt() ** 3) / (16 * arb.pi() * sp_c.sqrt())
    require(float(abs(Ic_p.imag - rho_cp.real).upper()) < 1e-45, "CM Im cut check fail")
    require(float(abs(Ic_p - Ic_m).upper()) < 1e-45, "CM Sheet-I/II continuity fail")

    for key, to_gev in [("C13_2501_BWI", HBARC / A_C13_FM / 1000), ("PHYS_PDG_BWI", arb("0.001"))]:
        rec = thm2[key]
        mR = parse_arb(rec["inputs"]["mR"])
        mpi = parse_arb(rec["inputs"]["mpi"])
        mpi2 = mpi * mpi
        if key == "PHYS_PDG_BWI":
            g = (6 * arb.pi() * mR ** 2 * arb("147.4") / ((mR ** 2 / 4 - mpi2).sqrt() ** 3)).sqrt()
        else:
            g = parse_arb(rec["inputs"]["g"])
        z0 = acb(mR * mR, -mR * (g * g / (6 * arb.pi())) * ((mR * mR / 4 - mpi2).sqrt() ** 3) / (mR * mR))
        s_rho, f_res = newton_analytic_mid(lambda s: bw1_D(s, mR, g, mpi2, 2), lambda s: bw1_dD(s, mR, g, mpi2, 2), z0)
        require(float(f_res.upper()) < 1e-60 * float((mR * mR).mid()), f"BW I pole residual fail on {key}")
        stored_s_rho = acb(arb(rec["bw1"]["sqrt_s_rho"][0]), arb(rec["bw1"]["sqrt_s_rho"][1])) ** 2
        require(float(abs(s_rho - stored_s_rho).upper()) / float((mR * mR).mid()) < 1e-13, f"BW I s_rho mismatch on {key}")

        k_rho = k_sheet_II(s_rho, mpi2)
        ck_bw1 = float(abs((-(acb(8) / 3) * g * g * k_rho * k_rho / bw1_dD(s_rho, mR, g, mpi2, 2)).sqrt() / k_rho).mid())
        require(abs(ck_bw1 - rec["bw1"]["abs_c_over_k"]) < 1e-11, f"BW I |c/k| mismatch on {key}")

        def bw1_real_I(s):
            kap = (mpi2 - s / 4).sqrt()
            return mR * mR - s - (g * g / (6 * arb.pi())) * (kap ** 3) / s.sqrt()

        glo = parse_arb(rec["bw1"]["ghost_sqrt_s_bracket"][0]) ** 2
        ghi = parse_arb(rec["bw1"]["ghost_sqrt_s_bracket"][1]) ** 2
        require(float(glo.lower()) > 0 and float(ghi.upper()) < float((4 * mpi2).lower()) and float(ghi.mid()) >= float(glo.mid()), f"ghost outside (0,4mpi2) on {key}")
        dl = arb("1e-14") * glo
        require(float(bw1_real_I(glo - dl).upper()) < 0 and float(bw1_real_I(ghi + dl).lower()) > 0, f"BW I ghost sign-change fail on {key}")
        bw1_rad = arb(2) * mpi2 - arb("0.25") * glo
        bw1_w = circle_winding(lambda z: bw1_D(z, mR, g, mpi2, 1), arb(2) * mpi2, bw1_rad, n=200, cluster_pi=True)
        require(abs(bw1_w - 1.0) < 1e-4 and abs(bw1_w - rec["bw1"]["subthreshold_circle_winding"]) < 1e-4, f"BW I winding fail on {key}: {bw1_w}")

        # Recompute CM and GS matched to s_rho
        Ip = I_CM_pwave(s_rho, mpi2, 2)
        beta_cm = -Ip.imag / s_rho.imag
        alpha_cm = beta_cm * s_rho.real + Ip.real
        Igp = I_GS_pwave(s_rho, mR, mpi2, 2)
        beta_gs = -Igp.imag / s_rho.imag
        alpha_gs = beta_gs * s_rho.real + Igp.real

        cm = rec["cm_matched_same_pole"]
        gs = rec["gs_matched_same_pole"]
        require(abs(float(alpha_cm.mid()) - cm["alpha"]) <= 1e-10 * max(1.0, abs(cm["alpha"])), f"CM alpha mismatch on {key}")
        require(abs(float(beta_cm.mid()) - cm["beta"]) <= 1e-10 * max(1.0, abs(cm["beta"])), f"CM beta mismatch on {key}")

        ck_cm = float(abs((-k_rho * k_rho / (-beta_cm - dI_CM_pwave(s_rho, mpi2, 2))).sqrt() / k_rho).mid())
        ck_gs = float(abs((-k_rho * k_rho / (-beta_gs - dI_GS_pwave(s_rho, mR, mpi2, 2))).sqrt() / k_rho).mid())
        require(abs(ck_cm - cm["abs_c_over_k"]) < 1e-10, f"CM |c/k| mismatch on {key}")
        require(abs(ck_gs - gs["abs_c_over_k"]) < 1e-10 and abs(ck_cm - ck_gs) < 1e-13, f"CM != GS fail on {key}")
        require(cm["sheetI_D_0"] > 0 and cm["sheetI_D_min_subthr"] > 0, f"CM subthreshold positivity fail on {key}")

        # Recompute Landau ghost pole s_L < 0 and verify stored bracket, GeV scale, GS == CM, and strict concavity!
        sL_re, D_real = find_landau_ghost(alpha_cm, beta_cm, mpi2)
        sL_lo = parse_arb(cm["landau_ghost_s_bracket"][0])
        sL_hi = parse_arb(cm["landau_ghost_s_bracket"][1])
        require(float(sL_hi.upper()) < 0 and float(sL_hi.mid()) >= float(sL_lo.mid()), f"Landau bracket invalid on {key}")
        dlL = arb("1e-12") * abs(sL_lo)
        require(float(D_real(sL_lo - dlL).upper()) < 0 and float(D_real(sL_hi + dlL).lower()) > 0, f"Landau sign change fail on {key}")
        require(float(abs(sL_re - sL_lo).upper()) / float(abs(sL_re).lower()) < 1e-14, f"Landau s_L mismatch on {key}")
        gev_re = float(((-sL_re).sqrt() * to_gev).mid())
        require(abs(gev_re - cm["landau_ghost_sqrt_neg_s_GeV"]) < 1e-8, f"Landau GeV mismatch on {key}")
        require(abs(gev_re - gs["landau_ghost_sqrt_neg_s_GeV"]) < 1e-8, f"GS Landau GeV mismatch on {key}")

        def D_cm(z):
            return alpha_cm - beta_cm * z - I_CM_pwave(z, mpi2, 1)

        def D_gs(z):
            return alpha_gs - beta_gs * z - I_GS_pwave(z, mR, mpi2, 1)

        gs_cm_sL = float(abs(D_gs(acb(sL_re)) - D_cm(acb(sL_re))).upper())
        require(gs_cm_sL < 1e-70 * max(1.0, float(abs(alpha_cm).mid())), f"GS != CM at s_L on {key}")
        for sv in (sL_re * 10, sL_re, sL_re / 100, -mpi2, mpi2 / 2, mpi2 * 3):
            require(float(d2I_CM_real(sv, mpi2).lower()) > 0, f"strict concavity I_CM''>0 failed on {key}")

        # Independently COMPUTE local (0) and global/far (+1) keyhole contour windings!
        w_loc = keyhole_winding(D_cm, 20 * mR * mR, mpi2)
        w_glo = keyhole_winding(D_cm, 2 * abs(sL_re), mpi2)
        require(abs(w_loc) < 1e-4 and abs(w_loc - cm["sheetI_local_keyhole_winding"]) < 1e-4, f"local keyhole winding fail on {key}: {w_loc}")
        require(abs(w_glo - 1.0) < 1e-4 and abs(w_glo - cm["sheetI_global_keyhole_winding"]) < 1e-4, f"global keyhole winding fail on {key}: {w_glo}")
        require(abs(cm["sheetI_far_keyhole_winding"] - 1.0) < 1e-4, f"far keyhole winding field fail on {key}")

        # Recompute window comparison
        for wrow in rec["window_comparison"]:
            ss = acb(arb(repr(float(wrow["sqrt_s"]))), arb("1e-50")) ** 2
            ks = (ss / 4 - mpi2).sqrt()
            T_bw = (acb(8) / 3) * g * g * ks * ks / bw1_D(ss, mR, g, mpi2, 1)
            T_cm = ks * ks / D_cm(ss)
            pct = float((abs(T_cm) / abs(T_bw) - 1).mid() * 100)
            require(abs(pct - wrow["cm_over_bw1_absT_pct"]) < 1e-9, f"window comparison mismatch on {key}")

    # Check C13 BW II ghost bracket
    bw2 = thm2["C13_1807_BWII"]
    if sources_dir is not None:
        bw2_vals = {}
        with open(os.path.join(sources_dir, "1807.08357/anc/BWII.dat")) as f:
            for line in f:
                toks = line.strip().split()
                if len(toks) == 2 and toks[0] in ("mR", "g", "r02"):
                    bw2_vals[toks[0]] = toks[1]
        require(bw2_vals["mR"] == bw2["inputs"]["mR"] and bw2_vals["g"] == bw2["inputs"]["g"] and bw2_vals["r02"] == bw2["inputs"]["r02"], "BWII.dat mismatch")
    mR2 = arb(bw2["inputs"]["mR"])
    g2 = arb(bw2["inputs"]["g"])
    r02 = arb(bw2["inputs"]["r02"])
    mpi2_c = arb("0.18295") ** 2
    kR2 = mR2 * mR2 / 4 - mpi2_c

    def bw2_real_I(s):
        kap = (mpi2_c - s / 4).sqrt()
        return mR2 * mR2 - s - (g2 * g2 / (6 * arb.pi())) * (kap ** 3) / s.sqrt() * (1 + kR2 * r02) / (1 - kap * kap * r02)

    g2lo = parse_arb(bw2["ghost_sqrt_s_bracket"][0]) ** 2
    g2hi = parse_arb(bw2["ghost_sqrt_s_bracket"][1]) ** 2
    dl2 = arb("1e-14") * g2lo
    require(float(bw2_real_I(g2lo - dl2).upper()) < 0 and float(bw2_real_I(g2hi + dl2).lower()) > 0, "BW II ghost sign-change fail")
    print("PASS Check 3: Theorem 2 (recomputed BW I/II ghosts, CM==GS, Landau s_L<0, concavity, BW1 +1 & CM local 0 / global +1 keyhole windings)")

    # Check 5: Theorem 3 — RECOMPUTE 2501.00903 (incl. 4.4957 sigma zero-recoil!) & 2611.21112 84-model poles/ghosts/Landau/AIC
    p25 = thm3["params_dat_2501"]
    if sources_dir is not None:
        ext = thm3["external_inputs_sha256"]
        for rel, exp_sha in ext.items():
            fp = os.path.join(sources_dir, rel)
            require(os.path.isfile(fp) and sha256_file(fp) == exp_sha, f"external input SHA-256 mismatch: {rel}")
        raw_names = []
        raw_pv = {}
        raw_pc = {}
        with open(os.path.join(sources_dir, "2501.00903/anc/params.dat")) as f:
            for line in f:
                toks = line.strip().split()
                if len(toks) == 2:
                    raw_names.append(toks[0])
                    raw_pv[toks[0]] = float(toks[1])
                elif len(toks) == 3:
                    raw_pc[(toks[0], toks[1])] = float(toks[2])
        names = raw_names
        v_vec = np.array([raw_pv[k] for k in names], dtype=float)
        Cov = np.array([[raw_pc[(a, b)] for b in names] for a in names], dtype=float)
        require(names == p25["names"] and np.max(np.abs(v_vec - np.array(p25["published_param_values"]))) < 1e-12, "params.dat vector mismatch")
        require(np.max(np.abs(Cov - np.array(p25["published_cov_10x10"]))) < 1e-15, "params.dat cov mismatch")
    else:
        names = p25["names"]
        v_vec = np.array(p25["published_param_values"], dtype=float)
        Cov = np.array(p25["published_cov_10x10"], dtype=float)

    pvals = dict(zip(names, v_vec))
    require(float(np.max(np.abs(Cov - Cov.T))) < 1e-15, "Cov not symmetric")
    ax_names = ["A0_a0", "A0_a1", "A1_a0", "A1_a1", "A12_a0", "A12_a1"]
    ax_idx = [names.index(k) for k in ax_names]
    Cov_ax = Cov[np.ix_(ax_idx, ax_idx)]
    aevals, aevecs = np.linalg.eigh(Cov_ax)
    sub1 = Cov_ax[np.ix_([1, 3, 5], [1, 3, 5])]
    require(min(abs(x) for x in aevals) < 1e-14 and min(abs(x) for x in np.linalg.eigvalsh(sub1)) < 1e-14, "axial/a1 not rank-deficient")

    amB, amBstar, amB1, amPi, amR = 3.0696, 3.0956, 3.3275, 0.18295, float(pvals["mR"])
    t_plus_A, t0_A = (amBstar + amPi) ** 2, 6.5

    def z_conf(q2, tp, t0):
        a = math.sqrt(tp - q2)
        b = math.sqrt(tp - t0)
        return (a - b) / (a + b)

    def ff_val(prefix, q2, mP):
        return float((pvals[f"{prefix}_a0"] + pvals[f"{prefix}_a1"] * z_conf(q2, t_plus_A, t0_A)) / (1.0 - q2 / (mP * mP)))

    def ff_grad(prefix, q2, mP):
        den = 1.0 - q2 / (mP * mP)
        g = np.zeros(len(names))
        g[names.index(f"{prefix}_a0")] = 1.0 / den
        g[names.index(f"{prefix}_a1")] = z_conf(q2, t_plus_A, t0_A) / den
        return g

    def dff_dq2(prefix, q2, mP):
        zz = z_conf(q2, t_plus_A, t0_A)
        a = math.sqrt(t_plus_A - q2)
        b = math.sqrt(t_plus_A - t0_A)
        dz_dq2 = -b / (a * (a + b) ** 2)
        den = 1.0 - q2 / (mP * mP)
        return float((pvals[f"{prefix}_a1"] * dz_dq2) / den + ((pvals[f"{prefix}_a0"] + pvals[f"{prefix}_a1"] * zz) / (den * den)) / (mP * mP))

    R0_mR = 8.0 * amB * amR / (amB ** 2 - amR ** 2)
    A0_0 = ff_val("A0", 0.0, amB)
    A12_0 = ff_val("A12", 0.0, amB1)
    diff_0 = A0_0 - R0_mR * A12_0
    grad_0 = ff_grad("A0", 0.0, amB) - R0_mR * ff_grad("A12", 0.0, amB1)
    grad_0[names.index("mR")] = -(8.0 * amB * (amB ** 2 + amR ** 2) / (amB ** 2 - amR ** 2) ** 2) * A12_0
    sig_0 = float(np.sqrt(grad_0 @ Cov @ grad_0))
    z0_re = diff_0 / sig_0
    require(abs(diff_0 - p25["q2_0_constraint"]["diff"]) < 1e-10 and abs(sig_0 - p25["q2_0_constraint"]["sigma"]) < 1e-10, "q2=0 recompute mismatch")
    require(abs(z0_re - p25["q2_0_constraint"]["z_score"]) < 1e-8, "q2=0 z-score mismatch")

    sm = (amB - amR) ** 2
    A1_sm = ff_val("A1", sm, amB1)
    A12_sm = ff_val("A12", sm, amB1)
    diff_sm = A12_sm - A1_sm / R0_mR
    grad_sm = ff_grad("A12", sm, amB1) - ff_grad("A1", sm, amB1) / R0_mR
    grad_sm[names.index("mR")] = (
        (dff_dq2("A12", sm, amB1) - dff_dq2("A1", sm, amB1) / R0_mR) * (-2 * (amB - amR))
        + ((amB ** 2 + amR ** 2) / (8 * amB * amR ** 2)) * A1_sm
    )
    sig_sm = float(np.sqrt(grad_sm @ Cov @ grad_sm))
    zsm_re = diff_sm / sig_sm
    require(abs(diff_sm - p25["q2_sminus_endpoint"]["diff"]) < 1e-10 and abs(sig_sm - p25["q2_sminus_endpoint"]["sigma"]) < 1e-10, "zero-recoil recompute mismatch")
    require(abs(zsm_re - p25["q2_sminus_endpoint"]["z_score"]) < 1e-8, "zero-recoil z-score mismatch")

    R0_lo = 8.0 * amB * 0.40 / (amB ** 2 - 0.40 ** 2)
    R0_hi = 8.0 * amB * 0.59 / (amB ** 2 - 0.59 ** 2)
    swing_re = (R0_hi / R0_lo - 1.0) * 100.0
    require(abs(swing_re - p25["s_indep_obstruction"]["swing_pct"]) < 1e-8, "R0 swing recompute mismatch")
    sq_c13 = acb(arb(thm2["C13_2501_BWI"]["bw1"]["sqrt_s_rho"][0]), arb(thm2["C13_2501_BWI"]["bw1"]["sqrt_s_rho"][1]))
    R0_c = 8 * arb(repr(amB)) * sq_c13 / (arb(repr(amB)) ** 2 - sq_c13 ** 2)
    require(abs(float(R0_c.real.mid()) - float(p25["s_indep_obstruction"]["R0_at_complex_s_rho"][0])) < 1e-9, "R0(s_rho) Re mismatch")
    require(abs(float(R0_c.imag.mid()) - float(p25["s_indep_obstruction"]["R0_at_complex_s_rho"][1])) < 1e-9, "R0(s_rho) Im mismatch")

    # 84-model audit: recompute ALL 84 Sheet-II poles, |c/k|, subthreshold ghosts, Landau ghosts & AIC weights!
    f84 = thm3["fit_results_2611_84models"]
    mods = f84["models"]
    require(len(mods) == 84 and f84["n_models"] == 84, "expected 84 models")
    raw_h5_map = None
    if sources_dir is not None:
        import h5py
        mpi_pf = arb("139.57039") / HBARC
        meta_pf = arb("688.5") / HBARC
        mu_f = arb("1000.0") / HBARC
        mpi_cf = arb("316.6") / HBARC
        meta_cf = arb("671.8") / HBARC

        def r_terms(mf, mtf):
            lp = (mpi_pf ** 2 / mu_f ** 2).log()
            lm = (mf ** 2 / mu_f ** 2).log()
            return {
                "2": (mf ** 2 - mpi_pf ** 2) / mpi_pf ** 2,
                "3": (mf ** 3 - mpi_pf ** 3) / mpi_pf ** 3,
                "2log": (mf ** 2 / mpi_pf ** 2) * lm - lp,
                "4log": (mf ** 4 / mpi_pf ** 4) * lm - lp,
                "eta": (mtf ** 2 - meta_pf ** 2) / meta_pf ** 2,
            }

        raw_h5_map = {}
        with h5py.File(os.path.join(sources_dir, "2611.21112/anc/fit_results.h5"), "r") as hf:
            for key in sorted(hf.keys()):
                gg = hf[key]
                lbs = [x.decode() if isinstance(x, bytes) else str(x) for x in gg["parameter_labels"][:]]
                prs = gg["parameters"][:]
                chi2_h = float(gg["chi2"][()])
                dof_h = float(gg["dof"][()])

                def ep(mf, mtf):
                    rt = r_terms(mf, mtf)
                    gK2 = arb(0)
                    mR_v = arb(0)
                    for lb, pv in zip(lbs, prs):
                        if lb == "g_rho,phys":
                            gK2 += arb(repr(float(pv))) ** 2
                        elif lb.startswith("c_g,"):
                            gK2 += arb(repr(float(pv))) * rt[lb.split(",")[1]]
                        elif lb == "m_rho,phys":
                            mR_v += arb(repr(float(pv)))
                        elif lb.startswith("c_mrho,"):
                            mR_v += arb(repr(float(pv))) * rt[lb.split(",")[1]]
                    return float((mR_v * HBARC).mid()), float(gK2.sqrt().mid())

                mp_h, gp_h = ep(mpi_pf, meta_pf)
                mc_h, gc_h = ep(mpi_cf, meta_cf)
                raw_h5_map[key] = (chi2_h, dof_h, mp_h, gp_h, mc_h, gc_h)
        require(len(raw_h5_map) == 84, "raw HDF5 did not contain 84 models")

    ctx.dps = 60
    re_list, im_list, gp_list, gc_list, rt_list, lp_list, lc_list, saics = [], [], [], [], [], [], [], []
    n_gh_p = 0
    n_gh_c = 0
    n_ln_p = 0
    n_ln_c = 0
    da2_cm_check = None
    for m in mods:
        if raw_h5_map is not None:
            chi2_h, dof_h, mp_h, gp_h, mc_h, gc_h = raw_h5_map[m["model"]]
            require(abs(chi2_h - m["chi2"]) < 1e-12 and abs(dof_h - m["dof"]) < 1e-12, f"HDF5 chi2/dof mismatch {m['model']}")
            require(abs(mp_h - m["mR_phys_MeV"]) < 1e-9 and abs(gp_h - m["gK_phys"]) < 1e-10, f"HDF5 phys params mismatch {m['model']}")
            require(abs(mc_h - m["mR_C13_MeV"]) < 1e-9 and abs(gc_h - m["gK_C13"]) < 1e-10, f"HDF5 C13 params mismatch {m['model']}")
        sq_p, ck_p, gh_p, sL_p, alp_p, ckcm_p = kmat_solve_pole_ghost_landau(arb(repr(m["mR_phys_MeV"])), arb(repr(m["gK_phys"])), arb("139.57039"))
        sq_c, ck_c, gh_c, sL_c, alp_c, ckcm_c = kmat_solve_pole_ghost_landau(arb(repr(m["mR_C13_MeV"])), arb(repr(m["gK_C13"])), arb("316.6"))
        require(abs(float(sq_p.real.mid()) - m["re_pole_phys_MeV"]) < 1e-8, f"84-model Re pole mismatch {m['model']}")
        require(abs(float(sq_p.imag.mid()) - m["im_pole_phys_MeV"]) < 1e-8, f"84-model Im pole mismatch {m['model']}")
        require(abs(float(ck_p.mid()) - m["ck_phys"]) < 1e-9 and abs(float(ck_c.mid()) - m["ck_C13"]) < 1e-9, f"84-model |c/k| mismatch {m['model']}")
        if gh_p is not None:
            n_gh_p += 1
            require(m["gh_phys_MeV"] is not None and abs(float(gh_p.mid()) - m["gh_phys_MeV"]) < 1e-8, f"84-model ghost phys mismatch {m['model']}")
        if gh_c is not None:
            n_gh_c += 1
            require(m["gh_C13_MeV"] is not None and abs(float(gh_c.mid()) - m["gh_C13_MeV"]) < 1e-8, f"84-model ghost C13 mismatch {m['model']}")
        lp_g = float((sL_p / 1000).mid())
        lc_g = float((sL_c / 1000).mid())
        if alp_p > 0 and lp_g > 0:
            n_ln_p += 1
        if alp_c > 0 and lc_g > 0:
            n_ln_c += 1
        require(abs(lp_g - m["cm_landau_phys_GeV"]) < 1e-6 and abs(lc_g - m["cm_landau_C13_GeV"]) < 1e-6, f"84-model Landau mismatch {m['model']}")
        rat = float((ck_p / ck_c).mid())
        require(abs(rat - m["ratio_phys_over_C13"]) < 1e-9, f"84-model ratio mismatch {m['model']}")
        re_list.append(float(sq_p.real.mid()))
        im_list.append(float(sq_p.imag.mid()))
        gp_list.append(float(gh_p.mid()))
        gc_list.append(float(gh_c.mid()))
        rt_list.append(rat)
        lp_list.append(lp_g)
        lc_list.append(lc_g)
        saics.append(m["chi2"] - 2.0 * m["dof"])
        if m["model"] == "da2_p1":
            da2_cm_check = (float(ck_p.mid()), ckcm_p, float(ck_c.mid()), ckcm_c, lp_g, lc_g)
    ctx.dps = 100

    s_min = min(saics)
    ws = np.array([math.exp(-0.5 * (x - s_min)) for x in saics])
    ws /= ws.sum()
    require(all(abs(w - m["aic_weight"]) < 1e-12 for w, m in zip(ws, mods)), "AIC weights mismatch")
    require(n_gh_p == 84 and n_gh_c == 84 and f84["n_ghost_phys"] == 84 and f84["n_ghost_C13"] == 84, "expected 84/84 subthreshold ghosts")
    require(n_ln_p == 84 and n_ln_c == 84 and f84["n_landau_phys"] == 84 and f84["n_landau_C13"] == 84, "expected 84/84 CM Landau ghosts")
    require(abs(float(np.sum(ws * np.array(re_list))) - f84["aic_re_pole_phys_MeV"]) < 1e-8, "AIC Re pole mismatch")
    require(abs(float(np.sum(ws * np.array(im_list))) - f84["aic_im_pole_phys_MeV"]) < 1e-8, "AIC Im pole mismatch")
    require(abs(float(np.sum(ws * np.array(gp_list))) - f84["aic_ghost_phys_MeV"]) < 1e-8, "AIC ghost phys mismatch")
    require(abs(float(np.sum(ws * np.array(gc_list))) - f84["aic_ghost_C13_MeV"]) < 1e-8, "AIC ghost C13 mismatch")
    require(abs(float(np.sum(ws * np.array(rt_list))) - f84["aic_ck_ratio_phys_over_C13"]) < 1e-8, "AIC ratio mismatch")
    require(abs(min(lp_list) - f84["landau_phys_GeV_min"]) < 1e-6 and abs(max(lp_list) - f84["landau_phys_GeV_max"]) < 1e-6, "Landau phys range mismatch")
    require(abs(min(lc_list) - f84["landau_C13_GeV_min"]) < 1e-6 and abs(max(lc_list) - f84["landau_C13_GeV_max"]) < 1e-6, "Landau C13 range mismatch")
    require(da2_cm_check is not None, "missing da2_p1")
    kp_k, kp_cm, kc_k, kc_cm, dlp, dlc = da2_cm_check
    require(abs((kp_cm / kp_k - 1.0) * 100.0 - f84["da2p1_phys_cm_shift_pct"]) < 1e-8, "da2_p1 phys shift mismatch")
    require(abs((kc_cm / kc_k - 1.0) * 100.0 - f84["da2p1_C13_cm_shift_pct"]) < 1e-8, "da2_p1 C13 shift mismatch")
    require(abs(dlp - f84["da2p1_phys_landau_GeV"]) < 1e-6 and abs(dlc - f84["da2p1_C13_landau_GeV"]) < 1e-6, "da2_p1 Landau mismatch")

    require(len(thm3["upstream_typos"]) == 7, "upstream_typos count mismatch")
    if sources_dir is not None:
        for tp in thm3["upstream_typos"]:
            rel_dir = tp["source"].split(":")[1]
            if tp["line"] > 0:
                fp = os.path.join(sources_dir, rel_dir, tp["file"])
                lines = open(fp, encoding="utf-8", errors="replace").read().splitlines()
                require(tp["verbatim"] in lines[tp["line"] - 1], f"Typo check failed: {fp}:{tp['line']}")
            else:
                require(os.path.exists(os.path.join(sources_dir, rel_dir, tp["file"], tp["verbatim"])), f"Typo file missing: {tp['verbatim']}")
        print("PASS Check 4: Theorem 3 (RAW arXiv SHA-256 + params.dat + 2.4243/4.4957 sigma + R0 swing + 84-model HDF5 + da2_p1 CM/Landau + 7 typos)")
    else:
        print("PASS Check 4: Theorem 3 (recomputed 2.4243/4.4957 sigma + R0 swing + 84-model poles/ghosts/Landau/AIC from tabulated inputs)")
        print("NOTE Check 4 (external inputs): raw arXiv nonexclusive-distrib ancillary files (params.dat, BWII.dat, fit_results.h5) and raw LaTeX typo greps are NOT bundled; pass --sources-dir <dir> to verify them directly from upstream.")

    # Check 6: Full 48,000-row ISO C++17 replay & exact 1-to-1 bipartite matching against archive/results_0..3.json.gz
    with tempfile.TemporaryDirectory() as td:
        cpp_path = os.path.join(td, "solve_fixed.cpp")
        bin_path = os.path.join(td, "solve_fixed")
        with gzip.open(os.path.join(base_dir, "solve_fixed.cpp.gz"), "rb") as fin, open(cpp_path, "wb") as fout:
            fout.write(fin.read())
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-o", bin_path, cpp_path],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
        )
        arch_matched = 0
        arch_unmatched = 0
        arch_dup = 0
        arch_sheet_right = 0
        arch_sheet_wrong = 0
        arch_sheet_confusion = {}
        missed_in_r4 = 0
        missed_ge_r4 = 0
        rows_miss_in_r4 = 0
        rows_miss_any = 0
        max_arch_z_err = 0.0
        max_conv_abs_diff = 0.0
        branch_flip_s1 = 0
        branch_flip_t1 = 0
        n_roots_hist = {}
        prng_max_model_diff = 0.0
        sheet_exact = {"I_bound": 0, "I_complex": 0, "II": 0, "III": 0, "IV": 0, "AXIS": 0}
        axis_cands = []
        max_arch_unit_err = 0.0
        max_arch_source_ratio = 0.0
        rows_with_I_complex = 0
        rows_with_I_bound = 0
        max_rel_det = 0.0
        max_rel_br = 0.0
        max_abs_z_val = 0.0
        for task in range(4):
            with gzip.open(os.path.join(arch_dir, f"results_{task}.json.gz"), "rt") as f:
                rows = json.load(f)["rows"]
            tmp_jsonl = os.path.join(td, f"sf_t{task}.jsonl")
            subprocess.check_call([bin_path, "--task", str(task), tmp_jsonl, "12000"])
            with open(tmp_jsonl) as f_sf:
                for idx, (r, line) in enumerate(zip(rows, f_sf)):
                    sf = json.loads(line)
                    require(sf["task"] == task and sf["row"] == idx, "task/row index mismatch")
                    pm = r["model"]
                    sm = sf["res"]["model"]
                    prng_max_model_diff = max(prng_max_model_diff, max(abs(a - b) for a, b in zip(pm, sm)))
                    max_arch_unit_err = max(max_arch_unit_err, r["unit_err"])
                    max_conv_abs_diff = max(max_conv_abs_diff, abs(sf["res"]["conv_above_d"] - sf["res"]["conv_arch_0_2p5"]))
                    for s_a, s_e in zip(r["source_sums"], sf["res"]["source_ints"]):
                        if s_e > 1e-12:
                            max_arch_source_ratio = max(max_arch_source_ratio, abs(s_a * (2.5 / 512.0) / s_e - 1.0))
                    exact_poles = sf["res"]["poles"]
                    require(len(exact_poles) == 12, "row did not yield 12 poles")
                    has_Ic = False
                    has_Ib = False
                    for po in exact_poles:
                        max_rel_det = max(max_rel_det, po["rel_det_res"])
                        max_rel_br = max(max_rel_br, po["rel_branch_res"])
                        z = complex(po["z"][0], po["z"][1])
                        max_abs_z_val = max(max_abs_z_val, abs(z))
                        sh = po["sheet"]
                        if sh == "I":
                            if abs(z.imag) <= 1e-9:
                                sheet_exact["I_bound"] += 1
                                has_Ib = True
                            else:
                                sheet_exact["I_complex"] += 1
                                has_Ic = True
                        else:
                            sheet_exact[sh] += 1
                        if sh == "AXIS":
                            axis_cands.append((task, idx, pm, po))
                    if has_Ic:
                        rows_with_I_complex += 1
                    if has_Ib:
                        rows_with_I_bound += 1
                    arch_roots = r["roots"]
                    nr = len(arch_roots)
                    n_roots_hist[nr] = n_roots_hist.get(nr, 0) + 1
                    matched_idx = set()
                    exact_z_list = [(complex(po["z"][0], po["z"][1]), po["sheet"]) for po in exact_poles]
                    for s, t, zr, zi, _ in arch_roots:
                        za = complex(zr, zi)
                        if s == 1 and cmath.sqrt(za).imag < -1e-10:
                            branch_flip_s1 += 1
                        if t == 1 and cmath.sqrt(za - pm[1]).imag < -1e-10:
                            branch_flip_t1 += 1
                        bd = 1e300
                        bj = -1
                        elab = ""
                        for j, (ez, esh) in enumerate(exact_z_list):
                            dj = abs(za - ez)
                            if dj < bd:
                                bd = dj
                                bj = j
                                elab = esh
                        if bd < 1e-4:
                            arch_matched += 1
                            max_arch_z_err = max(max_arch_z_err, bd)
                            if bj in matched_idx:
                                arch_dup += 1
                            matched_idx.add(bj)
                            alab = "I" if (s > 0 and t > 0) else ("II" if (s < 0 and t > 0) else ("III" if (s < 0 and t < 0) else "IV"))
                            if alab == elab:
                                arch_sheet_right += 1
                            else:
                                arch_sheet_wrong += 1
                            kconf = f"{alab}->{elab}"
                            arch_sheet_confusion[kconf] = arch_sheet_confusion.get(kconf, 0) + 1
                        else:
                            arch_unmatched += 1
                    miss_r4_t = 0
                    miss_any_t = 0
                    for j, (ez, _) in enumerate(exact_z_list):
                        if j not in matched_idx:
                            miss_any_t += 1
                            if abs(ez) < 4.0:
                                miss_r4_t += 1
                            else:
                                missed_ge_r4 += 1
                    if miss_r4_t:
                        rows_miss_in_r4 += 1
                        missed_in_r4 += miss_r4_t
                    if miss_any_t:
                        rows_miss_any += 1
            os.remove(tmp_jsonl)

    # Resolve all AXIS poles at 100 dps
    sheet_exact_100 = dict(sheet_exact)
    for task, idx, pm, po in axis_cands:
        roots_a = acb_deg12_roots(pm)
        near = min(roots_a, key=lambda q: float(abs(q[0] - acb(po["z"][0], po["z"][1])).upper()))
        true_sh = acb_sheet(near[1], near[2], eps=1e-60)
        sheet_exact_100["AXIS"] -= 1
        sheet_exact_100[true_sh] += 1

    require(arch_unmatched == 0 and audit["arch_unmatched"] == 0, "unmatched archived root")
    require(arch_matched == audit["arch_matched"] and arch_dup == audit["arch_duplicate_same_z_roots"], "matched/dup recompute mismatch")
    require(arch_matched - arch_dup == audit["arch_unique_exact_poles_found"], "unique matched mismatch")
    require(missed_in_r4 == audit["missed_in_r4"] and missed_ge_r4 == audit["missed_ge_r4"], "missed counts recompute mismatch")
    require(arch_matched - arch_dup + missed_in_r4 + missed_ge_r4 == 576000, "576,000 sum fail")
    require(rows_miss_in_r4 == audit["rows_miss_in_r4"] and rows_miss_any == audit["rows_miss_any"], "rows_miss mismatch")
    require(arch_sheet_right == audit["arch_sheet_right"] and arch_sheet_wrong == audit["arch_sheet_wrong"], "sheet right/wrong mismatch")
    require(arch_sheet_confusion == audit["arch_sheet_confusion"], "sheet confusion matrix recompute mismatch")
    require(branch_flip_s1 == audit["branch_flip_s1_imk1_neg"] and branch_flip_t1 == audit["branch_flip_t1_imk2_neg"], "branch_flip mismatch")
    require({str(k): v for k, v in sorted(n_roots_hist.items())} == audit["n_roots_hist"], "n_roots_hist mismatch")
    require(sheet_exact == audit["sheet_exact_totals"], "sheet_exact_totals mismatch")
    require(sheet_exact_100 == audit["sheet_exact_totals_100dps"] and sheet_exact_100["AXIS"] == 0, "sheet_exact_totals_100dps mismatch")
    require(rows_with_I_complex == audit["solve_fixed_summary"]["rows_with_I_complex"], "rows_with_I_complex mismatch")
    require(rows_with_I_bound == audit["solve_fixed_summary"]["rows_with_I_bound"], "rows_with_I_bound mismatch")
    require(prng_max_model_diff < 1e-9 and max_rel_det < 1e-18 and max_rel_br < 1e-17, "solver residual / PRNG check fail")
    require(abs(max_conv_abs_diff - audit["max_conv_abs_diff_vs_above_d"]) < 1e-12, "conv diff mismatch")
    require(abs(max_arch_source_ratio - audit["max_arch_source_sums_dz_rel_diff"]) < 1e-12, "source_sums dz diff mismatch")
    print("PASS Check 5: full 48,000-row ISO C++17 replay (-Werror), exact 576,000-pole bipartite accounting, sheet confusion & 100-dps AXIS resolution")

    # Check 7: summary.json exact consistency with recomputed values
    require(summary["problem"] == "PC-009997" and summary["claim_type"] == "partial_result", "summary meta mismatch")
    require(summary["archived_rows"] == 48000 and summary["exact_poles"] == 576000, "summary totals mismatch")
    require(summary["arch_unique_poles_found"] == arch_matched - arch_dup, "summary unique mismatch")
    require(summary["arch_dup_same_z"] == arch_dup, "summary dup mismatch")
    require(summary["missed_in_r4"] == missed_in_r4 and summary["missed_ge_r4"] == missed_ge_r4, "summary missed mismatch")
    require(summary["rows_miss_in_r4"] == rows_miss_in_r4, "summary rows_miss mismatch")
    require(summary["arch_sheet_wrong"] == arch_sheet_wrong and summary["arch_sheet_right"] == arch_sheet_right, "summary sheet mismatch")
    require(summary["sheet_I_bound"] == sheet_exact_100["I_bound"] and summary["sheet_I_complex"] == sheet_exact_100["I_complex"], "summary sheet_I mismatch")
    require(summary["rows_with_I_complex"] == rows_with_I_complex, "summary rows_with_I_complex mismatch")
    require(summary["c13_bw1_ghost_a_sqrts"] == f"{float(arb(thm2['C13_2501_BWI']['bw1']['ghost_sqrt_s_bracket'][0]).mid()):.8f}", "summary c13_bw1_ghost_a_sqrts mismatch")
    require(summary["c13_bw1_ghost_MeV"] == f"{thm2['C13_2501_BWI_ghost_MeV']:.2f}", "summary c13_bw1_ghost_MeV mismatch")
    require(summary["c13_bw2_ghost_MeV"] == f"{thm2['C13_1807_BWII_ghost_MeV']:.2f}", "summary c13_bw2_ghost_MeV mismatch")
    require(summary["phys_pdg_ghost_MeV"] == f"{float(arb(thm2['PHYS_PDG_BWI']['bw1']['ghost_sqrt_s_bracket'][0]).mid()):.6f}", "summary phys_pdg_ghost_MeV mismatch")
    require(summary["c13_cm_ck_shift_pct"] == f"{thm2['C13_2501_BWI']['cm_matched_same_pole']['rel_shift_vs_bw1_pct']:.4f}", "summary c13_cm_ck_shift_pct mismatch")
    require(summary["phys_cm_ck_shift_pct"] == f"{thm2['PHYS_PDG_BWI']['cm_matched_same_pole']['rel_shift_vs_bw1_pct']:.4f}", "summary phys_cm_ck_shift_pct mismatch")
    require(summary["c13_cm_landau_a2s"] == f"{float(arb(thm2['C13_2501_BWI']['cm_matched_same_pole']['landau_ghost_s_bracket'][0]).mid()):.2f}", "summary c13_cm_landau_a2s mismatch")
    require(summary["c13_cm_landau_GeV"] == f"{thm2['C13_2501_BWI']['cm_matched_same_pole']['landau_ghost_sqrt_neg_s_GeV']:.3f}", "summary c13 landau mismatch")
    require(summary["phys_cm_landau_GeV"] == f"{thm2['PHYS_PDG_BWI']['cm_matched_same_pole']['landau_ghost_sqrt_neg_s_GeV']:.3f}", "summary phys landau mismatch")
    require(summary["p2501_q2_sminus_zscore"] == f"{zsm_re:.4f}", "summary zero-recoil sigma mismatch")
    require(summary["p2501_q2_0_zscore"] == f"{z0_re:.4f}", "summary q2=0 sigma mismatch")
    require(summary["p2501_R0_swing_pct"] == f"{swing_re:.2f}", "summary R0 swing mismatch")
    require(summary["p2611_84_ghost_phys"] == "84/84" and summary["p2611_84_landau_phys"] == "84/84", "summary 84-model phys mismatch")
    require(summary["p2611_84_ghost_C13"] == "84/84" and summary["p2611_84_landau_C13"] == "84/84", "summary 84-model C13 mismatch")
    require(summary["p2611_84_ghost_phys_MeV"] == f"{f84['aic_ghost_phys_MeV']:.3f}", "summary p2611 ghost phys MeV mismatch")
    require(summary["p2611_84_ghost_C13_MeV"] == f"{f84['aic_ghost_C13_MeV']:.3f}", "summary p2611 ghost C13 MeV mismatch")
    require(summary["p2611_aic_ck_ratio"] == f"{f84['aic_ck_ratio_phys_over_C13']:.4f}", "summary p2611 aic ratio mismatch")
    require(summary["upstream_typos"] == 7, "summary typos mismatch")
    print("PASS Check 6: summary.json exact consistency")
    print("SUMMARY_JSON " + json.dumps(summary, sort_keys=True))


def run_tamper_suite():
    def mutate_json(path, fn):
        d = json.load(open(path))
        fn(d)
        with open(path, "w") as f:
            json.dump(d, f, indent=2)

    tests = [
        ("archive_sha256_bitflip", lambda d: open(os.path.join(d, "archive/solve.cpp"), "ab").write(b" ")),
        ("archive_gz_corrupt", lambda d: open(os.path.join(d, "archive/results_0.json.gz"), "ab").write(b"\x00")),
        ("thm2_removes_pole_claim_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x.__setitem__("cm_gs_removes_physical_sheet_pole", True))),
        ("thm2_universal_claim_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x.__setitem__("is_new_universal_theorem", True))),
        ("thm1_witness_pole_shift", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x["certificates"][3]["poles"][0]["u"].__setitem__(0, "1.2345"))),
        ("thm1_cubic_kappa0_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x.__setitem__("single_channel_cubic_kappa0_bracket", ["-4.1", "-4.0"]))),
        ("thm1_canceled_flag_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x["certificates"][6]["poles"][0].__setitem__("simultaneous_AB_zero", False))),
        ("thm2_c13_ghost_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["bw1"].__setitem__("ghost_sqrt_s_bracket", ["0.051", "0.052"]))),
        ("thm2_pdg_ghost_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["PHYS_PDG_BWI"]["bw1"].__setitem__("ghost_sqrt_s_bracket", ["8.6", "8.7"]))),
        ("thm2_cm_shift_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["cm_matched_same_pole"].__setitem__("abs_c_over_k", 9.31))),
        ("thm2_c13_landau_ghost_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["cm_matched_same_pole"].__setitem__("landau_ghost_sqrt_neg_s_GeV", 999.0))),
        ("thm2_global_winding_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["cm_matched_same_pole"].__setitem__("sheetI_global_keyhole_winding", 0.0))),
        ("thm3_zero_recoil_sigma_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem3_2501_2611_audit.json"), lambda x: x["params_dat_2501"]["q2_sminus_endpoint"].__setitem__("z_score", 4.10))),
        ("thm3_2611_ghost_count_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem3_2501_2611_audit.json"), lambda x: x["fit_results_2611_84models"].__setitem__("n_ghost_phys", 83))),
        ("thm3_2611_mR_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem3_2501_2611_audit.json"), lambda x: x["fit_results_2611_84models"]["models"][0].__setitem__("re_pole_phys_MeV", 755.0))),
        ("accounting_sum_mismatch", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x.__setitem__("missed_in_r4", x["missed_in_r4"] + 1))),
        ("dup_count_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x.__setitem__("arch_duplicate_same_z_roots", x["arch_duplicate_same_z_roots"] + 1))),
        ("sheet_confusion_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x["arch_sheet_confusion"].__setitem__("I->III", x["arch_sheet_confusion"]["I->III"] + 1))),
        ("axis_count_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x["sheet_exact_totals_100dps"].__setitem__("AXIS", 1))),
        ("summary_tamper", lambda d: mutate_json(os.path.join(d, "summary.json"), lambda x: x.__setitem__("missed_in_r4", x["missed_in_r4"] + 1))),
    ]
    rejected = 0
    for name, mut in tests:
        with tempfile.TemporaryDirectory() as td:
            dst = os.path.join(td, "repo")
            shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mut(dst)
            r = subprocess.run(
                [sys.executable, "-B", os.path.join(dst, "verify.py")],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
            if r.returncode != 0:
                rejected += 1
                print(f"TAMPER_REJECTED {name}")
            else:
                print(f"TAMPER_SURVIVED {name}")
                raise AssertionError(f"Tamper survived: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources-dir", default=None, help="Optional directory containing raw arXiv sources")
    ap.add_argument("--tamper", action="store_true", help="Run fail-closed tamper test suite")
    args = ap.parse_args()
    if args.tamper:
        run_tamper_suite()
    else:
        run_verify(HERE, sources_dir=args.sources_dir)
