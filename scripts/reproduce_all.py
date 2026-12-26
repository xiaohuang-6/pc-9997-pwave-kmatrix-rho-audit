#!/usr/bin/env python3
"""Deterministic generator for all PC-009997 data files and summary.json.

Regenerates:
  - data/archive_audit.json
  - data/theorem1_uniformization.json
  - data/theorem2_rho_ghost_and_cm.json
  - data/theorem3_2501_2611_audit.json
  - summary.json

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/reproduce_all.py --sources-dir /path/to/arxiv_sources

Expected layout under --sources-dir (downloaded directly from arXiv; not redistributed here
because those preprints carry the arXiv nonexclusive-distrib 1.0 license):
  2501.00903/anc/params.dat
  2501.00903/main.tex
  1807.08357/anc/BWII.dat
  2611.21112/anc/fit_results.h5
  2611.21112/anc/suplemental_material.pdf
  2502.07333/Bl4andVub.tex
  2212.08833/lat22_leskovec.tex
"""
import argparse
import cmath
import gzip
import hashlib
import json
import math
import os
import subprocess
import tempfile

import h5py
import numpy as np
from flint import arb, acb, acb_poly, fmpq, ctx

ctx.dps = 100
HBARC = arb("197.3269804")
A_C13_FM = arb("0.11403")

EXPECTED_SOURCES_SHA256 = {
    "2501.00903/anc/params.dat": "3a9a505c12f24b88bc85d746b9fe90c93181066947e67eb75cee1521434bd2f2",
    "1807.08357/anc/BWII.dat": "59dae9d6b797dc508f134cce18359086f53681ccac1420e2c8a0222fcb148558",
    "2611.21112/anc/fit_results.h5": "1b3ad2d27dad1fc63873bfce3a52666dacedd86c9af4624349db3aa1eae16cda",
    "2501.00903/main.tex": "2cfda62ed792d610f685e1d7ecbed3d50c8bb8519b305a203f66ed10447cde95",
    "2502.07333/Bl4andVub.tex": "5c12259b61e0bc9b726dcab5f109967d13026e5bf89818c25f7f554d7e8290e9",
    "2212.08833/lat22_leskovec.tex": "a41ea57453a2c3b9fcd83ab1c79556373924756684b455b6907ce7cb69a37b6b",
}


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


def acb_from_val(val):
    if isinstance(val, (acb, arb)):
        return acb(val)
    if isinstance(val, tuple):
        return acb(arb(fmpq(val[0], val[1])))
    if isinstance(val, int):
        return acb(val)
    return acb(arb(repr(float(val))))


def det_uv_acb(p, u, v):
    m, d, g1, g2, c1, c2, x, l = p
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
    m, d, g1, g2, c1, c2, x = [acb_from_val(v) for v in p_in[:7]]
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
                # Purely imaginary u = i*kappa => u^2 - d = -(kappa^2 + d) < 0; avoid acb.sqrt cut!
                u = acb(0, u.imag)
                v = acb(0, (u.imag * u.imag + d.real).sqrt())
            else:
                v = (u * u - d).sqrt()
                if float(v.imag.mid()) < 0:
                    v = -v
            out.append((u * u, u, v, abs(det_uv_acb([m, d, g1, g2, c1, c2, x, l], u, v)), abs(v * v - (u * u - d)), True))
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
                v = ts * vs
                out.append((m, us, v, abs(det_uv_acb([m, d, g1, g2, c1, c2, x, l], us, v)), abs(v * v - (us * us - d)), True))
        for u in P_red.roots(tol=1e-65, maxprec=1024):
            v = A1(u) / (acb(0, 1) * B1(u))
            out.append((u * u, u, v, abs(det_uv_acb([m, d, g1, g2, c1, c2, x, l], u, v)), abs(v * v - (u * u - d)), False))
        return out

    P = A * A + acb_poly([-d, 0, 1]) * B * B
    out = []
    for u in P.roots(tol=1e-65, maxprec=1024):
        Au = A(u)
        Bu = B(u)
        v = Au / (acb(0, 1) * Bu)
        out.append((u * u, u, v, abs(det_uv_acb([m, d, g1, g2, c1, c2, x, l], u, v)), abs(v * v - (u * u - d)), False))
    return out


def acb_sheet(u, v, eps=1e-50):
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


def acb_fmt(z, digits=18):
    return [f"{float(z.real.mid()):.{digits}g}", f"{float(z.imag.mid()):.{digits}g}"]


def arb_bracket_str(x, digits=20):
    return [x.lower().str(digits, more=False), x.upper().str(digits, more=False)]


def k_sheet_II(s, mpi2):
    k = (s / 4 - mpi2).sqrt()
    return -k if float(k.imag.mid()) > 0 else k


def k_sheet_I_holo(s, mpi2):
    # Analytic on C \ ((-inf, 0] U [4*mpi2, +inf)) with k = +i*sqrt(mpi2 - s/4) for s in (0, 4*mpi2).
    return acb(0, 1) * (mpi2 - s / 4).sqrt()


def bw1_D(s, mR, g, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    return mR * mR - s - acb(0, 1) * (g * g / (6 * arb.pi())) * (k ** 3) / s.sqrt()


def bw1_dD(s, mR, g, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    sq = s.sqrt()
    dk3_sq = (acb(3) / 8) * k / sq - (acb(1) / 2) * (k ** 3) / (s * sq)
    return -1 - acb(0, 1) * (g * g / (6 * arb.pi())) * dk3_sq


def bw2_D(s, mR, g, r02, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    sq = s.sqrt()
    kR2 = mR * mR / 4 - mpi2
    bar = (1 + kR2 * r02) / (1 + k * k * r02)
    return mR * mR - s - acb(0, 1) * (g * g / (6 * arb.pi())) * (k ** 3) / sq * bar


def bw2_dD(s, mR, g, r02, mpi2, sheet=2):
    k = k_sheet_I_holo(s, mpi2) if sheet == 1 else k_sheet_II(s, mpi2)
    sq = s.sqrt()
    kR2 = mR * mR / 4 - mpi2
    den = 1 + k * k * r02
    bar = (1 + kR2 * r02) / den
    dbar = -(1 + kR2 * r02) * (r02 / 4) / (den * den)
    dk3_sq = (acb(3) / 8) * k / sq - (acb(1) / 2) * (k ** 3) / (s * sq)
    return -1 - acb(0, 1) * (g * g / (6 * arb.pi())) * (dk3_sq * bar + (k ** 3 / sq) * dbar)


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
    c0 = k2_r * Re_Is_r
    c1 = (acb(1) / 4) * Re_Is_r + k2_r * Re_dIs_r
    return c0, c1


def I_GS_pwave(s, m_ref, mpi2, sheet=1):
    c0, c1 = gs_subtractions(m_ref, mpi2)
    return I_CM_pwave(s, mpi2, sheet) - c0 - (s - m_ref * m_ref) * c1


def dI_GS_pwave(s, m_ref, mpi2, sheet=1):
    _, c1 = gs_subtractions(m_ref, mpi2)
    return dI_CM_pwave(s, mpi2, sheet) - c1


def newton_analytic_mid(f, df, z0, tol=1e-75, maxit=60):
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
    ff = f(z)
    return z, abs(ff), abs(ff) / abs(df(z))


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
    max_dp = 0.0
    for v1, v2 in zip(vals, vals[1:] + vals[:1]):
        c1 = complex(float(v1.real.mid()), float(v1.imag.mid()))
        c2 = complex(float(v2.real.mid()), float(v2.imag.mid()))
        dp = cmath.phase(c2 / c1)
        max_dp = max(max_dp, abs(dp))
        tot += dp
    if max_dp >= 2.5:
        raise RuntimeError(f"Keyhole phase step too large: {max_dp:.3f}")
    return tot / (2 * math.pi)


def circle_winding(fn, center, radius, n=200, cluster_pi=False):
    if cluster_pi:
        thetas = [arb.pi() + arb.pi() * (((arb(j) / n) * 2 - 1) ** 3) for j in range(n)]
    else:
        thetas = [2 * arb.pi() * j / n for j in range(n)]
    pts = [center + radius * acb(th.cos(), th.sin()) for th in thetas]
    vals = [fn(z) for z in pts]
    tot = 0.0
    max_dp = 0.0
    for v1, v2 in zip(vals, vals[1:] + vals[:1]):
        c1 = complex(float(v1.real.mid()), float(v1.imag.mid()))
        c2 = complex(float(v2.real.mid()), float(v2.imag.mid()))
        dp = cmath.phase(c2 / c1)
        max_dp = max(max_dp, abs(dp))
        tot += dp
    if max_dp >= 2.5:
        raise RuntimeError(f"Circle phase step too large: {max_dp:.3f}")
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
    assert float(D_real(hi).lower()) > 0 and float(D_real(lo).upper()) < 0
    for _ in range(360):
        mid = (lo + hi) / 2
        if D_real(mid) < 0:
            lo = mid
        else:
            hi = mid
    sL = (lo + hi) / 2
    res_ub = float(abs(D_real(sL)).upper())
    asymp_abs = mpi2 * (128 * arb.pi() ** 2 * beta + 2).exp()
    return sL, res_ub, asymp_abs


def build_archive_audit(repo_dir):
    arch_dir = os.path.join(repo_dir, "archive")
    archive_manifest = {}
    for fn in ["problem.json", "README.md", "solve.cpp",
               "results_0.json.gz", "results_1.json.gz", "results_2.json.gz", "results_3.json.gz"]:
        p = os.path.join(arch_dir, fn)
        entry = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
        if fn.endswith(".gz"):
            rh, rn = sha256_gz_raw(p)
            entry["raw_bytes"] = rn
            entry["raw_sha256"] = rh
        archive_manifest[fn] = entry

    with tempfile.TemporaryDirectory() as td:
        cpp_path = os.path.join(td, "solve_fixed.cpp")
        bin_path = os.path.join(td, "solve_fixed")
        with gzip.open(os.path.join(repo_dir, "solve_fixed.cpp.gz"), "rb") as fin, open(cpp_path, "wb") as fout:
            fout.write(fin.read())
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-o", bin_path, cpp_path],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
        )
        sf_sum = json.loads(subprocess.check_output([bin_path, "--summary-all"], text=True).strip())

        arch_matched = 0
        arch_unmatched = 0
        arch_dup = 0
        arch_dup_examples = []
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
        axis_candidates = []
        n_roots_hist = {}
        prng_max_model_diff = 0.0
        sheet_exact_totals = {"I_bound": 0, "I_complex": 0, "II": 0, "III": 0, "IV": 0, "AXIS": 0}
        max_arch_unit_err = 0.0
        max_arch_source_ratio = 0.0
        extreme_models = {}

        for task in range(4):
            with gzip.open(os.path.join(arch_dir, f"results_{task}.json.gz"), "rt") as f:
                data = json.load(f)
            tmp_jsonl = os.path.join(td, f"sf_t{task}.jsonl")
            subprocess.check_call([bin_path, "--task", str(task), tmp_jsonl, "12000"])
            with open(tmp_jsonl) as f_sf:
                for idx, (r, line) in enumerate(zip(data["rows"], f_sf)):
                    sf = json.loads(line)
                    assert sf["task"] == task and sf["row"] == idx
                    pm = r["model"]
                    sm = sf["res"]["model"]
                    if (task, idx) in ((0, 0), (0, 7760), (2, 3051)):
                        extreme_models[(task, idx)] = pm
                    prng_max_model_diff = max(prng_max_model_diff, max(abs(a - b) for a, b in zip(pm, sm)))
                    max_arch_unit_err = max(max_arch_unit_err, r["unit_err"])
                    max_conv_abs_diff = max(max_conv_abs_diff, abs(sf["res"]["conv_above_d"] - sf["res"]["conv_arch_0_2p5"]))
                    for s_a, s_e in zip(r["source_sums"], sf["res"]["source_ints"]):
                        if s_e > 1e-12:
                            max_arch_source_ratio = max(max_arch_source_ratio, abs(s_a * (2.5 / 512.0) / s_e - 1.0))

                    exact_poles = sf["res"]["poles"]
                    for po in exact_poles:
                        sh = po["sheet"]
                        z = complex(po["z"][0], po["z"][1])
                        if sh == "I":
                            sheet_exact_totals["I_bound" if abs(z.imag) <= 1e-9 else "I_complex"] += 1
                        else:
                            sheet_exact_totals[sh] += 1
                        if sh == "AXIS":
                            axis_candidates.append((task, idx, pm, po))

                    arch_roots = r["roots"]
                    nr = len(arch_roots)
                    n_roots_hist[nr] = n_roots_hist.get(nr, 0) + 1
                    matched_exact_idx = set()
                    exact_z_list = [(complex(po["z"][0], po["z"][1]), po) for po in exact_poles]
                    for s, t, zr, zi, _ in arch_roots:
                        za = complex(zr, zi)
                        k1_a = s * cmath.sqrt(za)
                        k2_a = t * cmath.sqrt(za - pm[1])
                        if s == 1 and k1_a.imag < -1e-10:
                            branch_flip_s1 += 1
                        if t == 1 and k2_a.imag < -1e-10:
                            branch_flip_t1 += 1
                        bd = 1e300
                        bj = -1
                        bpo = None
                        for j, (ez, po) in enumerate(exact_z_list):
                            dj = abs(za - ez)
                            if dj < bd:
                                bd = dj
                                bj = j
                                bpo = po
                        if bd < 1e-4:
                            arch_matched += 1
                            max_arch_z_err = max(max_arch_z_err, bd)
                            if bj in matched_exact_idx:
                                arch_dup += 1
                                if len(arch_dup_examples) < 6:
                                    arch_dup_examples.append({
                                        "task": task, "row": idx, "za": [zr, zi],
                                        "s": s, "t": t, "exact_sheet": bpo["sheet"], "exact_z": bpo["z"],
                                    })
                            matched_exact_idx.add(bj)
                            alab = "I" if (s > 0 and t > 0) else ("II" if (s < 0 and t > 0) else ("III" if (s < 0 and t < 0) else "IV"))
                            elab = bpo["sheet"]
                            if alab == elab:
                                arch_sheet_right += 1
                            else:
                                arch_sheet_wrong += 1
                            key = f"{alab}->{elab}"
                            arch_sheet_confusion[key] = arch_sheet_confusion.get(key, 0) + 1
                        else:
                            arch_unmatched += 1

                    miss_r4_t = 0
                    miss_any_t = 0
                    for j, (ez, _) in enumerate(exact_z_list):
                        if j not in matched_exact_idx:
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

    axis_100dps = []
    sheet_exact_100 = dict(sheet_exact_totals)
    for task, idx, pm, po in axis_candidates:
        roots = acb_deg12_roots(pm)
        near = min(roots, key=lambda q: float(abs(q[0] - acb(po["z"][0], po["z"][1])).upper()))
        true_sh = acb_sheet(near[1], near[2], eps=1e-60)
        sheet_exact_100["AXIS"] -= 1
        sheet_exact_100[true_sh] += 1
        axis_100dps.append({
            "task": task, "row": idx, "model": pm,
            "z": acb_fmt(near[0]), "u": acb_fmt(near[1]), "v": acb_fmt(near[2]),
            "det_res_ub": float(near[3].upper()), "br_res_ub": float(near[4].upper()),
            "true_sheet_100dps": true_sh,
        })

    assert arch_matched - arch_dup + missed_in_r4 + missed_ge_r4 == 576000
    assert arch_unmatched == 0
    assert sheet_exact_100["AXIS"] == 0

    audit = {
        "problem": "PC-009997",
        "archive_manifest": archive_manifest,
        "total_rows": 48000, "tasks": 4, "rows_per_task": 12000, "paths": 1200, "steps_per_path": 40,
        "prng_max_model_diff": prng_max_model_diff,
        "max_arch_unit_err": max_arch_unit_err,
        "arch_total_roots": arch_matched + arch_unmatched,
        "arch_matched": arch_matched, "arch_unmatched": arch_unmatched,
        "arch_unique_exact_poles_found": arch_matched - arch_dup,
        "arch_duplicate_same_z_roots": arch_dup,
        "arch_duplicate_examples": arch_dup_examples,
        "exact_total_poles": 576000,
        "exact_total_missed": missed_in_r4 + missed_ge_r4,
        "missed_in_r4": missed_in_r4, "missed_ge_r4": missed_ge_r4,
        "rows_miss_in_r4": rows_miss_in_r4, "rows_miss_any": rows_miss_any,
        "max_arch_z_err": max_arch_z_err,
        "arch_sheet_right": arch_sheet_right, "arch_sheet_wrong": arch_sheet_wrong,
        "arch_sheet_confusion": arch_sheet_confusion,
        "branch_flip_s1_imk1_neg": branch_flip_s1, "branch_flip_t1_imk2_neg": branch_flip_t1,
        "max_conv_abs_diff_vs_above_d": max_conv_abs_diff,
        "subthreshold_zero_domain_frac": 2.0 / 2.5,
        "max_arch_source_sums_dz_rel_diff": max_arch_source_ratio,
        "n_roots_hist": {str(k): v for k, v in sorted(n_roots_hist.items())},
        "sheet_exact_totals": sheet_exact_totals,
        "solve_fixed_summary": sf_sum,
        "axis_poles_100dps": axis_100dps,
        "sheet_exact_totals_100dps": sheet_exact_100,
    }
    return audit, extreme_models


def build_theorem1(repo_dir, extreme_models):
    def certify_model_100(name, model_vals):
        roots = acb_deg12_roots(model_vals)
        sh_c = {}
        max_dr = 0.0
        max_br = 0.0
        pole_list = []
        for z, u, v, dr, br, sim in roots:
            sh = acb_sheet(u, v)
            sh_c[sh] = sh_c.get(sh, 0) + 1
            max_dr = max(max_dr, float(dr.upper()))
            max_br = max(max_br, float(br.upper()))
            pole_list.append({
                "sheet": sh, "simultaneous_AB_zero": sim,
                "z": acb_fmt(z, 18), "u": acb_fmt(u, 18), "v": acb_fmt(v, 18),
                "det_res_ub": float(dr.upper()), "br_res_ub": float(br.upper()),
            })
        pole_list.sort(key=lambda q: (q["sheet"], float(q["z"][0]), float(q["z"][1])))
        return {
            "name": name,
            "model": [f"{v[0]}/{v[1]}" if isinstance(v, tuple) else v for v in model_vals],
            "n_poles": len(pole_list),
            "sheet_counts": sh_c,
            "max_det_res_ub": max_dr, "max_br_res_ub": max_br,
            "poles": pole_list,
        }

    p_r0 = extreme_models[(0, 0)]
    p_worst_Ic = extreme_models[(0, 7760)]
    p_worst_z = extreme_models[(2, 3051)]
    w_tachy = [(2, 5), (2, 1), (1, 2), (1, 4), (1, 5), (1, 5), (1, 4), 1]
    w_cplx = [(2, 5), (2, 1), (1, 20), (3, 10), (1, 100), (-3, 100), (1, 25), 1]
    w_cubic = [(2, 5), (2, 1), (1, 2), (0, 1), (0, 1), (0, 1), (0, 1), 1]
    w_canc = [(2, 5), (2, 1), (0, 1), (0, 1), (1, 5), (-1, 4), (1, 10), 1]

    t1_certs = [
        certify_model_100("archive_worst_abs_z_t2_r3051", p_worst_z),
        certify_model_100("archive_worst_sheetI_complex_t0_r7760", p_worst_Ic),
        certify_model_100("archive_shard0_row0_missed_r4", p_r0),
        certify_model_100("sheet1_tachyonic_ghost_witness", w_tachy),
        certify_model_100("sheet1_complex_ghost_witness", w_cplx),
        certify_model_100("single_channel_cubic_witness", w_cubic),
        certify_model_100("canceled_bare_pole_witness", w_canc),
    ]

    # Exact cubic sign-change bracket on h(kappa) = m + kappa^2 - g1^2 * kappa^3 = 0 => kappa_0 > +1/g1^2 = 4 (Sheet I!)
    g1_c = arb(1) / 2
    m_c = arb(2) / 5
    def cub_h(kap):
        return m_c + kap * kap - g1_c * g1_c * (kap ** 3)
    k_lo, k_hi = arb(4), arb(10)
    assert float(cub_h(k_lo).lower()) > 0 and float(cub_h(k_hi).upper()) < 0
    for _ in range(300):
        km = (k_lo + k_hi) / 2
        if cub_h(km) > 0:
            k_lo = km
        else:
            k_hi = km
    kap0 = (k_lo + k_hi) / 2

    dc_wz = p_worst_z[4] * p_worst_z[5] - p_worst_z[6] ** 2
    asymp_wz = -(p_worst_z[4] / dc_wz) ** 2
    min_wz = min(float(p["z"][0]) for p in t1_certs[0]["poles"])

    def poly_np(p):
        m, d, g1, g2, c1, c2, x, _ = p
        A = np.array([m, 0.0, -1.0, -1j * (m * c1 + g1 * g1), 0.0, 1j * c1], dtype=np.complex128)
        detc = c1 * c2 - x * x
        cg = g2 * g2 * c1 + g1 * g1 * c2 - 2.0 * x * g1 * g2
        B = np.array([m * c2 + g2 * g2, 0.0, -c2, -1j * (m * detc + cg), 0.0, 1j * detc], dtype=np.complex128)
        P = np.zeros(13, dtype=np.complex128)
        A2 = np.convolve(A, A)
        B2 = np.convolve(B, B)
        P[:len(A2)] += A2
        t = np.convolve(np.array([-d, 0.0, 1.0]), B2)
        P[:len(t)] += t
        return P, A, B

    with gzip.open(os.path.join(repo_dir, "archive/results_0.json.gz"), "rt") as f:
        rows0 = json.load(f)["rows"][:40]
    traj_summary = []
    for idx, r in enumerate(rows0):
        pm = r["model"]
        P, A, B = poly_np(pm)
        s2, s3 = [], []
        for u in np.roots(P[::-1]):
            v = np.polyval(A[::-1], u) / (1j * np.polyval(B[::-1], u))
            z = u * u
            if u.imag < 0 and v.imag > 0 and 0.35 < z.real < 0.6 and z.imag < 0:
                s2.append([float(z.real), float(z.imag)])
            if u.imag < 0 and v.imag < 0 and 0.20 < z.real < 0.5 and z.imag < 0:
                s3.append([float(z.real), float(z.imag)])
        traj_summary.append({
            "step": idx, "a": round(r["a"], 8), "g1": round(pm[2], 8),
            "sheet_II_res": s2[0] if s2 else None, "sheet_III_res": s3[0] if s3 else None,
        })

    return {
        "uniformization_degree": 12,
        "involution_identity": "P(-conj(u)) = conj(P(u)), v(-conj(u)) = -conj(v(u))",
        "certificates": t1_certs,
        "single_channel_cubic_ghost_sheet": "I",
        "single_channel_cubic_kappa0_bracket": arb_bracket_str(kap0, 20),
        "single_channel_cubic_z0_bracket": arb_bracket_str(-(kap0 ** 2), 20),
        "worst_abs_z_asymp": asymp_wz,
        "worst_abs_z_exact": min_wz,
        "worst_abs_z_rel_err": abs(min_wz - asymp_wz) / abs(min_wz),
        "path_0_0_trajectory": traj_summary,
    }


def analyze_rho_system(label, mR_s, g_s, mpi_s, to_GeV, window=None):
    mR = arb(mR_s)
    g = arb(g_s)
    mpi = arb(mpi_s)
    mpi2 = mpi * mpi
    z0_guess = acb(mR * mR, -mR * (g * g / (6 * arb.pi())) * ((mR * mR / 4 - mpi2).sqrt() ** 3) / (mR * mR))
    s_rho, f_res, err_rho = newton_analytic_mid(
        lambda s: bw1_D(s, mR, g, mpi2, 2),
        lambda s: bw1_dD(s, mR, g, mpi2, 2),
        z0_guess,
    )
    sq_rho = s_rho.sqrt()
    k_rho = k_sheet_II(s_rho, mpi2)
    cr2 = -(acb(8) / 3) * g * g * k_rho * k_rho / bw1_dD(s_rho, mR, g, mpi2, 2)
    ck_bw1 = abs(cr2.sqrt() / k_rho)

    # BW I subthreshold Sheet-I ghost pole in (0, 4*mpi2)
    def bw1_real_I(s):
        kap = (mpi2 - s / 4).sqrt()
        return mR * mR - s - (g * g / (6 * arb.pi())) * (kap ** 3) / s.sqrt()

    lo, hi = mpi2 * arb("1e-10"), arb("3.99") * mpi2
    assert float(bw1_real_I(lo).upper()) < 0 and float(bw1_real_I(hi).lower()) > 0
    for _ in range(300):
        mid = (lo + hi) / 2
        if bw1_real_I(mid) < 0:
            lo = mid
        else:
            hi = mid
    s_gh = (lo + hi) / 2
    sq_gh = s_gh.sqrt()
    asymp_gh = (g * g * mpi ** 3) / (6 * arb.pi() * mR * mR)
    bw1_rad = arb(2) * mpi2 - arb("0.25") * s_gh
    bw1_sub_w = circle_winding(
        lambda z: bw1_D(z, mR, g, mpi2, 1), arb(2) * mpi2, bw1_rad, n=200, cluster_pi=True
    )

    # CM matched to exact same Sheet-II pole s_rho
    I_pole = I_CM_pwave(s_rho, mpi2, sheet=2)
    beta_cm = -I_pole.imag / s_rho.imag
    alpha_cm = beta_cm * s_rho.real + I_pole.real
    gK_cm = (1 / beta_cm).sqrt()
    g_cm = gK_cm * (arb(3) / 8).sqrt()
    m_cm = (alpha_cm / beta_cm).sqrt()
    cr2_cm = -k_rho * k_rho / (-beta_cm - dI_CM_pwave(s_rho, mpi2, sheet=2))
    ck_cm = abs(cr2_cm.sqrt() / k_rho)
    cm_pole_res = float(abs(alpha_cm - beta_cm * s_rho - I_pole).upper())

    def D_cm(z):
        return alpha_cm - beta_cm * z - I_CM_pwave(z, mpi2, 1)

    # GS matched to exact same Sheet-II pole s_rho
    Igs_pole = I_GS_pwave(s_rho, mR, mpi2, sheet=2)
    beta_gs = -Igs_pole.imag / s_rho.imag
    alpha_gs = beta_gs * s_rho.real + Igs_pole.real
    gK_gs = (1 / beta_gs).sqrt()
    g_gs = gK_gs * (arb(3) / 8).sqrt()
    m_gs = (alpha_gs / beta_gs).sqrt()
    cr2_gs = -k_rho * k_rho / (-beta_gs - dI_GS_pwave(s_rho, mR, mpi2, sheet=2))
    ck_gs = abs(cr2_gs.sqrt() / k_rho)

    def D_gs(z):
        return alpha_gs - beta_gs * z - I_GS_pwave(z, mR, mpi2, 1)

    # Subthreshold positivity on [0, 4*mpi2)
    cm_s1_vals = [
        float((alpha_cm - beta_cm * arb(repr(float(sv))) - I_CM_pwave(acb(arb(repr(float(sv))), arb("1e-50")), mpi2, 1).real).mid())
        for sv in np.linspace(float(mpi2) * 1e-6, float(4 * mpi2) * 0.9999, 300)
    ]
    gs_s1_vals = [
        float((alpha_gs - beta_gs * arb(repr(float(sv))) - I_GS_pwave(acb(arb(repr(float(sv))), arb("1e-50")), mR, mpi2, 1).real).mid())
        for sv in np.linspace(float(mpi2) * 1e-6, float(4 * mpi2) * 0.9999, 300)
    ]

    # Deep Euclidean Landau ghost pole s_L < 0 on Sheet I (exact CM == GS!)
    s_L, landau_res_ub, asymp_abs_sL = find_landau_ghost(alpha_cm, beta_cm, mpi2)
    sq_neg_sL = (-s_L).sqrt()
    gs_cm_sL_diff = float(abs(D_gs(acb(s_L)) - D_cm(acb(s_L))).upper())
    conc_pts = [s_L * 10, s_L, s_L / 100, -mpi2, -mpi2 / 10, mpi2 / 2, mpi2 * 3]
    concavity_ok = all(float(d2I_CM_real(sv, mpi2).lower()) > 0 for sv in conc_pts)
    assert concavity_ok

    # Local (misses s_L!) vs global/far (encloses s_L!) keyhole contour windings
    w_local = keyhole_winding(D_cm, 20 * mR * mR, mpi2)
    w_global = keyhole_winding(D_cm, 2 * abs(s_L), mpi2)
    w_far = keyhole_winding(D_cm, 100 * abs(s_L), mpi2)

    out = {
        "label": label,
        "inputs": {"mR": mR_s, "g": g_s, "mpi": mpi_s},
        "bw1": {
            "sqrt_s_rho": acb_fmt(sq_rho, 16),
            "k_rho": acb_fmt(k_rho, 16),
            "abs_c_over_k": float(ck_bw1.mid()),
            "abs_c_over_k_bracket": arb_bracket_str(ck_bw1, 16),
            "pole_res_ub": float(f_res.upper()),
            "pole_err_ub": float(err_rho.upper()),
            "ghost_s_bracket": arb_bracket_str(s_gh, 18),
            "ghost_sqrt_s_bracket": arb_bracket_str(sq_gh, 18),
            "ghost_sqrt_s_asymp": float(asymp_gh.mid()),
            "ghost_asymp_rel_err": float((abs(asymp_gh - sq_gh) / sq_gh).mid()),
            "subthreshold_circle_winding": round(bw1_sub_w, 6),
        },
        "cm_matched_same_pole": {
            "m_CM": float(m_cm.mid()), "g_CM": float(g_cm.mid()), "gK_CM": float(gK_cm.mid()),
            "alpha": float(alpha_cm.mid()), "beta": float(beta_cm.mid()),
            "alpha_bracket": arb_bracket_str(alpha_cm, 18),
            "beta_bracket": arb_bracket_str(beta_cm, 18),
            "pole_res_ub": cm_pole_res,
            "abs_c_over_k": float(ck_cm.mid()),
            "rel_shift_vs_bw1_pct": float(((ck_cm - ck_bw1) / ck_bw1 * 100).mid()),
            "sheetI_D_0": float(alpha_cm.mid()),
            "sheetI_D_min_subthr": min(cm_s1_vals),
            "sheetI_local_keyhole_R_over_mR2": 20.0,
            "sheetI_local_keyhole_winding": round(w_local, 6),
            "sheetI_global_keyhole_R_over_abs_sL": 2.0,
            "sheetI_global_keyhole_winding": round(w_global, 6),
            "sheetI_far_keyhole_R_over_abs_sL": 100.0,
            "sheetI_far_keyhole_winding": round(w_far, 6),
            "landau_ghost_s_bracket": arb_bracket_str(s_L, 20),
            "landau_ghost_sqrt_neg_s_bracket": arb_bracket_str(sq_neg_sL, 20),
            "landau_ghost_sqrt_neg_s_GeV": float((sq_neg_sL * to_GeV).mid()),
            "landau_ghost_res_ub": landau_res_ub,
            "landau_ghost_asymp_abs_s": float(asymp_abs_sL.mid()),
            "landau_ghost_asymp_ratio": float((abs(s_L) / asymp_abs_sL).mid()),
            "concavity_d2I_cm_positive_on_checked_grid": concavity_ok,
        },
        "gs_matched_same_pole": {
            "m_GS": float(m_gs.mid()), "g_GS": float(g_gs.mid()),
            "alpha_GS": float(alpha_gs.mid()), "beta_GS": float(beta_gs.mid()),
            "abs_c_over_k": float(ck_gs.mid()),
            "rel_shift_vs_bw1_pct": float(((ck_gs - ck_bw1) / ck_bw1 * 100).mid()),
            "sheetI_D_min_subthr": min(gs_s1_vals),
            "gs_minus_cm_at_sL_ub": gs_cm_sL_diff,
            "landau_ghost_sqrt_neg_s_GeV": float((sq_neg_sL * to_GeV).mid()),
        },
    }
    if window is not None:
        win_rows = []
        for sqs in window:
            ss = acb(arb(str(sqs)), arb("1e-50")) ** 2
            ks = (ss / 4 - mpi2).sqrt()
            T_bw = (acb(8) / 3) * g * g * ks * ks / bw1_D(ss, mR, g, mpi2, 1)
            T_cm = ks * ks / (alpha_cm - beta_cm * ss - I_CM_pwave(ss, mpi2, 1))
            T_gs = ks * ks / (alpha_gs - beta_gs * ss - I_GS_pwave(ss, mR, mpi2, 1))
            win_rows.append({
                "sqrt_s": sqs,
                "cm_over_bw1_absT_pct": float((abs(T_cm) / abs(T_bw) - 1).mid() * 100),
                "gs_over_bw1_absT_pct": float((abs(T_gs) / abs(T_bw) - 1).mid() * 100),
                "cm_over_bw1_norm_T_pct": float((abs(T_cm / cr2_cm.sqrt()) / abs(T_bw / cr2.sqrt()) - 1).mid() * 100),
            })
        out["window_comparison"] = win_rows
    return out


def parse_bw2_dat(path):
    vals = {}
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if len(toks) == 2 and toks[0] in ("mR", "g", "r02"):
                vals[toks[0]] = toks[1]
    return vals["mR"], vals["g"], vals["r02"]


def build_theorem2(sources_dir):
    mpi_c13 = arb("0.18295")
    s_cut_p = acb(arb("0.30"), arb("1e-50"))
    s_cut_m = acb(arb("0.30"), arb("-1e-50"))
    Ic_p = I_CM_pwave(s_cut_p, mpi_c13 ** 2, 1)
    Ic_m = I_CM_pwave(s_cut_m, mpi_c13 ** 2, 2)
    k_cp = (s_cut_p / 4 - mpi_c13 ** 2).sqrt()
    rho_cp = (k_cp ** 3) / (16 * arb.pi() * s_cut_p.sqrt())
    cm_im_diff = float(abs(Ic_p.imag - rho_cp.real).upper())
    cm_cont_diff = float(abs(Ic_p - Ic_m).upper())
    assert cm_im_diff < 1e-45 and cm_cont_diff < 1e-45

    conv_c13_GeV = HBARC / A_C13_FM / arb("1000")
    c13_res = analyze_rho_system(
        "C13_2501_BWI", "0.46162254", "5.75554482", "0.18295",
        to_GeV=conv_c13_GeV, window=[0.40, 0.43, 0.46, 0.50, 0.55, 0.59],
    )

    mR2_s, g2_s, r02_s = parse_bw2_dat(os.path.join(sources_dir, "1807.08357/anc/BWII.dat"))
    mR2, g2, r02 = arb(mR2_s), arb(g2_s), arb(r02_s)
    mpi2_c = mpi_c13 * mpi_c13
    z0_2 = acb(mR2 * mR2, -mR2 * (g2 * g2 / (6 * arb.pi())) * ((mR2 * mR2 / 4 - mpi2_c).sqrt() ** 3) / (mR2 * mR2))
    s_rho2, f_res2, _ = newton_analytic_mid(
        lambda s: bw2_D(s, mR2, g2, r02, mpi2_c, 2),
        lambda s: bw2_dD(s, mR2, g2, r02, mpi2_c, 2),
        z0_2,
    )
    k_rho2 = k_sheet_II(s_rho2, mpi2_c)
    kR2 = mR2 * mR2 / 4 - mpi2_c
    num2 = (acb(8) / 3) * g2 * g2 * k_rho2 * k_rho2 * (1 + kR2 * r02) / (1 + k_rho2 * k_rho2 * r02)
    ck_bw2 = abs((-num2 / bw2_dD(s_rho2, mR2, g2, r02, mpi2_c, 2)).sqrt() / k_rho2)
    def bw2_real_I(s):
        kap = (mpi2_c - s / 4).sqrt()
        return mR2 * mR2 - s - (g2 * g2 / (6 * arb.pi())) * (kap ** 3) / s.sqrt() * (1 + kR2 * r02) / (1 - kap * kap * r02)
    s_bar = 4 * (mpi2_c - 1 / r02)
    lo2 = (s_bar + mpi2_c * arb("1e-6")) if s_bar > 0 else mpi2_c * arb("1e-8")
    hi2 = arb("3.99") * mpi2_c
    for _ in range(300):
        mid = (lo2 + hi2) / 2
        if bw2_real_I(mid) < 0:
            lo2 = mid
        else:
            hi2 = mid
    s_gh2 = (lo2 + hi2) / 2
    c13_bw2 = {
        "inputs": {"mR": mR2_s, "g": g2_s, "r02": r02_s, "mpi": "0.18295"},
        "r02": r02_s,
        "sqrt_s_rho": acb_fmt(s_rho2.sqrt(), 16),
        "abs_c_over_k": float(ck_bw2.mid()),
        "pole_res_ub": float(f_res2.upper()),
        "ghost_sqrt_s_bracket": arb_bracket_str(s_gh2.sqrt(), 18),
        "barrier_pole_s_bar": float(s_bar.mid()),
    }

    mpi_ph = arb("139.57039")
    mR_ph = arb("775.26")
    Gam_ph = arb("147.4")
    kR_ph = (mR_ph ** 2 / 4 - mpi_ph ** 2).sqrt()
    g_ph = (6 * arb.pi() * mR_ph ** 2 * Gam_ph / kR_ph ** 3).sqrt()
    phys_res = analyze_rho_system(
        "PHYS_PDG_BWI", "775.26", g_ph.str(25, more=False), "139.57039",
        to_GeV=arb("0.001"), window=[400.0, 600.0, 700.0, 775.0, 850.0, 1000.0],
    )

    c13_gh_mev = float((arb(c13_res["bw1"]["ghost_sqrt_s_bracket"][0]) * HBARC / A_C13_FM).mid())
    c13_bw2_gh_mev = float((arb(c13_bw2["ghost_sqrt_s_bracket"][0]) * HBARC / A_C13_FM).mid())

    return {
        "framing": (
            "rho-specific instance of the known s=0 phase-space singularity problem "
            "(Wilson et al., Phys. Rev. D 92, 094502 (2015), arXiv:1507.02599; "
            "JPAC / Mikhasenko et al., Phys. Rev. D 98, 096021 (2018), arXiv:1810.00016, Appendix A); "
            "not a new universal theorem."
        ),
        "is_new_universal_theorem": False,
        "prior_literature": [
            {
                "arxiv": "1507.02599",
                "citation": "D. J. Wilson, R. A. Briceno, J. J. Dudek, R. G. Edwards, and C. E. Thomas, Phys. Rev. D 92, 094502 (2015)",
                "relevance": "Notes simple phase space I_i(s) = -i rho_i(s) has a kinematic singularity at s=0 and adopts Chew-Mandelstam I(s) to avoid the s=0 pseudothreshold branch point.",
            },
            {
                "arxiv": "1810.00016",
                "citation": "JPAC Collaboration, M. Mikhasenko et al., Phys. Rev. D 98, 096021 (2018)",
                "relevance": "Appendix A attributes the spurious Breit-Wigner pole to the 1/s phase-space singularity and studies twice-subtracted dispersive amplitudes.",
            },
        ],
        "cm_gs_removes_physical_sheet_pole": False,
        "cm_gs_moves_pole_to_deep_euclidean_landau_ghost": True,
        "cm_gs_part2_statement": (
            "Matching once-subtracted Chew-Mandelstam (CM) or twice-subtracted Gounaris-Sakurai (GS) "
            "to the same complex Sheet-II pole yields the identical amplitude D_CM(s) = D_GS(s) = alpha - beta*s - k^2*I_S(s), "
            "which eliminates the s=0 branch point and stays strictly positive on [0, 4*mpi^2) (local keyhole winding = 0 at R = 20*mR^2), "
            "but is real for s < 0, strictly concave on (-inf, 4*mpi^2), and diverges as -(|s|/(128*pi^2))*ln(|s|/mpi^2) -> -inf as s -> -inf, "
            "producing a unique deep Euclidean Sheet-I Landau ghost pole s_L < 0 (global keyhole winding = +1 at R = 2*|s_L| and 100*|s_L|)."
        ),
        "cm_im_check_diff": cm_im_diff,
        "cm_cut_continuity_diff": cm_cont_diff,
        "C13_2501_BWI": c13_res,
        "C13_2501_BWI_ghost_MeV": c13_gh_mev,
        "C13_1807_BWII": c13_bw2,
        "C13_1807_BWII_ghost_MeV": c13_bw2_gh_mev,
        "PHYS_PDG_BWI": phys_res,
    }


def build_theorem3(sources_dir, thm2):
    # 1. arXiv:2501.00903/anc/params.dat audit
    names = []
    pvals = {}
    pcov = {}
    with open(os.path.join(sources_dir, "2501.00903/anc/params.dat")) as f:
        for line in f:
            toks = line.strip().split()
            if len(toks) == 2:
                names.append(toks[0])
                pvals[toks[0]] = float(toks[1])
            elif len(toks) == 3:
                pcov[(toks[0], toks[1])] = float(toks[2])
    Cov = np.array([[pcov[(a, b)] for b in names] for a in names], dtype=float)
    v_vec = np.array([pvals[k] for k in names], dtype=float)
    ax_names = ["A0_a0", "A0_a1", "A1_a0", "A1_a1", "A12_a0", "A12_a1"]
    ax_idx = [names.index(k) for k in ax_names]
    Cov_ax = Cov[np.ix_(ax_idx, ax_idx)]
    evals, _ = np.linalg.eigh(Cov)
    aevals, aevecs = np.linalg.eigh(Cov_ax)
    null_ax = aevecs[:, 0]
    if null_ax[3] > 0:
        null_ax = -null_ax
    norm_null = null_ax / (-null_ax[3])
    alpha_a1 = float(-null_ax[1] / null_ax[3])
    beta_a1 = float(-null_ax[5] / null_ax[3])
    sub1 = Cov_ax[np.ix_([1, 3, 5], [1, 3, 5])]

    amB, amBstar, amB1, amPi, amR = 3.0696, 3.0956, 3.3275, 0.18295, float(pvals["mR"])
    t_plus_A, t0_A = (amBstar + amPi) ** 2, 6.5

    def z_conf(q2, tp, t0):
        a = math.sqrt(tp - q2)
        b = math.sqrt(tp - t0)
        return (a - b) / (a + b)

    def ff_val(prefix, q2, mP, tp, t0):
        return float((pvals[f"{prefix}_a0"] + pvals[f"{prefix}_a1"] * z_conf(q2, tp, t0)) / (1.0 - q2 / (mP * mP)))

    def ff_grad(prefix, q2, mP, tp, t0):
        den = 1.0 - q2 / (mP * mP)
        g = np.zeros(len(names))
        g[names.index(f"{prefix}_a0")] = 1.0 / den
        g[names.index(f"{prefix}_a1")] = z_conf(q2, tp, t0) / den
        return g

    def dff_dq2(prefix, q2, mP, tp, t0):
        zz = z_conf(q2, tp, t0)
        a = math.sqrt(tp - q2)
        b = math.sqrt(tp - t0)
        dz_dq2 = -b / (a * (a + b) ** 2)
        den = 1.0 - q2 / (mP * mP)
        return float((pvals[f"{prefix}_a1"] * dz_dq2) / den + ((pvals[f"{prefix}_a0"] + pvals[f"{prefix}_a1"] * zz) / (den * den)) / (mP * mP))

    z0_A = z_conf(0.0, t_plus_A, t0_A)
    R0_mR = 8.0 * amB * amR / (amB ** 2 - amR ** 2)
    A0_0 = ff_val("A0", 0.0, amB, t_plus_A, t0_A)
    A1_0 = ff_val("A1", 0.0, amB1, t_plus_A, t0_A)
    A12_0 = ff_val("A12", 0.0, amB1, t_plus_A, t0_A)
    diff_0 = A0_0 - R0_mR * A12_0
    grad_0 = ff_grad("A0", 0.0, amB, t_plus_A, t0_A) - R0_mR * ff_grad("A12", 0.0, amB1, t_plus_A, t0_A)
    grad_0[names.index("mR")] = -(8.0 * amB * (amB ** 2 + amR ** 2) / (amB ** 2 - amR ** 2) ** 2) * A12_0
    sig_0 = float(np.sqrt(grad_0 @ Cov @ grad_0))
    zscore_0 = diff_0 / sig_0

    sm = (amB - amR) ** 2
    z_sm = z_conf(sm, t_plus_A, t0_A)
    A1_sm = ff_val("A1", sm, amB1, t_plus_A, t0_A)
    A12_sm = ff_val("A12", sm, amB1, t_plus_A, t0_A)
    diff_sm = A12_sm - A1_sm / R0_mR
    grad_sm = ff_grad("A12", sm, amB1, t_plus_A, t0_A) - ff_grad("A1", sm, amB1, t_plus_A, t0_A) / R0_mR
    grad_sm[names.index("mR")] = (
        (dff_dq2("A12", sm, amB1, t_plus_A, t0_A) - dff_dq2("A1", sm, amB1, t_plus_A, t0_A) / R0_mR) * (-2 * (amB - amR))
        + ((amB ** 2 + amR ** 2) / (8 * amB * amR ** 2)) * A1_sm
    )
    sig_sm = float(np.sqrt(grad_sm @ Cov @ grad_sm))
    zscore_sm = diff_sm / sig_sm

    c13_bw1 = thm2["C13_2501_BWI"]["bw1"]
    sq_rho_c13 = acb(arb(c13_bw1["sqrt_s_rho"][0]), arb(c13_bw1["sqrt_s_rho"][1]))
    R0_c = 8 * arb(repr(amB)) * sq_rho_c13 / (arb(repr(amB)) ** 2 - sq_rho_c13 ** 2)
    A0_R_pole_viol = arb(repr(A0_0)) - R0_c * arb(repr(A12_0))
    R0_lo = 8.0 * amB * 0.40 / (amB ** 2 - 0.40 ** 2)
    R0_hi = 8.0 * amB * 0.59 / (amB ** 2 - 0.59 ** 2)

    # 2. arXiv:2611.21112/anc/fit_results.h5 84-model audit
    mpi_phys_fm = arb("139.57039") / HBARC
    meta_phys_fm = arb("688.5") / HBARC
    mu_fm = arb("1000.0") / HBARC
    mpi_c13_fm = arb("316.6") / HBARC
    meta_c13_fm = arb("671.8") / HBARC

    def r_terms(mpi_fm, meta_fm):
        l_p = (mpi_phys_fm ** 2 / mu_fm ** 2).log()
        l_m = (mpi_fm ** 2 / mu_fm ** 2).log()
        return {
            "2": (mpi_fm ** 2 - mpi_phys_fm ** 2) / mpi_phys_fm ** 2,
            "3": (mpi_fm ** 3 - mpi_phys_fm ** 3) / mpi_phys_fm ** 3,
            "2log": (mpi_fm ** 2 / mpi_phys_fm ** 2) * l_m - l_p,
            "4log": (mpi_fm ** 4 / mpi_phys_fm ** 4) * l_m - l_p,
            "eta": (meta_fm ** 2 - meta_phys_fm ** 2) / meta_phys_fm ** 2,
        }

    def eval_kmat_params(labels, params, mpi_fm, meta_fm):
        rt = r_terms(mpi_fm, meta_fm)
        gK2 = arb(0)
        mR = arb(0)
        for lb, pv in zip(labels, params):
            if lb == "g_rho,phys":
                gK2 += arb(repr(float(pv))) ** 2
            elif lb.startswith("c_g,"):
                gK2 += arb(repr(float(pv))) * rt[lb.split(",")[1]]
            elif lb == "m_rho,phys":
                mR += arb(repr(float(pv)))
            elif lb.startswith("c_mrho,"):
                mR += arb(repr(float(pv))) * rt[lb.split(",")[1]]
        return mR, gK2.sqrt()

    def kmat_solve_pole_ghost_landau(mR, gK, mpi):
        g_eq = gK * (arb(3) / 8).sqrt()
        mpi2 = mpi * mpi
        z0 = acb(mR * mR, -mR * (gK * gK / (16 * arb.pi())) * ((mR * mR / 4 - mpi2).sqrt() ** 3) / (mR * mR))
        s_rho, f_res, _ = newton_analytic_mid(
            lambda s: bw1_D(s, mR, g_eq, mpi2, 2),
            lambda s: bw1_dD(s, mR, g_eq, mpi2, 2),
            z0, tol=1e-48, maxit=40,
        )
        sq_rho = s_rho.sqrt()
        k_rho = k_sheet_II(s_rho, mpi2)
        ck = abs((-gK * gK * k_rho * k_rho / bw1_dD(s_rho, mR, g_eq, mpi2, 2)).sqrt() / k_rho)

        def dI(s):
            return mR * mR - s - (gK * gK / (16 * arb.pi())) * ((mpi2 - s / 4).sqrt() ** 3) / s.sqrt()

        lo, hi = mpi2 * arb("1e-30"), arb("3.999999") * mpi2
        sq_gh = None
        if mR > 2 * mpi and gK != 0 and dI(lo) < 0 and dI(hi) > 0:
            for _ in range(200):
                mid = (lo + hi) / 2
                if dI(mid) < 0:
                    lo = mid
                else:
                    hi = mid
            sq_gh = ((lo + hi) / 2).sqrt()

        # Matched CM Landau ghost pole
        Ip = I_CM_pwave(s_rho, mpi2, sheet=2)
        beta_cm = -Ip.imag / s_rho.imag
        alpha_cm = beta_cm * s_rho.real + Ip.real
        s_L, _, _ = find_landau_ghost(alpha_cm, beta_cm, mpi2)
        sq_neg_sL = (-s_L).sqrt()
        return sq_rho, ck, sq_gh, sq_neg_sL, float(alpha_cm.mid()), float(f_res.upper())

    ctx.dps = 60
    m84_records = []
    s_aics = []
    with h5py.File(os.path.join(sources_dir, "2611.21112/anc/fit_results.h5"), "r") as hf:
        for key in sorted(hf.keys()):
            g = hf[key]
            labels = [x.decode() if isinstance(x, bytes) else str(x) for x in g["parameter_labels"][:]]
            params = g["parameters"][:]
            chi2 = float(g["chi2"][()])
            dof = float(g["dof"][()])
            mR_p, gK_p = eval_kmat_params(labels, params, mpi_phys_fm, meta_phys_fm)
            sq_p, ck_p, gh_p, sL_p, alp_p, res_p = kmat_solve_pole_ghost_landau(mR_p, gK_p, mpi_phys_fm)
            mR_c, gK_c = eval_kmat_params(labels, params, mpi_c13_fm, meta_c13_fm)
            sq_c, ck_c, gh_c, sL_c, alp_c, res_c = kmat_solve_pole_ghost_landau(mR_c, gK_c, mpi_c13_fm)
            s_aic = chi2 - 2.0 * dof
            s_aics.append(s_aic)
            m84_records.append({
                "model": key,
                "chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof, "s_aic": s_aic,
                "mR_phys_MeV": float((mR_p * HBARC).mid()), "gK_phys": float(gK_p.mid()),
                "mR_C13_MeV": float((mR_c * HBARC).mid()), "gK_C13": float(gK_c.mid()),
                "re_pole_phys_MeV": float((sq_p.real * HBARC).mid()),
                "im_pole_phys_MeV": float((sq_p.imag * HBARC).mid()),
                "gh_phys_MeV": float((gh_p * HBARC).mid()) if gh_p is not None else None,
                "cm_alpha_phys_pos": alp_p > 0,
                "cm_landau_phys_GeV": float((sL_p * HBARC / 1000).mid()),
                "ck_phys": float(ck_p.mid()),
                "re_pole_C13_MeV": float((sq_c.real * HBARC).mid()),
                "im_pole_C13_MeV": float((sq_c.imag * HBARC).mid()),
                "gh_C13_MeV": float((gh_c * HBARC).mid()) if gh_c is not None else None,
                "cm_alpha_C13_pos": alp_c > 0,
                "cm_landau_C13_GeV": float((sL_c * HBARC / 1000).mid()),
                "ck_C13": float(ck_c.mid()),
                "ratio_phys_over_C13": float((ck_p / ck_c).mid()),
                "max_res_ub": max(res_p, res_c),
            })
    ctx.dps = 100
    s_min = min(s_aics)
    ws = np.array([math.exp(-0.5 * (x - s_min)) for x in s_aics])
    ws /= ws.sum()
    for rec, w in zip(m84_records, ws):
        rec["aic_weight"] = float(w)

    def wms(vals, w):
        v = np.array(vals)
        mu = float(np.sum(w * v))
        return mu, float(np.sqrt(np.sum(w * (v - mu) ** 2)))

    re_p_mu, re_p_sd = wms([r["re_pole_phys_MeV"] for r in m84_records], ws)
    im_p_mu, im_p_sd = wms([r["im_pole_phys_MeV"] for r in m84_records], ws)
    gh_p_mu, gh_p_sd = wms([r["gh_phys_MeV"] for r in m84_records], ws)
    gh_c_mu, gh_c_sd = wms([r["gh_C13_MeV"] for r in m84_records], ws)
    rat_mu, rat_sd = wms([r["ratio_phys_over_C13"] for r in m84_records], ws)
    n_gh_p = sum(1 for r in m84_records if r["gh_phys_MeV"] is not None)
    n_gh_c = sum(1 for r in m84_records if r["gh_C13_MeV"] is not None)
    n_lan_p = sum(1 for r in m84_records if r["cm_alpha_phys_pos"] and r["cm_landau_phys_GeV"] > 0)
    n_lan_c = sum(1 for r in m84_records if r["cm_alpha_C13_pos"] and r["cm_landau_C13_GeV"] > 0)
    lan_p_vals = [r["cm_landau_phys_GeV"] for r in m84_records]
    lan_c_vals = [r["cm_landau_C13_GeV"] for r in m84_records]

    # Full 100-dps CM/GS/Landau analysis for da2_p1 benchmark
    with h5py.File(os.path.join(sources_dir, "2611.21112/anc/fit_results.h5"), "r") as hf:
        gg = hf["da2_p1"]
        lbs = [x.decode() if isinstance(x, bytes) else str(x) for x in gg["parameter_labels"][:]]
        prs = gg["parameters"][:]
    mR_dp, gK_dp = eval_kmat_params(lbs, prs, mpi_phys_fm, meta_phys_fm)
    mR_dc, gK_dc = eval_kmat_params(lbs, prs, mpi_c13_fm, meta_c13_fm)
    da2_p_sys = analyze_rho_system(
        "da2_p1_phys", (mR_dp * HBARC).str(20, more=False),
        (gK_dp * (arb(3) / 8).sqrt()).str(20, more=False), "139.57039", to_GeV=arb("0.001"),
    )
    da2_c_sys = analyze_rho_system(
        "da2_p1_C13", (mR_dc * HBARC).str(20, more=False),
        (gK_dc * (arb(3) / 8).sqrt()).str(20, more=False), "316.6", to_GeV=arb("0.001"),
    )
    R_kmat_da2 = da2_p_sys["bw1"]["abs_c_over_k"] / da2_c_sys["bw1"]["abs_c_over_k"]
    R_cm_da2 = da2_p_sys["cm_matched_same_pole"]["abs_c_over_k"] / da2_c_sys["cm_matched_same_pole"]["abs_c_over_k"]

    # 3. Verify 7 verbatim upstream typos directly in sources_dir
    upstream_typos = [
        {"source": "arXiv:2501.00903", "file": "main.tex", "line": 147, "verbatim": "This corresponds to the hiqh-$q^2$ and low-$s$ region", "note": "'hiqh' typo for 'high'"},
        {"source": "arXiv:2502.07333", "file": "Bl4andVub.tex", "line": 349, "verbatim": "particularly in bin \"8,\"", "note": "Table 1 defines only bins 1 through 7"},
        {"source": "arXiv:2502.07333", "file": "Bl4andVub.tex", "line": 360, "verbatim": "experimental data and LCSRs prameters,", "note": "'prameters' typo for 'parameters'"},
        {"source": "arXiv:2502.07333", "file": "Bl4andVub.tex", "line": 377, "verbatim": "the $B_{l4}$ decay $B^0 \\to \\pi^+\\pi^- l^+ \\nu_l$,", "note": "Charge non-conservation (should be B^+ -> pi^+ pi^- l^+ nu_l, cf. lines 97 and 312)"},
        {"source": "arXiv:2502.07333", "file": "Bl4andVub.tex", "line": 380, "verbatim": "is in consistent with that obtained from the golden channel", "note": "'in consistent' (meaning 'consistent', cf. line 358)"},
        {"source": "arXiv:2212.08833", "file": "lat22_leskovec.tex", "line": 225, "verbatim": "\\frac{1}{1-\\frac{q^2}{m_{B^{\\star}}}}", "note": "Missing exponent ^2 on m_{B^*} (dimensionally inconsistent)"},
        {"source": "arXiv:2611.21112", "file": "anc/", "line": 0, "verbatim": "suplemental_material.pdf", "note": "'suplemental' typo for 'supplemental' in ancillary filename"},
    ]
    for tp in upstream_typos:
        rel_dir = tp["source"].split(":")[1]
        if tp["line"] > 0:
            fp = os.path.join(sources_dir, rel_dir, tp["file"])
            lines = open(fp, encoding="utf-8", errors="replace").read().splitlines()
            assert tp["verbatim"] in lines[tp["line"] - 1], f"Typo not found at {fp}:{tp['line']}"
        else:
            fp = os.path.join(sources_dir, rel_dir, tp["file"], tp["verbatim"])
            assert os.path.exists(fp), f"Missing ancillary file {fp}"

    return {
        "external_inputs_sha256": dict(EXPECTED_SOURCES_SHA256),
        "external_inputs_license_note": (
            "Upstream arXiv ancillary files (params.dat, BWII.dat, fit_results.h5) carry "
            "http://arxiv.org/licenses/nonexclusive-distrib/1.0/ and are not redistributed raw. "
            "Published numerical parameter values/covariance matrix (10-vector + 10x10 matrix from "
            "arXiv:2501.00903/anc/params.dat) and derived (mR, gK, chi2, dof) summaries from "
            "arXiv:2611.21112/anc/fit_results.h5 are included below so verify.py recomputes all "
            "algebra, poles, ghosts, Landau poles, and AIC averages offline; pass --sources-dir "
            "to verify raw SHA-256 and re-parse the upstream files directly."
        ),
        "params_dat_2501": {
            "names": names,
            "published_param_values": [float(x) for x in v_vec],
            "published_cov_10x10": [[float(x) for x in row] for row in Cov],
            "cov_sym_max_diff": float(np.max(np.abs(Cov - Cov.T))),
            "cov_10x10_evals": [float(x) for x in evals],
            "axial_6x6_evals": [float(x) for x in aevals],
            "axial_null_evec": {k: float(v) for k, v in zip(ax_names, null_ax)},
            "axial_null_norm_A1a1_neg1": {k: float(v) for k, v in zip(ax_names, norm_null)},
            "axial_null_dot_params": float(null_ax @ v_vec[ax_idx]),
            "a1_only_submatrix_evals": [float(x) for x in np.linalg.eigvalsh(sub1)],
            "a1_only_relation": {"alpha_A0a1": alpha_a1, "beta_A12a1": beta_a1},
            "c13_inputs_supp_table1": {
                "amB": amB, "amBstar": amBstar, "amB1": amB1, "amPi": amPi,
                "amR": amR, "a2t0_A": t0_A, "z0_A": z0_A, "z_sminus": z_sm,
            },
            "q2_0_constraint": {
                "R0_mR": R0_mR, "A0_0": A0_0, "A1_0": A1_0, "A12_0": A12_0,
                "diff": diff_0, "sigma": sig_0, "z_score": zscore_0,
            },
            "q2_sminus_endpoint": {
                "a2_sminus": sm, "A1_sminus": A1_sm, "A12_sminus": A12_sm,
                "diff": diff_sm, "sigma": sig_sm, "z_score": zscore_sm,
            },
            "s_indep_obstruction": {
                "R0_at_0p40": R0_lo, "R0_at_mR": R0_mR, "R0_at_0p59": R0_hi,
                "swing_pct": (R0_hi / R0_lo - 1.0) * 100.0,
                "R0_at_complex_s_rho": acb_fmt(R0_c, 12),
                "A0_0_minus_R0_srho_A12_0": acb_fmt(A0_R_pole_viol, 12),
            },
            "cross_check_issue_8037": "Independently confirms #8037's A0(0)=R0*A12(0) violation (2.43 sigma) and null eigenvector in params.dat.",
        },
        "fit_results_2611_84models": {
            "n_models": len(m84_records),
            "n_ghost_phys": n_gh_p, "n_ghost_C13": n_gh_c,
            "n_landau_phys": n_lan_p, "n_landau_C13": n_lan_c,
            "landau_phys_GeV_min": min(lan_p_vals), "landau_phys_GeV_max": max(lan_p_vals),
            "landau_C13_GeV_min": min(lan_c_vals), "landau_C13_GeV_max": max(lan_c_vals),
            "aic_re_pole_phys_MeV": re_p_mu, "aic_re_pole_phys_spread_MeV": re_p_sd,
            "aic_im_pole_phys_MeV": im_p_mu, "aic_im_pole_phys_spread_MeV": im_p_sd,
            "aic_ghost_phys_MeV": gh_p_mu, "aic_ghost_phys_spread_MeV": gh_p_sd,
            "aic_ghost_C13_MeV": gh_c_mu, "aic_ghost_C13_spread_MeV": gh_c_sd,
            "aic_ck_ratio_phys_over_C13": rat_mu, "aic_ck_ratio_spread": rat_sd,
            "da2p1_phys_cm_shift_pct": da2_p_sys["cm_matched_same_pole"]["rel_shift_vs_bw1_pct"],
            "da2p1_C13_cm_shift_pct": da2_c_sys["cm_matched_same_pole"]["rel_shift_vs_bw1_pct"],
            "da2p1_phys_landau_GeV": da2_p_sys["cm_matched_same_pole"]["landau_ghost_sqrt_neg_s_GeV"],
            "da2p1_C13_landau_GeV": da2_c_sys["cm_matched_same_pole"]["landau_ghost_sqrt_neg_s_GeV"],
            "da2p1_R_kmat": R_kmat_da2, "da2p1_R_CM": R_cm_da2,
            "da2p1_R_shift_pct": (R_cm_da2 / R_kmat_da2 - 1.0) * 100.0,
            "models": m84_records,
        },
        "upstream_typos": upstream_typos,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources-dir", required=True, help="Directory holding unpacked arXiv sources")
    ap.add_argument("--repo-dir", default=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    args = ap.parse_args()

    for rel, exp_sha in EXPECTED_SOURCES_SHA256.items():
        fp = os.path.join(args.sources_dir, rel)
        if not os.path.isfile(fp):
            raise FileNotFoundError(f"Missing external input: {fp}")
        got = sha256_file(fp)
        if got != exp_sha:
            raise ValueError(f"SHA-256 mismatch for {rel}: got {got}, expected {exp_sha}")
    print(f"OK verified {len(EXPECTED_SOURCES_SHA256)} external source SHA-256 digests")

    data_dir = os.path.join(args.repo_dir, "data")
    os.makedirs(data_dir, exist_ok=True)

    print("1/4 Building archive_audit.json (full 48,000-row replay + bipartite matching)...")
    audit, extreme_models = build_archive_audit(args.repo_dir)
    with open(os.path.join(data_dir, "archive_audit.json"), "w") as f:
        json.dump(audit, f, indent=2)

    print("2/4 Building theorem1_uniformization.json (7 models at 100 dps + cubic + trajectory)...")
    thm1 = build_theorem1(args.repo_dir, extreme_models)
    with open(os.path.join(data_dir, "theorem1_uniformization.json"), "w") as f:
        json.dump(thm1, f, indent=2)

    print("3/4 Building theorem2_rho_ghost_and_cm.json (100 dps + Landau ghosts + windings)...")
    thm2 = build_theorem2(args.sources_dir)
    with open(os.path.join(data_dir, "theorem2_rho_ghost_and_cm.json"), "w") as f:
        json.dump(thm2, f, indent=2)

    print("4/4 Building theorem3_2501_2611_audit.json (2501 + 2611 84-model + typos)...")
    thm3 = build_theorem3(args.sources_dir, thm2)
    with open(os.path.join(data_dir, "theorem3_2501_2611_audit.json"), "w") as f:
        json.dump(thm3, f, indent=2)

    c13_cm = thm2["C13_2501_BWI"]["cm_matched_same_pole"]
    pdg_cm = thm2["PHYS_PDG_BWI"]["cm_matched_same_pole"]
    sf_sum = audit["solve_fixed_summary"]
    st100 = audit["sheet_exact_totals_100dps"]
    p25 = thm3["params_dat_2501"]
    f84 = thm3["fit_results_2611_84models"]

    summary = {
        "problem": "PC-009997",
        "claim_type": "partial_result",
        "archived_rows": 48000,
        "exact_poles": 576000,
        "arch_unique_poles_found": audit["arch_unique_exact_poles_found"],
        "arch_dup_same_z": audit["arch_duplicate_same_z_roots"],
        "missed_in_r4": audit["missed_in_r4"],
        "missed_ge_r4": audit["missed_ge_r4"],
        "rows_miss_in_r4": audit["rows_miss_in_r4"],
        "arch_sheet_wrong": audit["arch_sheet_wrong"],
        "arch_sheet_right": audit["arch_sheet_right"],
        "sheet_I_bound": st100["I_bound"],
        "sheet_I_complex": st100["I_complex"],
        "rows_with_I_complex": sf_sum["rows_with_I_complex"],
        "max_abs_z": f"{thm1['worst_abs_z_exact']:.6f}",
        "sf_max_rel_det_res": f"{sf_sum['max_rel_det_res']:.3e}",
        "sf_max_rel_br_res": f"{sf_sum['max_rel_branch_res']:.3e}",
        "thm2_is_new_universal_theorem": False,
        "thm2_cm_removes_sheetI_pole": False,
        "c13_bw1_ghost_a_sqrts": f"{float(arb(thm2['C13_2501_BWI']['bw1']['ghost_sqrt_s_bracket'][0]).mid()):.8f}",
        "c13_bw1_ghost_MeV": f"{thm2['C13_2501_BWI_ghost_MeV']:.2f}",
        "c13_bw2_ghost_MeV": f"{thm2['C13_1807_BWII_ghost_MeV']:.2f}",
        "phys_pdg_ghost_MeV": f"{float(arb(thm2['PHYS_PDG_BWI']['bw1']['ghost_sqrt_s_bracket'][0]).mid()):.6f}",
        "c13_cm_ck_shift_pct": f"{c13_cm['rel_shift_vs_bw1_pct']:.4f}",
        "phys_cm_ck_shift_pct": f"{pdg_cm['rel_shift_vs_bw1_pct']:.4f}",
        "c13_cm_landau_a2s": f"{float(arb(c13_cm['landau_ghost_s_bracket'][0]).mid()):.2f}",
        "c13_cm_landau_GeV": f"{c13_cm['landau_ghost_sqrt_neg_s_GeV']:.3f}",
        "phys_cm_landau_GeV": f"{pdg_cm['landau_ghost_sqrt_neg_s_GeV']:.3f}",
        "p2501_q2_0_zscore": f"{p25['q2_0_constraint']['z_score']:.4f}",
        "p2501_q2_sminus_zscore": f"{p25['q2_sminus_endpoint']['z_score']:.4f}",
        "p2501_R0_swing_pct": f"{p25['s_indep_obstruction']['swing_pct']:.2f}",
        "p2611_84_ghost_phys": f"{f84['n_ghost_phys']}/84",
        "p2611_84_ghost_C13": f"{f84['n_ghost_C13']}/84",
        "p2611_84_landau_phys": f"{f84['n_landau_phys']}/84",
        "p2611_84_landau_C13": f"{f84['n_landau_C13']}/84",
        "p2611_84_ghost_phys_MeV": f"{f84['aic_ghost_phys_MeV']:.3f}",
        "p2611_84_ghost_C13_MeV": f"{f84['aic_ghost_C13_MeV']:.3f}",
        "p2611_aic_ck_ratio": f"{f84['aic_ck_ratio_phys_over_C13']:.4f}",
        "upstream_typos": len(thm3["upstream_typos"]),
    }
    with open(os.path.join(args.repo_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("REPRODUCE_ALL_DONE:", json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
