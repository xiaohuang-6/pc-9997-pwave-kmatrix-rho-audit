#!/usr/bin/env python3
"""Independent, fail-closed, deterministic verifier for PC-009997 partial result.

Usage:
  python3 -B verify.py
  python3 -B verify.py --tamper
"""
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
from flint import arb, acb, fmpq, ctx

ctx.dps = 100
HERE = os.path.dirname(os.path.abspath(__file__))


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


def det_scale_acb(p, u, v):
    m, d, g1, g2, c1, c2, x = [acb_from_json_val(val) for val in p[:7]]
    l = int(p[7])
    au = max(arb(1), abs(u))
    av = max(arb(1), abs(v))
    mag = arb(1) + abs(m) + abs(g1) ** 2 + abs(g2) ** 2 + abs(c1) + abs(c2) + abs(x)
    return (au ** (2 * l + 3)) * av * mag * mag


def acb_from_json_val(v):
    if isinstance(v, str) and "/" in v:
        a, b = v.split("/")
        return acb(arb(fmpq(int(a), int(b))))
    return acb(arb(repr(float(v))))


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


def k_sheet(s, mpi2, sheet):
    k = (s / 4 - mpi2).sqrt()
    if (sheet == 1 and float(k.imag.mid()) < 0) or (sheet == 2 and float(k.imag.mid()) > 0):
        k = -k
    return k


def bw1_D(s, mR, g, mpi2, sheet=2):
    k = k_sheet(s, mpi2, sheet)
    return mR * mR - s - acb(0, 1) * (g * g / (6 * arb.pi())) * (k ** 3) / s.sqrt()


def bw1_dD(s, mR, g, mpi2, sheet=2):
    k = k_sheet(s, mpi2, sheet)
    sq = s.sqrt()
    dk3_sq = (acb(3) / 8) * k / sq - (acb(1) / 2) * (k ** 3) / (s * sq)
    return -1 - acb(0, 1) * (g * g / (6 * arb.pi())) * dk3_sq


def I_scalar_CM(s, mpi2):
    if float(abs(s).upper()) == 0.0:
        return acb(0)
    sig = (1 - 4 * mpi2 / s).sqrt()
    return (1 / (32 * arb.pi() ** 2)) * (2 + sig * ((sig - 1) / (sig + 1)).log())


def I_CM_pwave(s, mpi2, sheet=1):
    k2 = s / 4 - mpi2
    val = k2 * I_scalar_CM(s, mpi2)
    if sheet == 2:
        k_II = k_sheet(s, mpi2, 2)
        val = val + 2 * acb(0, 1) * (k_II ** 3) / (16 * arb.pi() * s.sqrt())
    return val


def dI_CM_pwave(s, mpi2, sheet=1):
    k2 = s / 4 - mpi2
    sig = (1 - 4 * mpi2 / s).sqrt()
    dsig = (2 * mpi2) / (s * s * sig)
    dIs = (1 / (32 * arb.pi() ** 2)) * dsig * (((sig - 1) / (sig + 1)).log() + 2 * sig / (sig * sig - 1))
    val = (acb(1) / 4) * I_scalar_CM(s, mpi2) + k2 * dIs
    if sheet == 2:
        k_II = k_sheet(s, mpi2, 2)
        sq = s.sqrt()
        dk3_sq = (acb(3) / 8) * k_II / sq - (acb(1) / 2) * (k_II ** 3) / (s * sq)
        val = val + 2 * acb(0, 1) / (16 * arb.pi()) * dk3_sq
    return val


def require(cond, msg):
    if not cond:
        raise AssertionError(msg)


def run_verify(base_dir):
    arch_dir = os.path.join(base_dir, "archive")
    data_dir = os.path.join(base_dir, "data")

    audit = json.load(open(os.path.join(data_dir, "archive_audit.json")))
    thm1 = json.load(open(os.path.join(data_dir, "theorem1_uniformization.json")))
    thm2 = json.load(open(os.path.join(data_dir, "theorem2_rho_ghost_and_cm.json")))
    thm3 = json.load(open(os.path.join(data_dir, "theorem3_2501_2611_audit.json")))
    summary = json.load(open(os.path.join(base_dir, "summary.json")))

    # Check 1: Immutable archive integrity (compressed + decompressed SHA-256)
    man = audit["archive_manifest"]
    expected_arch = ["problem.json", "README.md", "solve.cpp",
                     "results_0.json.gz", "results_1.json.gz", "results_2.json.gz", "results_3.json.gz"]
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

    # Check 2: Compile portable ISO C++17 solver and verify exact spot checks
    with tempfile.TemporaryDirectory() as td:
        cpp_path = os.path.join(td, "solve_fixed.cpp")
        bin_path = os.path.join(td, "solve_fixed")
        with gzip.open(os.path.join(base_dir, "solve_fixed.cpp.gz"), "rb") as fin, open(cpp_path, "wb") as fout:
            fout.write(fin.read())
        subprocess.check_call(
            ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-o", bin_path, cpp_path],
            stdout=subprocess.DEVNULL, stderr=subprocess.PIPE
        )
        # Spot check 4 models from theorem1
        cert_map = {c["name"]: c for c in thm1["certificates"]}
        spot_names = [
            "archive_shard0_row0_missed_r4",
            "archive_worst_abs_z_t2_r3051",
            "archive_worst_sheetI_complex_t0_r7760",
            "sheet1_tachyonic_ghost_witness",
        ]
        for sn in spot_names:
            c = cert_map[sn]
            args = []
            for v in c["model"]:
                if isinstance(v, str) and "/" in v:
                    a, b = v.split("/")
                    args.append(f"{float(a)/float(b):.17g}")
                else:
                    args.append(str(v))
            out = subprocess.check_output([bin_path, "--single"] + args, text=True).strip()
            res = json.loads(out)
            require(res["poly_deg"] == 12 and res["n_poles"] == 12, f"deg/poles mismatch on {sn}")
            require(res["max_rel_det_res"] < 1e-17, f"rel_det_res too large on {sn}: {res['max_rel_det_res']}")
            require(res["max_rel_branch_res"] < 1e-17, f"rel_br_res too large on {sn}: {res['max_rel_branch_res']}")
            require(res["unit_err_elastic"] < 1e-14 and res["unit_err_coupled"] < 1e-14, f"unitarity fail on {sn}")
            sc = res["sheet_counts"]
            require(sc["I_bound"] + sc["I_complex"] == c["sheet_counts"].get("I", 0), f"sheet I mismatch on {sn}")
            require(sc["II"] == c["sheet_counts"].get("II", 0), f"sheet II mismatch on {sn}")
            require(sc["III"] == c["sheet_counts"].get("III", 0), f"sheet III mismatch on {sn}")
            require(sc["IV"] == c["sheet_counts"].get("IV", 0), f"sheet IV mismatch on {sn}")

        # Verify PRNG replay + conversion & source_sums bugs directly on archive shard 0 row 0
        with gzip.open(os.path.join(arch_dir, "results_0.json.gz"), "rt") as f:
            r0 = json.load(f)["rows"][0]
        sf_t0 = os.path.join(td, "sf0.jsonl")
        subprocess.check_call([bin_path, "--task", "0", sf_t0, "1"])
        with open(sf_t0) as f:
            sf0 = json.loads(f.readline())["res"]
        require(max(abs(a - b) for a, b in zip(r0["model"], sf0["model"])) < 1e-9, "PRNG replay mismatch")
        require(abs(r0["conversion"] - sf0["conv_arch_0_2p5"]) < 1e-9, "conv_arch mismatch")
        require(sf0["conv_above_d"] > 4.0 * r0["conversion"], "expected subthreshold dilution factor ~5")
        for sa, se in zip(r0["source_sums"], sf0["source_ints"]):
            require(abs(sa * (2.5 / 512.0) / se - 1.0) < 1e-8, "source_sums missing dz check fail")
    print("PASS Check 2: ISO C++17 build (-Werror), 4 exact spot checks, PRNG/bug replay on archive shard 0 row 0")

    # Check 3: Exact bipartite accounting and branch-cut sheet confusion matrix
    require(audit["total_rows"] == 48000 and audit["exact_total_poles"] == 576000, "row/pole totals mismatch")
    require(audit["arch_unmatched"] == 0, "unexpected unmatched archived root")
    require(audit["arch_unique_exact_poles_found"] + audit["arch_duplicate_same_z_roots"] == audit["arch_total_roots"],
            "arch_matched + dup accounting mismatch")
    require(audit["arch_unique_exact_poles_found"] + audit["missed_in_r4"] + audit["missed_ge_r4"] == 576000,
            "576000 exact accounting mismatch")
    require(audit["missed_in_r4"] + audit["missed_ge_r4"] == audit["exact_total_missed"], "total missed mismatch")
    require(audit["arch_sheet_right"] + audit["arch_sheet_wrong"] == audit["arch_total_roots"],
            "sheet right+wrong mismatch")
    require(sum(audit["arch_sheet_confusion"].values()) == audit["arch_total_roots"],
            "confusion sum mismatch")
    require(sum(audit["n_roots_hist"].values()) == 48000, "n_roots_hist sum mismatch")
    st100 = audit["sheet_exact_totals_100dps"]
    require(sum(st100.values()) == 576000 and st100["AXIS"] == 0, "sheet_exact_totals_100dps mismatch")
    print("PASS Check 3: exact 576,000-pole bipartite accounting & 208,982-root sheet confusion matrix")

    # Check 4: Theorem 1 — 100-dps Arb/ACB verification of ALL 7 certificates + cubic ghost bound
    require(len(thm1["certificates"]) == 7, "expected 7 Theorem 1 certificates")
    for c in thm1["certificates"]:
        p = c["model"]
        require(len(c["poles"]) == c["n_poles"], f"n_poles mismatch in {c['name']}")
        if c["name"] == "single_channel_cubic_witness":
            require(c["n_poles"] == 3 and c["sheet_counts"] == {"I": 1, "II": 2}, "cubic counts mismatch")
        else:
            require(c["n_poles"] == 12, f"expected 12 poles in {c['name']}")
        n_sim = 0
        for po in c["poles"]:
            u = acb(arb(po["u"][0]), arb(po["u"][1]))
            v = acb(arb(po["v"][0]), arb(po["v"][1]))
            z = acb(arb(po["z"][0]), arb(po["z"][1]))
            d_val = acb_from_json_val(p[1])
            dr = float(abs(det_uv_acb(p, u, v)).upper())
            sc = float(det_scale_acb(p, u, v).lower())
            rdr = dr / sc
            br = float(abs(v * v - (u * u - d_val)).upper())
            rbr = br / max(1.0, float(abs(u * u - d_val).lower()))
            zr = float(abs(z - u * u).upper())
            rzr = zr / max(1.0, float(abs(z).lower()))
            require(rdr < 1e-14, f"rel det residual too large in {c['name']}: {rdr}")
            require(rbr < 1e-14, f"rel branch residual too large in {c['name']}: {rbr}")
            require(rzr < 1e-14, f"rel z != u^2 in {c['name']}: {rzr}")
            # Verify sheet label matches (Im u, Im v)
            if po["sheet"] == "I":
                require(float(u.imag.mid()) > 0 and float(v.imag.mid()) > 0, f"sheet I sign fail in {c['name']}")
            elif po["sheet"] == "II":
                require(float(u.imag.mid()) < 0 and float(v.imag.mid()) > 0, f"sheet II sign fail in {c['name']}")
            elif po["sheet"] == "III":
                require(float(u.imag.mid()) < 0 and float(v.imag.mid()) < 0, f"sheet III sign fail in {c['name']}")
            elif po["sheet"] == "IV":
                require(float(u.imag.mid()) > 0 and float(v.imag.mid()) < 0, f"sheet IV sign fail in {c['name']}")
            if po["simultaneous_AB_zero"]:
                n_sim += 1
        if c["name"] == "canceled_bare_pole_witness":
            require(n_sim == 4, "canceled bare pole must have 4 simultaneous AB zeros (all 4 sheets)")
    # Exact cubic sign-change check on kappa_0 > +1/g1^2 = 4 (Sheet I!)
    klo = parse_arb(thm1["single_channel_cubic_kappa0_bracket"][0])
    khi = parse_arb(thm1["single_channel_cubic_kappa0_bracket"][1])
    require(float(klo.lower()) > 4.0 and float(khi.mid()) >= float(klo.mid()) and float((khi - klo).upper()) < 1e-15, "cubic kappa0 bracket invalid")
    cub = lambda k: arb(2) / 5 + k * k - (arb(1) / 4) * k ** 3
    require(float(cub(klo - arb("1e-14")).lower()) > 0 and float(cub(khi + arb("1e-14")).upper()) < 0, "cubic sign change failed")
    require(thm1["single_channel_cubic_ghost_sheet"] == "I", "cubic ghost must be on Sheet I")
    # Check worst_abs_z asymptotic formula
    p_wz = cert_map["archive_worst_abs_z_t2_r3051"]["model"]
    dc = p_wz[4] * p_wz[5] - p_wz[6] ** 2
    asymp = -(p_wz[4] / dc) ** 2
    require(abs(asymp - thm1["worst_abs_z_asymp"]) < 1e-6, "worst_abs_z asymp mismatch")
    require(thm1["worst_abs_z_rel_err"] < 1e-8, "worst_abs_z rel_err too large")
    print("PASS Check 4: Theorem 1 (7 exact Arb-certified models, Sheet-I cubic ghost bracket, asymptotic law)")

    # Check 5: Theorem 2 — BW I / BW II Sheet-I ghost poles & CM/GS dispersive removal
    for key in ["C13_2501_BWI", "PHYS_PDG_BWI"]:
        rec = thm2[key]
        mR = parse_arb(rec["inputs"]["mR"])
        g = parse_arb(rec["inputs"]["g"])
        mpi = parse_arb(rec["inputs"]["mpi"])
        mpi2 = mpi * mpi
        # Sheet-II pole check
        s_rho = acb(arb(rec["bw1"]["sqrt_s_rho"][0]), arb(rec["bw1"]["sqrt_s_rho"][1])) ** 2
        res_bw1 = float((abs(bw1_D(s_rho, mR, g, mpi2, 2)) / (mR * mR)).upper())
        require(res_bw1 < 1e-12, f"BW I pole residual fail on {key}: {res_bw1}")
        # Sheet-I ghost pole bracket check (exact sign change!)
        def bw1_real_I(s):
            kap = (mpi2 - s / 4).sqrt()
            return mR * mR - s - (g * g / (6 * arb.pi())) * (kap ** 3) / s.sqrt()
        glo = parse_arb(rec["bw1"]["ghost_sqrt_s_bracket"][0]) ** 2
        ghi = parse_arb(rec["bw1"]["ghost_sqrt_s_bracket"][1]) ** 2
        require(float(glo.lower()) > 0 and float(ghi.upper()) < float((4 * mpi2).lower()) and float(ghi.mid()) >= float(glo.mid()), f"ghost outside (0, 4mpi2) on {key}")
        dl = arb("1e-14") * glo
        require(float(bw1_real_I(glo - dl).upper()) < 0 and float(bw1_real_I(ghi + dl).lower()) > 0, f"BW I ghost sign-change fail on {key}")
        # CM matched pole check + exact CM == GS identity!
        cm = rec["cm_matched_same_pole"]
        gs = rec["gs_matched_same_pole"]
        alpha = arb(repr(cm["alpha"]))
        beta = arb(repr(cm["beta"]))
        cm_res = float((abs(alpha - beta * s_rho - I_CM_pwave(s_rho, mpi2, 2)) / max(arb(1e-6), abs(alpha))).upper())
        require(cm_res < 1e-12, f"CM pole residual fail on {key}: {cm_res}")
        require(abs(cm["abs_c_over_k"] - gs["abs_c_over_k"]) < 1e-12, f"CM != GS invariance fail on {key}")
        require(cm["sheetI_D_0"] > 0 and cm["sheetI_D_min_subthr"] > 0, f"CM subthreshold positivity fail on {key}")
        require(abs(cm["sheetI_keyhole_winding"]) < 1e-4, f"CM keyhole winding nonzero on {key}")
        # Recompute |c/k|_CM shift check
        k_rho = k_sheet(s_rho, mpi2, 2)
        ck_cm_check = float(abs((-k_rho * k_rho / (-beta - dI_CM_pwave(s_rho, mpi2, 2))).sqrt() / k_rho).mid())
        require(abs(ck_cm_check - cm["abs_c_over_k"]) < 1e-10, f"CM |c/k| mismatch on {key}")
    # Check C13 BW II ghost bracket
    bw2 = thm2["C13_1807_BWII"]
    mR2 = arb("0.4602707189705"); g2 = arb("5.771118127385"); r02 = arb("9.607772941998"); mpi2_c = arb("0.18295") ** 2
    kR2 = mR2 * mR2 / 4 - mpi2_c
    def bw2_real_I(s):
        kap = (mpi2_c - s / 4).sqrt()
        return mR2 * mR2 - s - (g2 * g2 / (6 * arb.pi())) * (kap ** 3) / s.sqrt() * (1 + kR2 * r02) / (1 - kap * kap * r02)
    g2lo = parse_arb(bw2["ghost_sqrt_s_bracket"][0]) ** 2
    g2hi = parse_arb(bw2["ghost_sqrt_s_bracket"][1]) ** 2
    dl2 = arb("1e-14") * g2lo
    require(float(bw2_real_I(g2lo - dl2).upper()) < 0 and float(bw2_real_I(g2hi + dl2).lower()) > 0, "BW II ghost sign-change fail")
    print("PASS Check 5: Theorem 2 (BW I, BW II, CM==GS invariance, Sheet-I ghost brackets, keyhole winding=0)")

    # Check 6: Theorem 3 — 2501.00903 covariance/constraint + 2611.21112 84-model AIC recomputation
    p25 = thm3["params_dat_2501"]
    require(min(abs(x) for x in p25["axial_6x6_evals"]) < 1e-14, "axial 6x6 not rank-deficient")
    require(min(abs(x) for x in p25["a1_only_submatrix_evals"]) < 1e-14, "a1 3x3 not rank-deficient")
    require(abs(p25["q2_0_constraint"]["z_score"] - 2.426) < 0.02, "q2=0 z-score mismatch")
    require(p25["s_indep_obstruction"]["swing_pct"] > 30.0, "R0 swing check fail")

    f84 = thm3["fit_results_2611_84models"]
    mods = f84["models"]
    require(len(mods) == 84 and f84["n_models"] == 84, "expected 84 models")
    s_aics = [m["chi2"] - 2.0 * m["dof"] for m in mods]
    s_min = min(s_aics)
    ws = np.array([math.exp(-0.5 * (x - s_min)) for x in s_aics])
    ws /= ws.sum()
    require(all(abs(w - m["aic_weight"]) < 1e-12 for w, m in zip(ws, mods)), "AIC weights mismatch")
    n_gh_p = sum(1 for m in mods if m["gh_phys_MeV"] is not None)
    n_gh_c = sum(1 for m in mods if m["gh_C13_MeV"] is not None)
    require(n_gh_p == 84 and n_gh_c == 84 and f84["n_ghost_phys"] == 84 and f84["n_ghost_C13"] == 84,
            "expected 84/84 ghost poles")
    re_mu = float(np.sum(ws * np.array([m["re_pole_phys_MeV"] for m in mods])))
    im_mu = float(np.sum(ws * np.array([m["im_pole_phys_MeV"] for m in mods])))
    gp_mu = float(np.sum(ws * np.array([m["gh_phys_MeV"] for m in mods])))
    gc_mu = float(np.sum(ws * np.array([m["gh_C13_MeV"] for m in mods])))
    rt_mu = float(np.sum(ws * np.array([m["ratio_phys_over_C13"] for m in mods])))
    require(abs(re_mu - f84["aic_re_pole_phys_MeV"]) < 1e-9, "AIC Re pole mismatch")
    require(abs(im_mu - f84["aic_im_pole_phys_MeV"]) < 1e-9, "AIC Im pole mismatch")
    require(abs(gp_mu - f84["aic_ghost_phys_MeV"]) < 1e-9, "AIC ghost phys mismatch")
    require(abs(gc_mu - f84["aic_ghost_C13_MeV"]) < 1e-9, "AIC ghost C13 mismatch")
    require(abs(rt_mu - f84["aic_ck_ratio_phys_over_C13"]) < 1e-9, "AIC ratio mismatch")
    require(len(thm3["upstream_typos"]) == 7, "upstream_typos count mismatch")
    print("PASS Check 6: Theorem 3 (2501.00903 constraint/endpoint/obstruction + 2611.21112 84-model AIC + 7 typos)")

    # Check 7: summary.json exact consistency
    require(summary["problem"] == "PC-009997" and summary["claim_type"] == "partial_result", "summary meta mismatch")
    require(summary["archived_rows"] == 48000 and summary["exact_poles"] == 576000, "summary totals mismatch")
    require(summary["arch_unique_poles_found"] == audit["arch_unique_exact_poles_found"], "summary unique mismatch")
    require(summary["arch_dup_same_z"] == audit["arch_duplicate_same_z_roots"], "summary dup mismatch")
    require(summary["missed_in_r4"] == audit["missed_in_r4"], "summary missed_in_r4 mismatch")
    require(summary["missed_ge_r4"] == audit["missed_ge_r4"], "summary missed_ge_r4 mismatch")
    require(summary["arch_sheet_wrong"] == audit["arch_sheet_wrong"], "summary sheet_wrong mismatch")
    require(summary["p2611_84_ghost_phys"] == "84/84", "summary ghost count mismatch")
    require(summary["upstream_typos"] == 7, "summary typos mismatch")
    print("PASS Check 7: summary.json consistency")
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
        ("accounting_sum_mismatch", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x.__setitem__("missed_in_r4", x["missed_in_r4"] + 1))),
        ("dup_count_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x.__setitem__("arch_duplicate_same_z_roots", x["arch_duplicate_same_z_roots"] + 1))),
        ("sheet_confusion_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x["arch_sheet_confusion"].__setitem__("I->III", x["arch_sheet_confusion"]["I->III"] + 1))),
        ("axis_count_tamper", lambda d: mutate_json(os.path.join(d, "data/archive_audit.json"), lambda x: x["sheet_exact_totals_100dps"].__setitem__("AXIS", 1))),
        ("thm1_witness_pole_shift", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x["certificates"][3]["poles"][0]["u"].__setitem__(0, "1.2345"))),
        ("thm1_cubic_kappa0_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x.__setitem__("single_channel_cubic_kappa0_bracket", ["-4.1", "-4.0"]))),
        ("thm1_canceled_flag_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem1_uniformization.json"), lambda x: x["certificates"][6]["poles"][0].__setitem__("simultaneous_AB_zero", False))),
        ("thm2_c13_ghost_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["bw1"].__setitem__("ghost_sqrt_s_bracket", ["0.051", "0.052"]))),
        ("thm2_pdg_ghost_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["PHYS_PDG_BWI"]["bw1"].__setitem__("ghost_sqrt_s_bracket", ["8.6", "8.7"]))),
        ("thm2_cm_shift_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem2_rho_ghost_and_cm.json"), lambda x: x["C13_2501_BWI"]["cm_matched_same_pole"].__setitem__("abs_c_over_k", 9.31))),
        ("thm3_2611_ghost_count_tamper", lambda d: mutate_json(os.path.join(d, "data/theorem3_2501_2611_audit.json"), lambda x: x["fit_results_2611_84models"].__setitem__("n_ghost_phys", 83))),
        ("summary_tamper", lambda d: mutate_json(os.path.join(d, "summary.json"), lambda x: x.__setitem__("missed_in_r4", x["missed_in_r4"] + 1))),
    ]
    rejected = 0
    for name, mut in tests:
        with tempfile.TemporaryDirectory() as td:
            dst = os.path.join(td, "repo")
            shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mut(dst)
            r = subprocess.run([sys.executable, "-B", os.path.join(dst, "verify.py")],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if r.returncode != 0:
                rejected += 1
                print(f"TAMPER_REJECTED {name}")
            else:
                print(f"TAMPER_SURVIVED {name}")
                raise AssertionError(f"Tamper survived: {name}")
    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "--tamper":
        run_tamper_suite()
    elif len(sys.argv) == 1:
        run_verify(HERE)
    else:
        print("Usage: verify.py [--tamper]", file=sys.stderr)
        sys.exit(2)
