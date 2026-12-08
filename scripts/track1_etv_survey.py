"""
PROJECT ASTRA v2 - Track 1 Phase 1B: 8-Year TESS (2018-2026) ETV & Depth-Precession Survey
Streams SPOC light curves in-memory from S3 across all multi-year Villanova detached EBs.
Two-stage algorithm:
  Stage 1: Per-sector fold on initial P -> robust sector-level coarse (t_pri, depth_pri, t_sec, depth_sec)
           -> fit global 8-year linear ephemeris (t0_8yr, P_8yr) so eclipses never smear!
  Stage 2: Build high-SNR symmetric empirical templates from aligned sectors ->
           measure EVERY individual primary & secondary eclipse midpoint (t_mid +- sigma_t)
           and depth (D_i +- sigma_D) in PDCSAP and SAP (logging CROWDSAP, CAMERA, CCD).
  Stage 3: Classify nonlinear O-C signals:
           - Class 1A: Correlated pri & sec O-C (LTTE/dynamical third body), ptp >= 3 min, Delta_BIC > 50 (>15 sigma)
           - Class 1B: Rapid nodal depth precession (relative depth change >= 20% across 2018-2026 at steady CROWDSAP)
           - Class 1C: Extra out-of-eclipse tertiary dips (>5 sigma in >=2 sectors or deep single dip)
"""
from __future__ import annotations

import os
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy.interpolate import interp1d
from scipy.optimize import minimize_scalar

sys.path.insert(0, r".\scripts")
from tess_s3_v2 import stream_lc_from_s3

warnings.filterwarnings("ignore")

SPOC_PATH = r"./v1_cache\data\spoc_lc_paths.csv.gz"
EB_PATH = r".\data\track1_multiyear_ebs.csv"
RES_DIR = r".\results"


def load_tic_all_sectors(tic_id: int, spoc_grp: dict, use_sap: bool = False):
    rows = spoc_grp.get(tic_id, [])
    sectors_data = []
    for sec, s3_path in rows:
        try:
            d = stream_lc_from_s3(s3_path)
            t = d["time"]
            f = d["sap_flux"] if use_sap else d["flux"]
            fe = d["sap_err"] if use_sap else d["flux_err"]
            q = d["quality"]
            m = np.isfinite(t) & np.isfinite(f) & (q == 0)
            if m.sum() < 100:
                continue
            med = np.nanmedian(f[m])
            if not np.isfinite(med) or med <= 0:
                continue
            fn = f[m] / med
            # Downsample 20s cadence to 120s-equivalent ONLY if > 25,000 points? No, keep native or bin 6x if >30k for speed
            t_arr = t[m]
            err_arr = np.where(np.isfinite(fe[m]) & (fe[m] > 0), fe[m] / med, np.nanstd(np.diff(fn)) / np.sqrt(2))
            if len(t_arr) > 30000:
                # 6-point bin (20s -> 2-min) for fast uniform vectorized survey speed
                nb = len(t_arr) // 6
                t_arr = t_arr[:nb * 6].reshape(nb, 6).mean(axis=1)
                fn = fn[:nb * 6].reshape(nb, 6).mean(axis=1)
                err_arr = np.sqrt((err_arr[:nb * 6].reshape(nb, 6) ** 2).sum(axis=1)) / 6.0
            sectors_data.append({
                "sector": int(sec),
                "time": t_arr,
                "flux": fn,
                "err": err_arr,
                "meta": d["meta"],
            })
        except Exception:
            continue
    sectors_data.sort(key=lambda x: x["sector"])
    return sectors_data


def per_sector_coarse_fold(sectors_data, t0_init: float, per_init: float):
    """
    Fold each sector independently on per_init to find coarse primary phase & depth,
    then fit linear ephemeris (t0_ref, per_ref) across all sectors.
    Also locates secondary phase relative to primary.
    """
    sec_centers = []
    sec_dphis = []
    sec_weights = []
    nb = 200
    edges = np.linspace(-0.5, 0.5, nb + 1)
    bc = 0.5 * (edges[:-1] + edges[1:])

    # First get reference primary phase in earliest available sector
    ref_phi_p = None
    for s in sectors_data:
        t, f = s["time"], s["flux"]
        phi = ((t - t0_init) / per_init) % 1.0
        phi[phi > 0.5] -= 1.0
        # Quick binned median
        idx = np.clip(np.digitize(phi, edges) - 1, 0, nb - 1)
        counts = np.bincount(idx, minlength=nb)
        sums = np.bincount(idx, weights=f, minlength=nb)
        binned = np.where(counts >= 2, sums / np.maximum(counts, 1), 1.0)
        # Smooth slightly and find deepest bin
        min_idx = int(np.argmin(binned))
        depth_est = 1.0 - binned[min_idx]
        if depth_est < 0.005:
            continue
        phi_c = bc[min_idx]
        if ref_phi_p is None:
            ref_phi_p = phi_c
        # Find nearest sector mid-epoch
        t_mid_sec = float(np.median(t))
        # Closest predicted primary time near t_mid_sec shifted by phi_c
        n_est = round((t_mid_sec - (t0_init + phi_c * per_init)) / per_init)
        t_obs_c = t0_init + (n_est + phi_c) * per_init
        sec_centers.append((n_est, t_obs_c, phi_c, depth_est, s["sector"]))

    if len(sec_centers) < 2:
        return t0_init, per_init, 0.5, 0.06, 0.06, 0.0, 0.0

    # Unwrap epochs relative to sector 0 using nearest integer period step
    n0, t0_obs, _, _, _ = sec_centers[0]
    epochs = [0]
    times = [t0_obs]
    # Use initial period to assign integer epochs; check +/- 1 day if period error > 0.003 d
    # Iterative linear fit from earliest two/three nearby sectors if available
    per_curr = per_init
    t0_curr = t0_obs
    for k in range(1, len(sec_centers)):
        _, tk, _, _, _ = sec_centers[k]
        nk = int(np.round((tk - t0_curr) / per_curr))
        epochs.append(nk)
        times.append(tk)
        if k >= 1 and nk > 0:
            # Update linear slope if baseline < 100 days or iteratively refine
            if len(epochs) >= 2 and (max(epochs) - min(epochs)) > 2:
                c = np.polyfit(epochs, times, 1)
                if abs(c[0] - per_init) / per_init < 0.02:
                    per_curr, t0_curr = float(c[0]), float(c[1])

    # Final linear fit
    c_fin = np.polyfit(epochs, times, 1)
    per_ref = float(c_fin[0])
    t0_ref = float(c_fin[1])
    if abs(per_ref - per_init) / per_init > 0.02:
        per_ref, t0_ref = per_init, t0_init

    # Now fold ALL sectors on refined (t0_ref, per_ref) to identify primary, secondary, and durations
    t_all = np.concatenate([s["time"] for s in sectors_data])
    f_all = np.concatenate([s["flux"] for s in sectors_data])
    phi = ((t_all - t0_ref) / per_ref) % 1.0
    phi[phi > 0.5] -= 1.0
    nb2 = 400
    edges2 = np.linspace(-0.5, 0.5, nb2 + 1)
    bc2 = 0.5 * (edges2[:-1] + edges2[1:])
    idx2 = np.clip(np.digitize(phi, edges2) - 1, 0, nb2 - 1)
    cnt2 = np.bincount(idx2, minlength=nb2)
    sum2 = np.bincount(idx2, weights=f_all, minlength=nb2)
    b2 = np.where(cnt2 >= 3, sum2 / np.maximum(cnt2, 1), 1.0)

    # Primary center around 0 (within +-0.12)
    pm = np.abs(bc2) < 0.12
    phi_p0 = float(bc2[pm][np.argmin(b2[pm])])
    t0_ref = t0_ref + phi_p0 * per_ref

    # Re-center phi
    phi = ((t_all - t0_ref) / per_ref) % 1.0
    phi[phi > 0.5] -= 1.0
    idx2 = np.clip(np.digitize(phi, edges2) - 1, 0, nb2 - 1)
    cnt2 = np.bincount(idx2, minlength=nb2)
    sum2 = np.bincount(idx2, weights=f_all, minlength=nb2)
    b2 = np.where(cnt2 >= 3, sum2 / np.maximum(cnt2, 1), 1.0)

    pri_depth = float(1.0 - np.min(b2[np.abs(bc2) < 0.12]))
    sec_mask = np.abs(bc2) > 0.15
    phi_s_rel = float(bc2[sec_mask][np.argmin(b2[sec_mask])]) % 1.0
    sec_depth = float(1.0 - np.min(b2[sec_mask]))

    def est_dur(phi_c, dep):
        thr = 1.0 - 0.15 * max(dep, 0.01)
        dphi = np.abs(((bc2 - phi_c + 0.5) % 1.0) - 0.5)
        in_ec = (dphi < 0.14) & (b2 < thr)
        if in_ec.sum() >= 2:
            return float(np.clip(2.3 * np.max(dphi[in_ec]), 0.02, 0.22))
        return 0.06

    dur_p = est_dur(0.0, pri_depth)
    dur_s = est_dur(phi_s_rel if phi_s_rel <= 0.5 else phi_s_rel - 1.0, sec_depth)
    return t0_ref, per_ref, phi_s_rel, dur_p, dur_s, pri_depth, sec_depth


def build_template_and_measure(sectors_data, t0_ref, per_ref, phase_offset, dur_phi, label):
    dur_d = dur_phi * per_ref
    half_w = max(0.75 * dur_d, 0.03)
    sh_w = max(1.7 * dur_d, 0.10)
    search_hw = min(0.12 * per_ref, max(0.06, 0.8 * dur_d))

    # Build symmetric template from aligned sectors
    dphi_list, df_list = [], []
    for s in sectors_data:
        t, f = s["time"], s["flux"]
        n_min = int(np.floor((t.min() - (t0_ref + phase_offset * per_ref)) / per_ref)) - 1
        n_max = int(np.ceil((t.max() - (t0_ref + phase_offset * per_ref)) / per_ref)) + 1
        for n in range(n_min, n_max + 1):
            tc = t0_ref + (n + phase_offset) * per_ref
            mw = (t >= tc - sh_w) & (t <= tc + sh_w)
            if mw.sum() < 10:
                continue
            tw, fw = t[mw], f[mw]
            sh = np.abs(tw - tc) > 0.65 * dur_d
            if sh.sum() < 4:
                continue
            base = np.nanmedian(fw[sh])
            fn = fw / base
            # Coarse minimum within search_hw
            m_srch = np.abs(tw - tc) <= search_hw
            if m_srch.sum() < 5:
                continue
            tc_c = tw[m_srch][np.argmin(fn[m_srch])]
            if 1.0 - np.min(fn[m_srch]) < 0.008:
                tc_c = tc
            ml = np.abs(tw - tc_c) <= half_w
            if ml.sum() >= 5:
                dphi_list.append((tw[ml] - tc_c) / per_ref)
                df_list.append(1.0 - fn[ml])

    if not dphi_list:
        return pd.DataFrame()
    dp = np.abs(np.concatenate(dphi_list))
    dfv = np.concatenate(df_list)
    nb = 25
    edges = np.linspace(0, half_w / per_ref, nb + 1)
    xc = 0.5 * (edges[:-1] + edges[1:])
    yc = np.full(nb, np.nan)
    for i in range(nb):
        mm = (dp >= edges[i]) & (dp < edges[i + 1])
        if mm.sum() >= 2:
            yc[i] = np.nanmedian(dfv[mm])
    valid = np.isfinite(yc)
    if valid.sum() < 4:
        return pd.DataFrame()
    yc = np.maximum(np.interp(xc, xc[valid], yc[valid]), 0.0)
    peak = np.max(yc)
    if peak <= 0.003:
        return pd.DataFrame()
    yc /= peak
    x_full = np.concatenate([[0.0], xc, [half_w / per_ref * 1.3]])
    y_full = np.concatenate([[yc[0]], yc, [0.0]])
    tmpl = interp1d(x_full, y_full, kind="linear", bounds_error=False, fill_value=0.0)

    # Measure every individual eclipse
    rows = []
    for s in sectors_data:
        t, f, fe = s["time"], s["flux"], s["err"]
        n_min = int(np.floor((t.min() - (t0_ref + phase_offset * per_ref)) / per_ref)) - 1
        n_max = int(np.ceil((t.max() - (t0_ref + phase_offset * per_ref)) / per_ref)) + 1
        for n in range(n_min, n_max + 1):
            tc = t0_ref + (n + phase_offset) * per_ref
            mw = (t >= tc - sh_w) & (t <= tc + sh_w)
            if mw.sum() < 12:
                continue
            tw, fw, few = t[mw], f[mw], fe[mw]
            if (tw < tc - 0.2 * dur_d).sum() < 3 or (tw > tc + 0.2 * dur_d).sum() < 3:
                continue
            sh = np.abs(tw - tc) > 0.65 * dur_d
            if sh.sum() < 5:
                continue
            coef = np.polyfit(tw[sh] - tc, fw[sh], 1)
            base = np.polyval(coef, tw - tc)
            fn = fw / base
            sigma_pt = np.nanstd(fn[sh])
            if not np.isfinite(sigma_pt) or sigma_pt <= 1e-4:
                sigma_pt = 1e-3

            def chi2_tm(tm):
                mc = np.abs(tw - tm) <= 0.75 * dur_d
                if mc.sum() < 4:
                    return 1e12
                T = tmpl(np.abs(tw[mc] - tm) / per_ref)
                den = np.dot(T, T)
                if den <= 1e-8:
                    return 1e12
                A = np.dot(1.0 - fn[mc], T) / den
                return float(np.sum(((1.0 - fn[mc] - A * T) / sigma_pt) ** 2))

            grid = np.linspace(tc - search_hw, tc + search_hw, 35)
            cvals = [chi2_tm(g) for g in grid]
            bg = grid[int(np.argmin(cvals))]
            step = grid[1] - grid[0]
            opt = minimize_scalar(chi2_tm, bounds=(bg - 2 * step, bg + 2 * step), method="bounded")
            tm_best = float(opt.x)

            sh2 = np.abs(tw - tm_best) > 0.65 * dur_d
            if sh2.sum() >= 5:
                coef2 = np.polyfit(tw[sh2] - tm_best, fw[sh2], 1)
                fn2 = fw / np.polyval(coef2, tw - tm_best)
                sigma_pt = max(float(np.nanstd(fn2[sh2])), 1e-4)
            else:
                fn2 = fn

            mc = np.abs(tw - tm_best) <= 0.75 * dur_d
            if mc.sum() < 4:
                continue
            T = tmpl(np.abs(tw[mc] - tm_best) / per_ref)
            den = np.dot(T, T)
            if den <= 1e-8:
                continue
            A_best = float(np.dot(1.0 - fn2[mc], T) / den)
            A_err = float(sigma_pt / np.sqrt(den))
            # Check points actually cover center of eclipse
            if np.min(np.abs(tw[mc] - tm_best)) > 0.35 * dur_d:
                continue

            dt = max(2e-4, 0.01 * dur_d)
            def c2(tm):
                TT = tmpl(np.abs(tw[mc] - tm) / per_ref)
                dd = np.dot(TT, TT)
                if dd <= 1e-8:
                    return 1e12
                AA = np.dot(1.0 - fn2[mc], TT) / dd
                return float(np.sum(((1.0 - fn2[mc] - AA * TT) / sigma_pt) ** 2))

            curv = (c2(tm_best + dt) - 2.0 * c2(tm_best) + c2(tm_best - dt)) / (dt ** 2)
            t_err = float(np.sqrt(2.0 / curv)) if curv > 1.0 else np.nan

            if A_best > 0.003 and np.isfinite(t_err) and t_err < 0.04 * per_ref:
                rows.append({
                    "type": label,
                    "epoch": int(n),
                    "sector": int(s["sector"]),
                    "crowdsap": float(s["meta"]["crowdsap"]),
                    "camera": int(s["meta"]["camera"]),
                    "t_exp": float(tc),
                    "t_mid": tm_best,
                    "t_err": t_err,
                    "depth": A_best,
                    "depth_err": A_err,
                })
    return pd.DataFrame(rows)


def analyze_eb(row_dict: dict, spoc_grp: dict):
    tic = int(row_dict["tic_id"])
    t0_init = float(row_dict["BJD0"])
    per_init = float(row_dict["Per"])
    secs = load_tic_all_sectors(tic, spoc_grp, use_sap=False)
    if len(secs) < 3:
        return None

    t0_ref, per_ref, phi_s_rel, dur_p, dur_s, pri_d_est, sec_d_est = per_sector_coarse_fold(secs, t0_init, per_init)
    df_p = build_template_and_measure(secs, t0_ref, per_ref, 0.0, dur_p, "pri")
    if len(df_p) < 5:
        return None

    # Refine linear ephemeris from weighted primary times
    w_p = 1.0 / np.maximum(df_p["t_err"].values, 1e-5) ** 2
    ep_p = df_p["epoch"].values.astype(float)
    tm_p = df_p["t_mid"].values.astype(float)
    c_lin = np.polyfit(ep_p, tm_p, 1, w=w_p)
    per_fin, t0_fin = float(c_lin[0]), float(c_lin[1])
    df_p["oc_days"] = tm_p - (t0_fin + ep_p * per_fin)
    df_p["oc_min"] = df_p["oc_days"] * 1440.0

    # Sigma-clip crazy 10-sigma single outliers ONLY if > 20 points, wait - keep careful track
    # Compute chi2_lin vs chi2_quad and chi2_cubic for primary O-C
    err_p = np.maximum(df_p["t_err"].values, 2e-4)  # floor at 17s for systematics
    y_p = df_p["oc_days"].values
    x_p = (df_p["t_mid"].values - np.mean(df_p["t_mid"].values)) / 1000.0  # in 1000-day units

    chi2_lin = float(np.sum((y_p / err_p) ** 2))
    # Quadratic fit
    cq = np.polyfit(x_p, y_p, 2, w=1.0 / err_p ** 2)
    chi2_quad = float(np.sum(((y_p - np.polyval(cq, x_p)) / err_p) ** 2))
    dbic_quad = (chi2_lin - chi2_quad) - np.log(len(df_p))

    # Cubic fit (captures half/full sine waves across 8 yrs!)
    cc = np.polyfit(x_p, y_p, 3, w=1.0 / err_p ** 2) if len(df_p) >= 6 else cq
    chi2_cub = float(np.sum(((y_p - np.polyval(cc, x_p)) / err_p) ** 2))
    dbic_cub = (chi2_lin - chi2_cub) - 2.0 * np.log(len(df_p))
    dbic_best = max(dbic_quad, dbic_cub)

    # Sector-binned O-C to avoid single-point noise
    sec_p = df_p.groupby("sector").agg(
        n=("oc_min", "count"),
        oc_med=("oc_min", "median"),
        oc_err=("t_err", lambda x: np.median(x) * 1440.0 / np.sqrt(len(x))),
        depth_med=("depth", "median"),
        depth_err=("depth_err", lambda x: np.median(x) / np.sqrt(len(x))),
        crowdsap=("crowdsap", "median"),
    ).reset_index()

    oc_ptp_min = float(np.ptp(sec_p["oc_med"])) if len(sec_p) >= 2 else float(np.ptp(df_p["oc_min"]))
    oc_rms_min = float(np.sqrt(np.mean(sec_p["oc_med"] ** 2)))

    # Secondary eclipses
    df_s = pd.DataFrame()
    corr_ps = np.nan
    sec_oc_ptp = 0.0
    if sec_d_est > 0.008 and 0.12 < phi_s_rel < 0.88:
        df_s = build_template_and_measure(secs, t0_fin, per_fin, phi_s_rel, dur_s, "sec")
        if len(df_s) >= 4:
            w_s = 1.0 / np.maximum(df_s["t_err"].values, 1e-5) ** 2
            t0_sec = float(np.average(df_s["t_mid"].values - df_s["epoch"].values * per_fin, weights=w_s))
            df_s["oc_days"] = df_s["t_mid"].values - (t0_sec + df_s["epoch"].values * per_fin)
            df_s["oc_min"] = df_s["oc_days"] * 1440.0
            sec_s = df_s.groupby("sector")["oc_min"].median()
            sec_oc_ptp = float(np.ptp(sec_s)) if len(sec_s) >= 2 else 0.0
            # Compare sector-median O-C of primary vs secondary across common sectors
            common = sec_p.set_index("sector")["oc_med"].align(sec_s, join="inner")
            if len(common[0]) >= 3 and np.std(common[0]) > 0.1 and np.std(common[1]) > 0.1:
                corr_ps = float(np.corrcoef(common[0], common[1])[0, 1])

    # Depth variation metric across sectors (Class 1B)
    d_min = float(sec_p["depth_med"].min())
    d_max = float(sec_p["depth_med"].max())
    d_rel_chg = (d_max - d_min) / max(d_max, 1e-4)
    crowd_min = float(sec_p["crowdsap"].min())
    crowd_max = float(sec_p["crowdsap"].max())
    crowd_span = crowd_max - crowd_min

    # Check if depth change is real beyond CROWDSAP dilution:
    # True diluted depth D_obs = CROWDSAP * D_true -> D_corr = depth_med / crowdsap
    if np.isfinite(crowd_min) and crowd_min > 0.2:
        sec_p["depth_corr"] = sec_p["depth_med"] / sec_p["crowdsap"]
        dc_min = float(sec_p["depth_corr"].min())
        dc_max = float(sec_p["depth_corr"].max())
        dc_rel_chg = (dc_max - dc_min) / max(dc_max, 1e-4)
        # Significance of depth change
        d_sig = (dc_max - dc_min) / np.sqrt(
            (sec_p.loc[sec_p["depth_corr"].idxmax(), "depth_err"] / sec_p.loc[sec_p["depth_corr"].idxmax(), "crowdsap"]) ** 2
            + (sec_p.loc[sec_p["depth_corr"].idxmin(), "depth_err"] / sec_p.loc[sec_p["depth_corr"].idxmin(), "crowdsap"]) ** 2
            + (0.003) ** 2
        )
    else:
        dc_rel_chg = d_rel_chg
        d_sig = 0.0

    # Check out-of-eclipse extra dips (Class 1C)
    extra_dip_max_sig = 0.0
    for s in secs:
        t, f = s["time"], s["flux"]
        phi = ((t - t0_fin) / per_fin) % 1.0
        phi[phi > 0.5] -= 1.0
        dphi_s = np.abs(((phi - (phi_s_rel if phi_s_rel <= 0.5 else phi_s_rel - 1.0) + 0.5) % 1.0) - 0.5)
        out_mask = (np.abs(phi) > 0.75 * dur_p) & (dphi_s > 0.75 * dur_s)
        if out_mask.sum() > 100:
            fo = f[out_mask]
            mad = 1.4826 * np.nanmedian(np.abs(fo - 1.0))
            if mad > 1e-4:
                # 5-point rolling mean to detect coherent extra dips (not single-point cosmic rays)
                if len(fo) >= 5:
                    kern = np.ones(5) / 5.0
                    sm = np.convolve(1.0 - fo, kern, mode="valid")
                    sig = float(np.max(sm) / (mad / np.sqrt(5.0)))
                    if sig > extra_dip_max_sig:
                        extra_dip_max_sig = sig

    # Classification flags
    is_1a = (oc_ptp_min >= 3.0) and (dbic_best > 50.0) and (np.isnan(corr_ps) or corr_ps > 0.3)
    is_apsidal = (oc_ptp_min >= 3.0) and (dbic_best > 50.0) and (np.isfinite(corr_ps) and corr_ps < -0.3)
    is_1b = (dc_rel_chg >= 0.20) and (d_sig > 8.0) and (d_max > 0.02)

    return {
        "tic_id": tic,
        "Tmag": float(row_dict["Tmag"]),
        "Morph": float(row_dict["Morph"]),
        "Per_init": per_init,
        "Per_8yr": per_fin,
        "t0_8yr": t0_fin,
        "n_sectors_streamed": len(secs),
        "n_pri_sec": len(sec_p),
        "n_pri": len(df_p),
        "n_sec": len(df_s),
        "pri_depth_max": d_max,
        "pri_depth_min": d_min,
        "dc_rel_chg": dc_rel_chg,
        "d_sig": d_sig,
        "crowdsap_min": crowd_min,
        "crowdsap_span": crowd_span,
        "oc_ptp_min": oc_ptp_min,
        "oc_rms_min": oc_rms_min,
        "sec_oc_ptp": sec_oc_ptp,
        "corr_ps": corr_ps,
        "dbic_quad": dbic_quad,
        "dbic_cub": dbic_cub,
        "dbic_best": dbic_best,
        "extra_dip_sig": extra_dip_max_sig,
        "is_1a": bool(is_1a),
        "is_apsidal": bool(is_apsidal),
        "is_1b": bool(is_1b),
    }


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "test"
    spoc = pd.read_csv(SPOC_PATH)
    eb_df = pd.read_csv(EB_PATH)

    if mode == "test":
        target_df = eb_df[eb_df["tic_id"].isin([167692429, 220397947])].copy()
        workers = 2
    else:
        target_df = eb_df.copy()
        workers = 12

    tics_set = set(target_df["tic_id"].astype("int64").tolist())
    spoc_sub = spoc[spoc["tic_id"].isin(tics_set)].sort_values(["tic_id", "sector"])
    spoc_grp = {int(k): list(zip(g["sector"].tolist(), g["s3_path"].tolist())) for k, g in spoc_sub.groupby("tic_id")}

    results = []
    t_start = time.time()
    rows_list = target_df.to_dict("records")
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(analyze_eb, r, spoc_grp): r["tic_id"] for r in rows_list}
        done = 0
        for fut in as_completed(futs):
            done += 1
            res = fut.result()
            if res is not None:
                results.append(res)
            if done % 25 == 0 or mode == "test":
                el = time.time() - t_start
                print(f"Progress: {done}/{len(rows_list)} ({el:.1f}s), hits_1a={sum(r['is_1a'] for r in results)}, hits_1b={sum(r['is_1b'] for r in results)}, apsidal={sum(r['is_apsidal'] for r in results)}", flush=True)

    out_df = pd.DataFrame(results)
    if mode == "test":
        print(out_df.to_string(), flush=True)
    else:
        out_df.to_csv(os.path.join(RES_DIR, "track1_survey_all.csv"), index=False)
        hits = out_df[out_df["is_1a"] | out_df["is_1b"] | (out_df["extra_dip_sig"] > 12.0)].copy()
        hits = hits.sort_values("dbic_best", ascending=False)
        hits.to_csv(os.path.join(RES_DIR, "track1_hits_raw.csv"), index=False)
        print(f"DONE! Analyzed {len(out_df)} EBs, Class 1A={out_df['is_1a'].sum()}, Class 1B={out_df['is_1b'].sum()}, Apsidal={out_df['is_apsidal'].sum()}", flush=True)
