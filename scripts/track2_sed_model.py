"""
PROJECT ASTRA v2 - Track 2 Physical SED Fitting (WD vs WD+Dust vs WD+M-dwarf)
Fits full GALEX + Gaia + SDSS/Legacy + 2MASS/VHS/UKIDSS + CatWISE/AllWISE SEDs
for the 5 clean unrecorded Track 2 WD debris disk survivors!
"""
import os
import io
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit, minimize

RES_DIR = r".\results"

# Load survivors
sed_df = pd.read_csv(os.path.join(RES_DIR, "track2_9survivors_sed.csv"), dtype={"source_id": str})
sed_df["source_id"] = sed_df["source_id"].str.strip()
cw_df = pd.read_csv(os.path.join(RES_DIR, "track2_catwise_vetted.csv"), dtype={"source_id": str})
cw_df["source_id"] = cw_df["source_id"].str.strip()

# Also pull SDSS mags from VizieR J/MNRAS/482/4570 for the ones that had SDSS
# and check errors in CatWISE2020
sids_keep = [
    "2374394191951328896",  # WDJ0040-1408
    "1352329075156102272",  # WDJ1646+3809
    "985948088265005696",   # WDJ0745+5551
    "5110808119266287872",  # WDJ0349-1418
    "1879731813355212672",  # WDJ2220+2509
]

# SDSS AB mags observed from check_rebassa_rows.py
sdss_known = {
    "1352329075156102272": {"u": 16.876, "g": 16.977, "r": 17.413, "i": 17.725, "z": 18.038},
    "1879731813355212672": {"u": 17.695, "g": 17.281, "r": 17.468, "i": 17.647, "z": 17.850},
}

# Band definitions: (lambda_um, zero_point_Jy, system)
BANDS = {
    "FUV": (0.1539, 3631.0),
    "NUV": (0.2316, 3631.0),
    "u": (0.3551, 3631.0),
    "g": (0.4686, 3631.0),
    "BP": (0.5110, 3440.0),
    "r": (0.6166, 3631.0),
    "G": (0.6218, 3229.0),
    "i": (0.7480, 3631.0),
    "RP": (0.7769, 2555.0),
    "z": (0.8932, 3631.0),
    "W1": (3.3526, 309.540),
    "W2": (4.6028, 171.787),
}

H_K = 1.438777e4  # hc/k in um*K

def planck_fnu(lam_um, T, norm):
    # norm * B_nu(lam, T) in mJy: B_nu ~ lam^-3 / (exp(hc/lam k T) - 1)
    x = np.clip(H_K / (lam_um * T), 1e-4, 120.0)
    return norm / (lam_um ** 3 * (np.exp(x) - 1.0))

def mag_to_mjy(mag, zp_jy):
    return zp_jy * 1000.0 * 10.0 ** (-0.4 * mag)

rows_out = []
for sid in sids_keep:
    r_s = sed_df[sed_df["source_id"] == sid].iloc[0]
    r_c = cw_df[cw_df["source_id"] == sid].iloc[0]
    name = r_c["WDJname"].strip()

    pts = []
    # Collect optical/UV + IR fluxes in mJy
    if np.isfinite(r_s["FUV"]):
        pts.append(("FUV", 0.1539, mag_to_mjy(r_s["FUV"], 3631.0), 0.12))
    if np.isfinite(r_s["NUV"]):
        pts.append(("NUV", 0.2316, mag_to_mjy(r_s["NUV"], 3631.0), 0.08))
    if sid in sdss_known:
        for b, lam in [("u", 0.3551), ("g", 0.4686), ("r", 0.6166), ("i", 0.7480), ("z", 0.8932)]:
            pts.append((f"sdss_{b}", lam, mag_to_mjy(sdss_known[sid][b], 3631.0), 0.03))
    pts.append(("BP", 0.5110, mag_to_mjy(r_c["BPmag"], 3440.0), 0.02))
    pts.append(("G", 0.6218, mag_to_mjy(r_c["Gmag"], 3229.0), 0.02))
    pts.append(("RP", 0.7769, mag_to_mjy(r_c["RPmag"], 2555.0), 0.02))

    # CatWISE2020 W1, W2
    ew1 = max(float(r_c["e_w1mpro_pm"]), 0.03)
    ew2 = max(float(r_c["e_w2mpro_pm"]), 0.04)
    pts.append(("W1", 3.3526, mag_to_mjy(r_c["w1mpro_pm"], 309.540), ew1 * 0.921))
    pts.append(("W2", 4.6028, mag_to_mjy(r_c["w2mpro_pm"], 171.787), ew2 * 0.921))

    lams = np.array([p[1] for p in pts])
    flux = np.array([p[2] for p in pts])
    ferr = np.array([p[2] * p[3] for p in pts])

    # Model 1: Pure WD (fit T_wd, norm on optical/UV ONLY first, then evaluate total chi2)
    opt_m = lams < 1.5
    p0_wd = [float(r_c["TeffH"]), flux[opt_m][-1] * (lams[opt_m][-1] ** 3) * (np.exp(H_K / (lams[opt_m][-1] * float(r_c["TeffH"]))) - 1.0)]
    popt_wd, _ = curve_fit(planck_fnu, lams[opt_m], flux[opt_m], p0=p0_wd, sigma=ferr[opt_m], bounds=([4000, 0], [80000, np.inf]), maxfev=1000)
    chi2_wd_all = float(np.sum(((flux - planck_fnu(lams, *popt_wd)) / ferr) ** 2))
    chi2_wd_opt = float(np.sum(((flux[opt_m] - planck_fnu(lams[opt_m], *popt_wd)) / ferr[opt_m]) ** 2))

    # Model 2: WD + Warm Dust Disk (T_wd fixed/bounded near optical, + B_nu(T_dust, norm_d) with T_dust in [400, 1800] K)
    def mod_dust(lam, T_wd, n_wd, T_d, n_d):
        return planck_fnu(lam, T_wd, n_wd) + planck_fnu(lam, T_d, n_d)

    # Fit dust component with T_dust in [400, 1800] K
    best_dust = None
    best_c2_d = 1e18
    for Td0 in [700.0, 1000.0, 1400.0]:
        try:
            p0 = [popt_wd[0], popt_wd[1], Td0, flux[-1] * (4.6 ** 3) * (np.exp(H_K / (4.6 * Td0)) - 1.0)]
            popt_d, _ = curve_fit(
                mod_dust, lams, flux, p0=p0, sigma=ferr,
                bounds=([popt_wd[0] * 0.85, 0, 350.0, 0], [popt_wd[0] * 1.15, np.inf, 1800.0, np.inf]),
                maxfev=2000
            )
            c2 = float(np.sum(((flux - mod_dust(lams, *popt_d)) / ferr) ** 2))
            if c2 < best_c2_d:
                best_c2_d = c2
                best_dust = popt_d
        except Exception:
            continue

    # Model 3: WD + M/L-dwarf blackbody (T_comp in [2000, 3800] K) -> test if constrained optical/z excess kills M-dwarf!
    best_c2_m = 1e18
    best_m = None
    for Tm0 in [2200.0, 2800.0, 3400.0]:
        try:
            p0 = [popt_wd[0], popt_wd[1], Tm0, flux[-1] * (4.6 ** 3) * (np.exp(H_K / (4.6 * Tm0)) - 1.0)]
            popt_m, _ = curve_fit(
                mod_dust, lams, flux, p0=p0, sigma=ferr,
                bounds=([popt_wd[0] * 0.85, 0, 2000.0, 0], [popt_wd[0] * 1.15, np.inf, 3800.0, np.inf]),
                maxfev=2000
            )
            c2 = float(np.sum(((flux - mod_dust(lams, *popt_m)) / ferr) ** 2))
            if c2 < best_c2_m:
                best_c2_m = c2
                best_m = popt_m
        except Exception:
            continue

    # Compute fractional IR luminosity tau_IR = L_dust / L_WD = (integral B_nu_dust) / (integral B_nu_wd)
    # Since integral B_nu dnu propto norm * T^4 (for our parameterization norm / lam^3 /(exp-1) -> F_lam dlam = norm_nu * T^4):
    # More accurately integrate numerically over 0.05 to 100 um!
    lam_grid = np.geomspace(0.05, 100.0, 2000)
    nu_grid = 2.99792e14 / lam_grid  # Hz (with lam in um)
    # Integrate F_nu dnu = sum(F_nu * |dnu|)
    f_wd_g = planck_fnu(lam_grid, best_dust[0], best_dust[1])
    f_du_g = planck_fnu(lam_grid, best_dust[2], best_dust[3])
    L_wd_int = np.trapezoid(f_wd_g[::-1], nu_grid[::-1])
    L_du_int = np.trapezoid(f_du_g[::-1], nu_grid[::-1])
    L_ir_ratio = float(L_du_int / L_wd_int)

    print(f"=== {name} ({sid}) ===", flush=True)
    print(f"  Pure WD: T_wd={popt_wd[0]:.0f} K, chi2_opt={chi2_wd_opt:.1f}, chi2_all={chi2_wd_all:.1f}", flush=True)
    print(f"  WD+Dust: T_wd={best_dust[0]:.0f} K, T_dust={best_dust[2]:.0f} K, chi2={best_c2_d:.1f}, L_IR/L_WD={L_ir_ratio*100:.2f}%", flush=True)
    print(f"  WD+dM  : T_wd={best_m[0]:.0f} K, T_dM={best_m[2]:.0f} K, chi2={best_c2_m:.1f} (dChi2 vs Dust = {best_c2_m - best_c2_d:+.1f})", flush=True)

    rows_out.append({
        "WDJname": name, "source_id": sid, "d_pc": float(r_c["d_pc"]),
        "T_wd_fit": best_dust[0], "T_dust_K": best_dust[2], "L_IR_pct": L_ir_ratio * 100.0,
        "chi2_WD_only": chi2_wd_all, "chi2_WD_dust": best_c2_d, "chi2_WD_dM": best_c2_m,
        "dChi2_dM_minus_dust": best_c2_m - best_c2_d,
        "W1_W2": float(r_c["W1_W2"]), "chi_W1": float(r_c["chi_W1"]), "chi_W2": float(r_c["chi_W2"]),
    })

pd.DataFrame(rows_out).to_csv(os.path.join(RES_DIR, "track2_sed_fits.csv"), index=False)
