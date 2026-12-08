from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

print("=== 1. TRACK 1: TIC 404927661 (HD 38600 / HIP 26841) RAW SAP QUADRATIC FIT ===")
df1 = pd.read_csv(DATA / "track1_TIC404927661_eclipses.csv")
pri1 = df1[df1["type"] == "pri"].dropna(subset=["sap_oc_min", "t_err"]).copy()
ep = pri1["epoch"].values.astype(float)
y_min = pri1["sap_oc_min"].values.astype(float)
sig_min = pri1["t_err"].values.astype(float) * 1440.0
w = 1.0 / np.maximum(sig_min, 0.05)

# Weighted linear fit (2 params) vs quadratic fit (3 params)
c_lin = np.polyfit(ep, y_min, 1, w=w)
chi2_lin = float(np.sum(((y_min - np.polyval(c_lin, ep)) * w) ** 2))
c_quad = np.polyfit(ep, y_min, 2, w=w)
res_quad = y_min - np.polyval(c_quad, ep)
chi2_quad = float(np.sum((res_quad * w) ** 2))
n1 = len(ep)
dbic = (chi2_lin + 2 * np.log(n1)) - (chi2_quad + 3 * np.log(n1))
# dP/dE = 2 * c_quad[0] [min/orbit]; convert to s/yr with P = 18.536328 d
p_orb = 18.536328
dp_dt_s_yr = (2.0 * c_quad[0] * 60.0) * (365.25 / p_orb)
print(f"  N_pri (raw SAP): {n1} | Baseline: {(pri1['t_mid'].max() - pri1['t_mid'].min())/365.25:.2f} yr")
print(f"  dP/dt = {dp_dt_s_yr:+.3f} s/yr | RMS = {np.std(res_quad):.3f} min")
print(f"  chi2_lin = {chi2_lin:.2f} -> chi2_quad = {chi2_quad:.2f} | delta_BIC = {dbic:.1f}")

print("\n=== 2. TRACK 1: TIC 219780464 CORRELATED PRI + SEC ETV ===")
df2 = pd.read_csv(DATA / "track1_TIC219780464_eclipses.csv")
pri2 = df2[df2["type"] == "pri"].copy()
sec2 = df2[df2["type"] == "sec"].copy()
med_pri = pri2.groupby("sector")["oc_min"].median()
med_sec = sec2.groupby("sector")["oc_min"].median()
common = med_pri.index.intersection(med_sec.index)
r_ps = float(np.corrcoef(med_pri.loc[common], med_sec.loc[common])[0, 1])
valid_sap = pri2.dropna(subset=["oc_min", "sap_oc_min"])
r_sap = float(np.corrcoef(valid_sap["oc_min"], valid_sap["sap_oc_min"])[0, 1])
ptp = float(med_pri.max() - med_pri.min())
print(f"  N_pri = {len(pri2)}, N_sec = {len(sec2)} | Sectors = {df2['sector'].nunique()} | Baseline = {(df2['t_mid'].max()-df2['t_mid'].min())/365.25:.2f} yr")
print(f"  Sector-median Pri O-C peak-to-peak: {ptp:.2f} min ({med_pri.min():+.2f} to {med_pri.max():+.2f} min)")
print(f"  Correlated Pri vs Sec sector medians (N={len(common)}): r = {r_ps:+.3f} | PDCSAP vs SAP: r = {r_sap:.3f}")

print("\n=== 3. TRACK 2: TIER-1 DUSTY WHITE DWARF CANDIDATES ===")
wd = pd.read_csv(DATA / "track2_wd_sed_candidates.csv", dtype={"source_id": str})
tier1 = wd[wd["source_id"].isin(["2374394191951328896", "5110808119266287872"])].copy()
for _, r in tier1.iterrows():
    w12 = float(r["w1_cw"]) - float(r["w2_cw"])
    print(f"  {r['WDJname']} (Gaia DR3 {r['source_id']}, d={r['d_pc']:.1f} pc): "
          f"W1={r['w1_cw']:.3f} ({r['chi_W1']:.1f} sigma), W2={r['w2_cw']:.3f} ({r['chi_W2']:.1f} sigma), W1-W2={w12:+.3f}")
