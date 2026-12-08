# Candidate Dusty Planetary Debris-Disk White Dwarfs and Multi-Year TESS Eclipse Timing Systems from Public NASA/ESA Archives

**Author:** Andrei Tsygankov ([ORCID: 0009-0009-5580-494X](https://orcid.org/0009-0009-5580-494X))  
**Date:** December 8, 2026  

---

## Abstract

We present four previously uncatalogued astrophysical candidates identified by cross-mining public NASA and ESA archives across two targeted tracks: (1) mid-infrared excess white dwarfs in `Gaia DR3 x AllWISE / CatWISE2020` vetted with `0.262"/px` DESI Legacy Survey DR10 optical imaging and 10-band spectral energy distribution (SED) fits, and (2) 8-year (`2018-2026`, `Sectors 1-103`) TESS eclipse timing variations (`O - C`) of detached eclipsing binaries from the Villanova TESS EB Catalog. In Track 2, two isolated blue white dwarfs, **`WDJ004034.81-140843.79` (`PB 8461`, `Gaia DR3 2374394191951328896`, `d = 190.2 pc`)** and **`WDJ034906.67-141827.13` (`Gaia DR3 5110808119266287872`, `d = 279.8 pc`)**, exhibit `25-33 sigma` `W2` infrared excesses centered within `0.12"-0.22"` on empty DR10 sky; 10-band SED modeling favors warm circumstellar dust disks (`970 K`, `chi^2 = 4.3`; and `786 K`, `chi^2 = 17.7`) over both pure white dwarfs and `0.10 R_sun` brown/M-dwarf companions (`delta_chi^2 = +54.0` and `+47.8`). In Track 1, **`TIC 404927661` (`HD 38600 / HIP 26841`, `P = 18.536328 d`)** shows a clean raw-`SAP` parabolic period drift **`dP/dt = +1.798 s/yr`** (`delta_BIC = 1520.0`, `RMS = 0.182 min`) over `7.41 yr`, pointing to an inner outer body in a candidate `(2+1)+1` quadruple, while **`TIC 219780464` (`P = 2.000887 d`)** displays a `15.04 min` correlated primary-plus-secondary `O - C` oscillation (`r = +0.772`) over `4.45 yr` with Gaia `RUWE = 2.683` and `ipd_frac_multi_peak = 41%`.

---

## 1. Track 2: Dusty Planetary Debris-Disk White Dwarf Candidates

### 1.1 Selection, Calibration, and Blend Rejection
Starting from `9,130` high-probability Gaia DR3 white dwarfs (`G < 17.5`, `Pwd > 0.90`, `|b| > 15 deg`; Gentile Fusillo et al. 2021), we cross-matched `4,419` AllWISE and `8,041` CatWISE2020 counterparts (`W1_SNR > 7`, `W2_SNR > 5`, `cc_flags = 0000`, `ext_flg = 0`). Calibration benchmarks **`G29-38`** (`chi_W1 = 34.9, chi_W2 = 45.9`) and **`WD 1145+017`** (`chi_W1 = 9.1, chi_W2 = 11.0`, `cw_sep = 0.21"`) were recovered cleanly.

Because background galaxies and faint red stars account for the vast majority of naive WISE excesses around white dwarfs, every candidate was vetted against `30" x 30"` DESI Legacy Survey DR10 (`0.262"/px`) optical cutouts, `unWISE NEO7` W1/W2 centroid measurements, Gaia `RUWE` / `ipd_frac_multi_peak` / `P_QSO` flags, and published dusty WD catalogs (Rocchetto et al. 2015; Rebassa-Mansergas et al. 2019; Xu et al. 2020; Dennihy et al. 2020; Lai et al. 2021; Wang et al. 2023). Three additional candidates (`WDJ0745+5551`, `WDJ2220+2509`, `WDJ1646+3809`) were excluded during vetting due to L/M-dwarf SED degeneracy or `unWISE` W2 neighbor contamination.

### 1.2 Surviving Candidates
1. **`WDJ004034.81-140843.79` (`PB 8461`, `Gaia DR3 2374394191951328896`):**  
   Located at `190.2 pc` (`plx = 5.258 +/- 0.102 mas`, `RUWE = 1.004`, `ipd_frac_multi_peak = 0`, `0` Gaia neighbors within `15"`), this DA white dwarf (Vincent et al. 2024; 6 total SIMBAD catalog references, zero prior infrared/disk publications) shows `W1 = 16.328` (`26.4 sigma`) and `W2 = 15.560` (`33.0 sigma`, `W1 - W2 = +0.768`), aligned to `0.12"` (`W1`) and `0.17"` (`W2`) in `unWISE NEO7`. Across 10 bands (`PS1 DR2 grizy + Gaia G,BP,RP + CatWISE W1,W2`), a `T_wd = 20,736 K` plus `T_dust = 970 K` disk (`L_IR / L_WD = 0.52%`, `R_eff = 0.35 R_sun`) yields `chi^2 = 4.3` (6 dof), strongly outperforming both a pure WD (`chi^2 = 534.6`) and a physical `0.10 R_sun` brown/M-dwarf companion (`chi^2 = 58.3`, `delta_chi^2 = +54.0`). The excess-only absolute magnitude (`M_W1 = 10.30`) and color (`(W1 - W2)_ex = +0.97`) cannot be matched by a single unresolved L or T dwarf.
2. **`WDJ034906.67-141827.13` (`Gaia DR3 5110808119266287872`):**  
   Located at `279.8 pc` (`plx = 3.574 +/- 0.083 mas`, `RUWE = 1.036`, `ipd_frac_multi_peak = 0`, empty DR10 sky inside `r = 6"`), this `T_wd = 23,199 K` white dwarf shows `W1 = 17.068` (`17.2 sigma`) and `W2 = 16.130` (`25.4 sigma`, `W1 - W2 = +0.938`), aligned to `0.22"` (`W1`) and `0.16"` (`W2`). A 10-band fit (`GALEX FUV/NUV + DR10 g,r,z + Gaia + CatWISE`) favors a `786 K` dust disk (`L_IR / L_WD = 0.29%`, `R_eff = 0.57 R_sun`, `chi^2 = 17.7`) over a pure WD (`chi^2 = 282.9`) and a `0.10 R_sun` brown dwarf (`chi^2 = 65.5`, `delta_chi^2 = +47.8`, exceeding a T3-T4 dwarf of equal `W1 - W2` by `~2.7 mag` in `M_W2`).

### 1.3 Observational Caveats
Neither candidate currently has deep near-infrared (`JHK`) photometry or optical/IR spectroscopy to detect photospheric metal lines (`Ca II` H&K, Mg, Fe) or `10 um` silicate emission. On `WDJ0349-1418`, the modest Gaia proper motion (`5.6 mas/yr`) prevents multi-epoch astrometric separation from a hypothetical obscured Type-2 AGN (`P_QSO = 5.3e-10`; chance alignment probability `~2e-7` within `0.16"`). Near-IR `JHK` imaging and blue optical spectroscopy are recommended for definitive confirmation.

---

## 2. Track 1: 8-Year TESS (2018-2026) Eclipse Timing Variations

### 2.1 Sample and Calibration
From `1,570` detached eclipsing binaries in the Villanova TESS EB Catalog (`Morph <= 0.45`, `Tmag < 12.5`, `0.5 <= P <= 25 d`), `417` systems span `>= 4` SPOC sectors across `max_sector - min_sector >= 50` (`Sectors 1-103`). Benchmark controls **`TIC 220397947`** (`corr_ps = +0.940`, `delta_BIC = 3187.2`) and **`TIC 167692429`** (`oc_ptp = 134.9 min`, depth `0.300 -> 0.0176`) validated timing and depth-change extraction. Measuring `325` systems (`>= 5` primary eclipses) and filtering out known Borkovits/Kostov/Zasche triples, off-target blends, and ephemeris aliases yielded two robust unrecorded ETV systems.

### 2.2 `TIC 404927661` (`HD 38600 / HIP 26841`)
- **Parameters:** `Gaia DR3 4659937575150919552`, `Tmag = 8.934`, `d = 328 pc`, `Teff = 7144 K` (Ap/Am primary), `P = 18.536328 d`, eccentric secondary at `phi_sec = 0.2388`, `RUWE = 0.975`, `CROWDSAP = 0.988`. Known to host a wide `10.43"` (`~3420 AU`) co-moving M-dwarf companion (Mugrauer and Michel 2020).
- **Timing Result:** Across 12 sectors (`S1-S98`, `7.41 yr`, `N_pri = 18`), raw `SAP` timings show a clean parabolic increase **`dP/dt = +1.798 s/yr`** (`chi^2_lin = 1546.21 -> chi^2_quad = 23.28`, `delta_BIC = 1520.0`, `RMS = 0.182 min`), after excising a Sector 98 epoch 144 downlink-gap PDCSAP cotrending outlier. Classical + GR apsidal motion (`~0.48 deg/century`) and Applegate convective torques are 2 to 3 orders of magnitude too small, favoring a long-period outer body (`P3 >> 7.4 yr`) nested inside the wide M-dwarf orbit. Because `7.41 yr` spans `< 1` outer cycle and Ap-star variability limits secondary precision, `P3`, `e3`, and `M3 sin i` remain open pending continued timing or RV monitoring.

### 2.3 `TIC 219780464` (`Gaia DR3 1436030527395073280`)
- **Parameters:** `Tmag = 11.649`, `d = 326 pc`, `P = 2.000887 d`, detached grazing eclipses (`0.92%` primary, `0.78%` secondary), `RUWE = 2.683`, `ipd_frac_multi_peak = 41%`, `NSS = 0`.
- **Timing Result:** Across 18 sectors (`S26-S85`, `4.45 yr`), primary (`N = 154`) and secondary (`N = 94`) timings move in phase over `15.04 min` (`-5.14` to `+9.91 min`; sector-median `r = +0.772`, `PDCSAP` vs `SAP` `r = 0.979`). Secondary timings strongly rule out apsidal precession (`chi^2(+LTTE) = 740.8` vs `chi^2(-LTTE) = 3495.9`, `delta_chi^2 = 2755`), and Sector 85 `TPF` difference imaging locks the eclipse onto the target pixel, excluding the `15.8"` (`G = 15.81`) neighbor. Multi-year TESS gaps leave `P3 >= 3.4 yr` and `M3 sin i` degenerate, and Gaia's `41%` multi-peak flag warrants speckle/AO imaging and RV follow-up.

---

## References

- Dennihy, E., et al. (2020). Five new polluted white dwarfs with infrared excesses. *ApJ*, 891, 97.
- Gentile Fusillo, N. P., et al. (2021). A catalogue of white dwarfs in Gaia EDR3. *MNRAS*, 508, 3877-3896.
- Lai, S., et al. (2021). Infrared excesses around white dwarfs in Gaia EDR3. *ApJ*, 920, 156.
- Mugrauer, M., and Michel, K.-U. (2020). Gaia search for stellar companions of TESS objects of interest. *AN*, 341, 996.
- Prsa, A., et al. (2022). TESS Eclipsing Binary Stars. I. Short-cadence observations of 4584 eclipsing binaries in Sectors 1-26. *ApJS*, 258, 16.
- Vincent, O., et al. (2024). Classification and parameterization of Gaia DR3 XP white dwarfs. *A&A*, 682, A5.
- Xu, S., et al. (2020). Infrared excesses around white dwarfs in the Gaia era. *ApJ*, 902, 127.
