# Astra TESS-Gaia: Candidate Dusty Planetary Debris-Disk White Dwarfs and Multi-Year TESS Eclipse Timing Systems

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24966646.svg)](https://doi.org/10.5281/zenodo.24966646)

**Author:** Andrei Tsygankov ([ORCID: 0009-0009-5580-494X](https://orcid.org/0009-0009-5580-494X))  
**Archival DOI:** [`10.5281/zenodo.24966646`](https://doi.org/10.5281/zenodo.24966646)  
**Release Date:** `2026-12-08`  
**Code License:** MIT (`scripts/`)  
**Text, Plates & Summary Data License:** CC BY 4.0 (`paper/`, `plates/`, `data/`)  
**Upstream Archives:** NASA TESS (`MAST`, Sectors 1-103, 2018-2026), ESA `Gaia DR3`, NASA `AllWISE` / `CatWISE2020`, `unWISE NEO7`, DESI Legacy Survey `DR10`, Pan-STARRS `DR2`, and `GALEX`

---

## Overview

This repository documents four previously uncatalogued astrophysical candidates identified across two cross-catalog data-mining workflows on public NASA and ESA archives:

1. **Mid-Infrared Excess White Dwarfs (`Gaia DR3` x `CatWISE2020` x `DESI DR10`):** Screening `9,130` high-probability Gaia DR3 white dwarfs (`G < 17.5`, `Pwd > 0.90`, `|b| > 15 deg`) against mid-infrared `W1/W2` photometry, `0.262"/px` DESI Legacy Survey DR10 optical imaging, `unWISE NEO7` centroid checks, and 10-band spectral energy distribution (SED) modeling isolates **two unblended dusty planetary debris-disk candidates** absent from published infrared-excess catalogs.
2. **8-Year TESS Eclipse Timing Variations (`2018-2026`, `Sectors 1-103`):** Extending detached eclipsing binaries from the Villanova TESS EB Catalog (`Prsa et al. 2022`) across the full multi-year TESS Extended Mission 2 baseline identifies **two previously unreported dynamical timing systems** exhibiting high-significance nonlinear `O - C` variations verified in raw `SAP` flux and pixel-level `TPF` difference images.

All four objects are presented transparently as **photometric and timing candidates** requiring spectroscopic or high-contrast imaging follow-up for final physical confirmation.

---

## Summary of Candidates

### Part I: Unblended Dusty Debris-Disk White Dwarf Candidates

| Parameter | `WDJ004034.81-140843.79` (`PB 8461`) | `WDJ034906.67-141827.13` |
| :--- | :---: | :---: |
| **Gaia DR3 `source_id`** | `2374394191951328896` | `5110808119266287872` |
| **ICRS (RA, Dec) [deg]** | `10.145053, -14.145449` | `57.277798, -14.307561` |
| **Distance [pc] / `RUWE`** | `190.2 pc` / `1.004` | `279.8 pc` / `1.036` |
| **CatWISE2020 `W1 / W2 / W1-W2`** | `16.328 / 15.560 / +0.768` | `17.068 / 16.130 / +0.938` |
| **IR Excess `(chi_W1, chi_W2)`** | `(26.4 sigma, 33.0 sigma)` | `(17.2 sigma, 25.4 sigma)` |
| **unWISE Centroid Offset `(W1, W2)`** | `(0.12", 0.17")` | `(0.22", 0.16")` |
| **10-Band SED `T_wd / T_dust`** | `20,736 K / 970 K` (`L_IR/L_WD = 0.52%`) | `23,199 K / 786 K` (`L_IR/L_WD = 0.29%`) |
| **SED `chi^2` (Pure WD / `0.1 R_sun` BD / WD+Dust)** | `534.6 / 58.3 / 4.3` (`dChi2_BD = +54.0`) | `282.9 / 65.5 / 17.7` (`dChi2_BD = +47.8`) |
| **Prior IR-Excess / Disk Literature** | `0` (SIMBAD `PB 8461`: 6 Gaia WD catalog refs only) | `0` (Gaia WD catalogs only) |

![Unblended dusty white dwarf candidates](plates/plate_track2_tier1_dust_WDs.png)

### Part II: Multi-Year TESS Eclipse Timing Variation (ETV) Candidates

1. **`TIC 404927661` (`HD 38600 / HIP 26841`, `Tmag = 8.93`, `P = 18.536328 d`, `d = 328 pc`):**  
   Across 12 SPOC sectors (`S1-S98`, `7.41 yr`, `N_pri = 18` raw `SAP` eclipses), primary eclipse timings follow a smooth parabolic period increase **`dP/dt = +1.798 s/yr`** (`chi2_lin = 1546.21 -> chi2_quad = 23.28`, **`delta_BIC = 1520.0`**, `RMS = 0.182 min`). Classical tidal + GR apsidal precession (`~0.48 deg/century`) and Applegate convective torques are 2 to 3 orders of magnitude too weak for an `18.5 d` Ap/F0 binary, pointing to a long-period outer body (`P3 > 7.4 yr`) nested interior to the known `10.43"` wide M-dwarf companion (Mugrauer and Michel 2020), making the system a candidate `(2+1)+1` quadruple.

![TIC 404927661 8-year SAP parabolic ETV](plates/plate_track1_TIC404927661.png)

2. **`TIC 219780464` (`Gaia DR3 1436030527395073280`, `Tmag = 11.65`, `P = 2.000887 d`, `d = 326 pc`):**  
   Across 18 SPOC sectors (`S26-S85`, `4.45 yr`, `N_pri = 154`, `N_sec = 94`), primary and secondary eclipse midpoints swing **in phase** over a **`15.04 min`** peak-to-peak excursion (`-5.14` to `+9.91 min`; sector-median Pearson `r = +0.772`; `PDCSAP` vs `SAP` `r = 0.979`). Secondary timings independently rule out apsidal precession in favor of barycentric light-travel time motion (`delta_chi2 = 2755`), while `S85` pixel-level `TPF` difference imaging localizes the eclipse squarely on the target pixel. Gaia DR3 independently flags `RUWE = 2.683` and `ipd_frac_multi_peak = 41%`, consistent with a resolved `~0.1"-0.5"` outer companion requiring AO/RV follow-up to break the `P3 >= 3.4 yr` gap degeneracy.

![TIC 219780464 correlated Pri+Sec ETV](plates/plate_track1_TIC219780464.png)

---

## Calibration Controls and Rejection Log

Both pipelines were calibrated end-to-end on published benchmarks prior to blind screening:
- **Track 2 Dusty WD Controls:** `G29-38` (`chi_W1 = 34.9, chi_W2 = 45.9`) and `WD 1145+017` (`chi_W1 = 9.1, chi_W2 = 11.0`, `cw_sep = 0.21"`).
- **Track 1 ETV Controls:** `TIC 220397947` (`corr_ps = +0.940`, `delta_BIC = 3187.2`) and `TIC 167692429` (`oc_ptp = 134.9 min`, primary depth `0.300 -> 0.0176`).

Three additional infrared-excess white dwarfs (`WDJ0745+5551`, `WDJ2220+2509`, `WDJ1646+3809`) were rejected during visual and statistical vetting due to L/M-dwarf degeneracy or `unWISE` neighbor blends, and 16 Track 1 hits were excluded as known triples, off-target blends, or ephemeris aliases. Full details and recommended follow-up observations are documented in [`paper/preprint.md`](paper/preprint.md).

---

## Reproducing Locally

```bash
pip install -r requirements.txt

# Verify core ETV and dusty-WD numbers directly on committed CSVs:
python scripts/verify_discoveries.py
```

---

## Repository Contents

```text
astra-tess-gaia/
├── README.md
├── CITATION.cff
├── .zenodo.json
├── LICENSE
├── requirements.txt
├── paper/
│   └── preprint.md                           # Full methods, tables, caveats, and references
├── plates/
│   ├── plate_track2_tier1_dust_WDs.png       # DR10 + unWISE cutouts & 10-band SED fits
│   ├── plate_track1_TIC404927661.png         # 7.41-yr SAP/PDCSAP parabolic ETV & TPF check
│   └── plate_track1_TIC219780464.png         # 4.45-yr correlated Pri+Sec ETV & TPF check
├── data/
│   ├── track1_TIC404927661_eclipses.csv      # Measured eclipse midpoints (S1-S98)
│   ├── track1_TIC219780464_eclipses.csv      # Measured eclipse midpoints (S26-S85)
│   └── track2_wd_sed_candidates.csv          # Photometry and CatWISE excess summary
└── scripts/
    ├── verify_discoveries.py                 # Standalone verification on data/
    ├── track1_etv_survey.py                  # Multi-year TESS ETV extraction pipeline
    └── track2_sed_model.py                   # Multi-band WD + Dust vs BD SED fitter
```

---

## Citation

```bibtex
@misc{tsygankov2026astra,
  author       = {Tsygankov, Andrei},
  title        = {Astra TESS-Gaia: Candidate Dusty Planetary Debris-Disk White Dwarfs and Multi-Year TESS Eclipse Timing Systems},
  year         = {2026},
  month        = dec,
  publisher    = {GitHub / Zenodo},
  doi          = {10.5281/zenodo.24966646},
  url          = {https://doi.org/10.5281/zenodo.24966646}
}
```
