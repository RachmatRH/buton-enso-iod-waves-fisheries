# Rainfall, waves and the timing of small-scale fisheries on Buton Island, Indonesia

Code for an analysis of how the El Niño–Southern Oscillation (ENSO) and the Indian Ocean Dipole (IOD) relate to rainfall and sea state around Buton Island, 1995–2024, and what can be predicted from fixed issue dates.

Status: manuscript in preparation. Script comments and file names are in Indonesian.

## Contents

| Folder | What it holds |
|---|---|
| `python/` | Analysis and figures used in the manuscript |
| `R/` | The same analysis and figures, written independently in R as a check |
| `R_peta_Gambar_1/` | Map of the study area and the two ERA5 wave cells |
| `data/mentah/` | Input data that are publicly available |
| `data/turunan/` | Derived statistics that contain no restricted values |

| Script | Purpose |
|---|---|
| `python/01_unduh_data_publik.py` | Downloads the public data again (optional) |
| `python/02_analisis.py` | Climatology, trends, lags, partial correlations, prediction skill |
| `python/03_gambar.py` | Figures 2–7 |
| `python/04_uji_ketahanan.py` | Robustness checks and effective sample sizes |
| `python/05_uji_sel_tetangga.py` | Share of land in the wave cells around the island, and the wave analysis repeated at three neighboring cells |
| `python/06_uji_hari_dan_jeda.py` | Year-to-year stability of the rough season, index effects in rough-sea days, rainfall–wave correlations, and skill with index data one month late |
| `python/07_uji_stabilitas.py` | Partial correlations in two halves of the record, permutation tests with Benjamini–Hochberg adjustment for the 36 skill scores, split-sample skill, and effects at wave thresholds of 0.75 and 1.25 m |
| `R/01_analisis.R`, `R/02_gambar.R` | Analysis and Figures 2–7 in R |
| `R_peta_Gambar_1/peta_sel_gelombang.R` | Figure 1 |

## How to run

Python, from the main folder:

    pip install -r python/requirements.txt
    python python/02_analisis.py
    python python/03_gambar.py
    python python/04_uji_ketahanan.py
    python python/06_uji_hari_dan_jeda.py
    python python/07_uji_stabilitas.py

R, from the main folder (needs `ggplot2` and `patchwork`):

    Rscript R/01_analisis.R
    Rscript R/02_gambar.R

Figure 1 (needs `ggplot2`, `patchwork` and `ragg`): set `R_peta_Gambar_1` as the working directory and run `peta_sel_gelombang.R`. This script and `python/05_uji_sel_tetangga.py` run without any restricted data.

**The other scripts stop with a missing-file error unless the restricted files below are placed in `data/mentah/`.**

## Data included

| File | Content | Source |
|---|---|---|
| `gelombang_harian_ERA5_m.csv` | Daily mean and maximum significant wave height (m), cells at 5.5°S, 123.5°E and 6.0°S, 123.0°E | ERA5, through the Open-Meteo marine archive |
| `gelombang_harian_ERA5_sel_tetangga_m.csv` | The same for three neighboring cells: `ne` 5.0°S, 123.5°E; `sw` 6.0°S, 122.5°E; `se` 6.0°S, 123.5°E | ERA5, through the Open-Meteo marine archive |
| `angin10m_NCEP_DOE_R2.csv` | Monthly 10 m wind components (m/s) | NCEP–DOE Reanalysis 2, NOAA PSL |
| `sst_OISST_C.csv` | Monthly sea surface temperature (°C), mean of 5.0–6.25°S, 123–124°E | NOAA OISST v2.1 |
| `nino34_anomali_NOAA_PSL.csv` | Niño-3.4 anomaly, HadISST1.1 | NOAA PSL |
| `dmi_NOAA_PSL.csv` | Dipole Mode Index, HadISST1.1 | NOAA PSL |
| `R_peta_Gambar_1/data/*.csv` | Coastlines | GSHHG (Wessel and Smith, 1996, https://doi.org/10.1029/96JB00104) |

Each source keeps its own terms of use.

## Data not included

| File expected in `data/mentah/` | Columns | Why it is left out |
|---|---|---|
| `hujan_bulanan_BMKG_Betoambari_mm.csv` | `year`, `Jan` … `Dec` (mm) | Held by BMKG; request it from https://dataonline.bmkg.go.id |
| `cek_gelombang_BMKG_vs_ERA5_bulanan_m.csv` | `date`, `BMKG_east`, `BMKG_south`, `file`, `ERA5_east`, `ERA5_south` | Contains BMKG wave fields |
| `survei_60_nelayan_jumlah_jawaban.csv` | `item`, `no_rarely`, `sometimes`, `yes_often` | Survey counts; available on reasonable request |
| `bulan_laporan_masyarakat.csv` | `source`, `month` | Taken from interviews and focus groups |

Derived files that contain rainfall amounts are left out for the same reason.

## Methods in brief

- Seasons: DJF (dated by January), MAM, JJA, SON.
- Rough-sea day: daily maximum significant wave height of at least 1.0 m.
- ENSO and IOD effects are separated with partial correlations; p-values are adjusted with the Benjamini–Hochberg procedure, separately for rainfall and marine variables.
- Prediction skill: leave-one-year-out mean-square skill score against climatology, with 5,000 bootstrap samples of years.

## Use of AI

The code was written with the assistance of Claude (Opus 5.6, Anthropic).

## License

The code is released under the MIT License (see `LICENSE`). The license does not cover the third-party data in `data/mentah/` and `R_peta_Gambar_1/data/`, which keep the terms of their original sources.
