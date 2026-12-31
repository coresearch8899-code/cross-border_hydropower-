# Thai-Lao hydropower imports and shared drought

Code, processed data and results for the article "When cross-border hydropower imports fail to hedge drought risk: Empirical evidence from Thailand's electricity trade" by Thanapon Saengsuwan (prepared for submission to *Energy Policy*).

## Contents
| Folder / file | Content |
|---|---|
| code/ | Analysis scripts (Python) |
| data/ | Processed data and results; data/reference/ holds the reference results |
| raw/ | Input files from public sources (SOURCES.csv) |
| figures/ | Figures 1-4 (PDF and PNG) |
| run_all.py, run_log.txt | Runs the analysis and checks it; log of the last run |
| SOURCES.csv | Address, licence and SHA-256 of each raw file |
| LICENSE, LICENSE-DATA.md | Licences of the code and of the data |
| CITATION.cff | Citation metadata |

## Reproduce
```
python -m venv .venv
.venv\Scripts\activate        (Linux/macOS: source .venv/bin/activate)
pip install -r requirements.txt
python run_all.py
```

Python 3.11 or later. `pip install -r requirements.txt`, then `python run_all.py` (about two minutes, no download needed).
run_all.py runs 02b to 10 and the figures, and compares every value in data/*.json with the shipped copy in data/reference/. The log of the last run is run_log.txt.

## Scripts
| Script | What it does | Output | Needs a download first |
|---|---|---|---|
| 00_eppo_download.py | EPPO tables | raw/eppo/ | reads eppo.go.th |
| 01_rain.py | ERA5 rainfall by area | raw/rain_daily.csv | reads the Open-Meteo archive on Amazon S3 |
| 01b_rain_checks.py | CHIRPS box means; GSOD station reports | raw/chirps_monthly.csv, raw/gsod_daily.csv | reads NOAA CoastWatch and NCEI |
| 01c_gauge_grids.py | PREC/L and GPCC box means | raw/precl_monthly.csv, raw/gpcc_monthly.csv | reads the IRI Data Library |
| 02_panel.py | EPPO tables | data/eppo_monthly.csv | files from 00_eppo_download.py |
| 02b_hongsa.py | Metered flows of Hongsa, Malaysia and the Lao grid 2023-2024; checks years, duplicates and hours covered | data/hongsa_metered_monthly.csv, metered_coverage.json | files included in raw/bunnak/ |
| 03_dataset.py | Separates Lao hydropower from Hongsa; adds capacity and rainfall | data/monthly_panel.csv, annual_panel.csv | |
| 04_robust.py | Table 2, Table S7, placebo, response ratios | data/results.json | |
| 05_annual_joint.py | Shared drought and annual checks (Table S4) | data/joint.json | |
| 06_derived.py | Shares, gas, CO2 | data/derived.json | |
| 08_uncertainty.py | Table 3, Tables S2, S3 (checks), S6, S8, S9, S10 | data/uncertainty.json | |
| 09_rain_quality.py | Table S5; other rainfall sources in Tables S7 and S8 | data/rain_quality.json | |
| 10_portfolio.py | Table 4, Tables S11 and S12 (common period 1992-2016) | data/portfolio.json | |
| 07_figures.py | Figures 1-4 (run last) | figures/ | |

SOURCES.csv lists each raw file with its address, licence or terms, and SHA-256.

EPPO tables: the six .xls files are not redistributed. To rebuild data/eppo_monthly.csv from the source:
1. `python code/00_eppo_download.py` downloads them to raw/eppo/ and checks each against the SHA-256 of the version used (T05_02_01, T05_02_01-1, T05_02_02, T05_02_02-1, T05_05_01, T05_05_02). They can also be saved by hand from https://www.eppo.go.th/energy-statistics/electricity-statistic/ (Tables 5.2-1, 5.2-1M, 5.2-2, 5.2-2M, 5.5-1, 5.5-2).
2. `python run_all.py` then runs 02_panel.py first.
On 27 December 2026 this reproduced all 490 months and 23 columns exactly. Monthly imports and exports also equal the open CSV files of EPPO (https://catalog.eppo.go.th/dataset/dataset_11_38 and dataset_11_39) for March 2011-September 2026.
EPPO updates the tables, so a later download can differ.

EGAT data: data/egat_annual.csv was transcribed from the EGAT annual reports 2008-2025. data/egat_sources.csv gives the report, PDF page and link for every value.
Rule: the value for a year is the one printed in the report of the following year, so that later revisions by EGAT are included; the values for 2025 come from the 2025 report. The only exception is ipp_coal_mt for 2016, because the 2017 report shows domestic and overseas producers together. Where a revision changed a value, the note column gives the first published one. All values were compared with the reports on 27 December 2026.
Import totals agree with EPPO within 0.9% in 2011-2025 (Table S2). In 2008-2010, outside the sample, they differ by 24 to 151 GWh.

Units: GWh, MW, million cubic metres (mcm), million tonnes (mt). Rainfall in mm.
Assumptions: Hongsa output for 2015 and 2026, and its spread over months, are assumed. See Table S3 of the supplement.
Licence: code MIT, processed data CC BY 4.0, see LICENSE and LICENSE-DATA.md. Files in raw/ keep the terms of their providers (SOURCES.csv).
In the data files, lao_hydro is the Lao hydropower import proxy: purchases from Lao PDR minus estimated Hongsa output. It includes purchases from the domestic Lao grid.
The predictions in Table S10 are conditional on observed rainfall. They are not forecasts.

## Citation
See CITATION.cff.
