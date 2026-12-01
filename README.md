# Decadal Shifts and Demographic Disparities in U.S. State-Level Stroke Mortality (CDC NVSS, 2015–2024)

**Author:** Muhammad Usman Ahmad  
**Affiliation:** Shihezi University (石河子大学), Shihezi, Xinjiang, China  
**Contact:** `20203114024@stu.shzu.edu.cn` · `dr.m.usman.ahmad@gmail.com`  
**Repository:** `https://github.com/itzosmann/us-stroke-mortality-cdc-nvss-2015-2024`

## Overview

This repository archives the reproducible Python analysis pipeline, harmonized state-stratum datasets, and STROBE checklist examining U.S. adult (aged ≥ 35 years) stroke age-adjusted mortality rates (`AAMR` per `100,000`) across **seven sequential 3-year CDC National Vital Statistics System (NVSS) surveillance releases (`2015–2024`, `5,112` jurisdiction-strata)** via the `data.cdc.gov` Socrata Open Data API.

## CDC Socrata Dataset Identifiers Analyzed

| 3-Year Release Window | Midpoint Year | Socrata Dataset ID | State-Strata Records |
|---|---:|---|---:|
| `2015–2017` | 2016 | `v246-z5tb` | Included |
| `2016–2018` | 2017 | `tqwu-4a7k` | Included |
| `2017–2019` | 2018 | `ua33-yiiu` | Included |
| `2018–2020` | 2019 | `g5fg-bgtw` | Included |
| `2019–2021` | 2020 | `vutr-sfkh` | Included (introduced Asian vs. NHPI race split) |
| `2021–2023` | 2022 | `cpdh-8cna` | Included |
| `2022–2024` | 2023 | `y5ii-knwc` | Included (Connecticut omitted in CDC release) |

## Principal Findings & Epidemiologic Harmonization Notes

- **Paired Longitudinal Trajectory (`n = 50` common jurisdictions excluding CT):** Mean state AAMR surged `+1.99%` from pre-pandemic baseline (`72.89` in `2015–2017`) to the COVID-19 pandemic window (`74.34` in `2019–2021`, paired `p = 0.046`) and remained elevated at `73.94` in `2022–2024` (`+1.44%` net above baseline, `p = 0.361`).
- **Stroke Belt & Emergent Non-Belt Surges (`2022–2024`):** Eleven traditional Stroke Belt states (`AL, AR, GA, IN, KY, LA, MS, NC, SC, TN, VA`) averaged `88.77` vs. `69.76` per `100,000` across non-Belt jurisdictions (`Welch t = 5.93`, `p < 0.0001`), while non-southern surges pushed **Delaware (#1 at `118.8`, `+43.7%`)**, Florida (`+20.2%`), Oregon (`+17.3%`), and Michigan (`+16.7%`) upward.
- **Widening Racial Disparity & NHPI Burden:** Black-to-White mean state AAMR ratio increased from `1.42` (`99.18` vs. `69.90`) in `2015–2017` to `1.48` (`106.16` vs. `71.61`) in `2022–2024`, while post-split NHPI adults experienced the highest mean state burden (`125.09`, `n = 8` reporting states).

## Repository Contents

```text
.
├── LICENSE
├── README.md
├── requirements.txt
├── checklists/
│   └── reporting_checklist_STROBE.md
├── data/
│   ├── cdc_stroke_state_2015_2024.csv
│   ├── state_disparities_2022_2024.csv
│   ├── summary_stats.json
│   └── temporal_trends_by_group.csv
└── scripts/
    └── analyze_cdc_stroke_mortality.py
```

## Reproducibility Usage

```bash
pip install -r requirements.txt

# 1. Verify and summarize the 5,112-row harmonized CDC snapshot
python3 scripts/analyze_cdc_stroke_mortality.py --from-snapshot

# 2. (Optional) Re-fetch all 7 releases live from data.cdc.gov
python3 scripts/analyze_cdc_stroke_mortality.py --live
```

## License

Code is licensed under the **MIT License** ([LICENSE](LICENSE)). Derived aggregate summaries are shared under **CC BY 4.0**; underlying vital statistics derive from public-domain CDC NVSS releases.
