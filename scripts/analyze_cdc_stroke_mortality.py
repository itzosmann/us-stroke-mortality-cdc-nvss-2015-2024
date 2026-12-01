#!/usr/bin/env python3
"""Reproducible CDC NVSS state-level adult stroke mortality analysis (2015-2024)."""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import time
from typing import Any
import urllib.parse
import urllib.request

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"

CDC_DATASETS: list[tuple[str, str, int]] = [
    ("v246-z5tb", "2015-2017", 2016),
    ("tqwu-4a7k", "2016-2018", 2017),
    ("ua33-yiiu", "2017-2019", 2018),
    ("g5fg-bgtw", "2018-2020", 2019),
    ("vutr-sfkh", "2019-2021", 2020),
    ("cpdh-8cna", "2021-2023", 2022),
    ("y5ii-knwc", "2022-2024", 2023),
]

US_51 = {
    "AL", "AK", "AZ", "AR", "CA", "CO", "CT", "DE", "DC", "FL", "GA", "HI", "ID",
    "IL", "IN", "IA", "KS", "KY", "LA", "ME", "MD", "MA", "MI", "MN", "MS", "MO",
    "MT", "NE", "NV", "NH", "NJ", "NM", "NY", "NC", "ND", "OH", "OK", "OR", "PA",
    "RI", "SC", "SD", "TN", "TX", "UT", "VT", "VA", "WA", "WV", "WI", "WY",
}

STROKE_BELT = {"AL", "AR", "GA", "IN", "KY", "LA", "MS", "NC", "SC", "TN", "VA"}


def welch_t_test(x: list[float], y: list[float]) -> tuple[float, float]:
    """Return (t_stat, normal-approx two-sided p_value) for independent samples."""
    arr1 = np.asarray(x, dtype=np.float64)
    arr2 = np.asarray(y, dtype=np.float64)
    if len(arr1) < 2 or len(arr2) < 2:
        return 0.0, 1.0
    se = math.sqrt(float(np.var(arr1, ddof=1)) / len(arr1) + float(np.var(arr2, ddof=1)) / len(arr2))
    if se <= 0:
        return 0.0, 1.0
    t_stat = float((np.mean(arr1) - np.mean(arr2)) / se)
    p_val = math.erfc(abs(t_stat) / math.sqrt(2.0))
    return round(t_stat, 3), float(p_val)


def paired_t_test(before: list[float], after: list[float]) -> tuple[float, float]:
    """Return (t_stat, normal-approx two-sided p_value) for paired observations."""
    diffs = np.asarray(after, dtype=np.float64) - np.asarray(before, dtype=np.float64)
    if len(diffs) < 2:
        return 0.0, 1.0
    sd = float(np.std(diffs, ddof=1))
    if sd <= 0:
        return 0.0, 1.0
    se = sd / math.sqrt(len(diffs))
    t_stat = float(np.mean(diffs) / se)
    p_val = math.erfc(abs(t_stat) / math.sqrt(2.0))
    return round(t_stat, 3), float(p_val)


def fmt_p(p: float) -> str:
    """Format p-value consistently."""
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def _fetch_live_rows() -> list[dict[str, Any]]:
    all_rows: list[dict[str, Any]] = []
    for ds_id, period, mid_year in CDC_DATASETS:
        qs = urllib.parse.urlencode({"$where": "geographiclevel='State'", "$limit": 50000})
        url = f"https://data.cdc.gov/resource/{ds_id}.json?{qs}"
        req = urllib.request.Request(url, headers={"User-Agent": "us-stroke-mortality-cdc-nvss/1.0"})
        time.sleep(0.20)
        with urllib.request.urlopen(req, timeout=30.0) as resp:
            rows = json.loads(resp.read().decode("utf-8"))
        count_p = 0
        for r in rows:
            abbr = str(r.get("locationabbr") or "").strip().upper()
            if abbr not in US_51:
                continue
            try:
                val = float(r.get("data_value"))
            except (TypeError, ValueError):
                continue
            if val <= 0:
                continue
            count_p += 1
            all_rows.append({
                "dataset_id": ds_id,
                "period": period,
                "mid_year": mid_year,
                "state_abbr": abbr,
                "state_name": str(r.get("locationdesc") or abbr).strip(),
                "sex": str(r.get("stratification1") or "").strip(),
                "race_ethnicity": str(r.get("stratification2") or "").strip(),
                "aamr": round(val, 2),
            })
        print(f"  CDC {ds_id} ({period}): {count_p} state-stratum records")
    return all_rows


def _load_snapshot_rows() -> list[dict[str, Any]]:
    with (DATA_DIR / "cdc_stroke_state_2015_2024.csv").open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out: list[dict[str, Any]] = []
    for r in rows:
        out.append({
            "dataset_id": r["dataset_id"],
            "period": r["period"],
            "mid_year": int(r["mid_year"]),
            "state_abbr": r["state_abbr"],
            "state_name": r["state_name"],
            "sex": r["sex"],
            "race_ethnicity": r["race_ethnicity"],
            "aamr": float(r["aamr_per_100k"]),
        })
    return out


def _compute_outputs(all_rows: list[dict[str, Any]], now_str: str) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    race_labels = sorted({r["race_ethnicity"] for r in all_rows if r["sex"] == "Overall"})
    sex_labels = sorted({r["sex"] for r in all_rows if r["race_ethnicity"] == "Overall"})

    trend_rows: list[dict[str, Any]] = []
    for _, period, mid_year in CDC_DATASETS:
        p_rows = [r for r in all_rows if r["period"] == period]
        for s_lbl in sex_labels:
            vals = [r["aamr"] for r in p_rows if r["sex"] == s_lbl and r["race_ethnicity"] == "Overall"]
            if vals:
                arr = np.asarray(vals, dtype=np.float64)
                trend_rows.append({
                    "period": period, "mid_year": mid_year,
                    "dimension": "Sex", "group": s_lbl, "n_states": len(vals),
                    "mean_aamr": round(float(np.mean(arr)), 2),
                    "sd_aamr": round(float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0, 2),
                    "median_aamr": round(float(np.median(arr)), 2),
                    "iqr_low": round(float(np.percentile(arr, 25)), 2),
                    "iqr_high": round(float(np.percentile(arr, 75)), 2),
                })
        for r_lbl in race_labels:
            if r_lbl == "Overall":
                continue
            vals = [r["aamr"] for r in p_rows if r["sex"] == "Overall" and r["race_ethnicity"] == r_lbl]
            if vals:
                arr = np.asarray(vals, dtype=np.float64)
                trend_rows.append({
                    "period": period, "mid_year": mid_year,
                    "dimension": "Race/Ethnicity", "group": r_lbl, "n_states": len(vals),
                    "mean_aamr": round(float(np.mean(arr)), 2),
                    "sd_aamr": round(float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0, 2),
                    "median_aamr": round(float(np.median(arr)), 2),
                    "iqr_low": round(float(np.percentile(arr, 25)), 2),
                    "iqr_high": round(float(np.percentile(arr, 75)), 2),
                })

    def _overall_map(period_name: str) -> dict[str, dict[str, Any]]:
        return {
            r["state_abbr"]: r
            for r in all_rows
            if r["period"] == period_name and r["sex"] == "Overall" and r["race_ethnicity"] == "Overall"
        }

    m_pre = _overall_map("2015-2017")
    m_cov = _overall_map("2019-2021")
    m_post = _overall_map("2022-2024")
    common_states = sorted(set(m_pre) & set(m_cov) & set(m_post))

    pre_vals = [m_pre[s]["aamr"] for s in common_states]
    cov_vals = [m_cov[s]["aamr"] for s in common_states]
    post_vals = [m_post[s]["aamr"] for s in common_states]

    _, p_precov = paired_t_test(pre_vals, cov_vals)
    _, p_prepost = paired_t_test(pre_vals, post_vals)
    _, p_covpost = paired_t_test(cov_vals, post_vals)

    mean_pre = round(float(np.mean(pre_vals)), 2)
    mean_cov = round(float(np.mean(cov_vals)), 2)
    mean_post = round(float(np.mean(post_vals)), 2)
    pct_surge = round(100.0 * (mean_cov - mean_pre) / mean_pre, 2)
    pct_net = round(100.0 * (mean_post - mean_pre) / mean_pre, 2)

    belt_vals = [m_post[s]["aamr"] for s in common_states if s in STROKE_BELT]
    nonbelt_vals = [m_post[s]["aamr"] for s in common_states if s not in STROKE_BELT]
    t_belt, p_belt = welch_t_test(belt_vals, nonbelt_vals)
    mean_belt = round(float(np.mean(belt_vals)), 2)
    mean_nonbelt = round(float(np.mean(nonbelt_vals)), 2)

    def _group_mean(period_name: str, race: str) -> float:
        vals = [r["aamr"] for r in all_rows if r["period"] == period_name and r["sex"] == "Overall" and r["race_ethnicity"] == race]
        return round(float(np.mean(vals)), 2) if vals else 0.0

    blk_pre, wht_pre = _group_mean("2015-2017", "Black"), _group_mean("2015-2017", "White")
    blk_post, wht_post = _group_mean("2022-2024", "Black"), _group_mean("2022-2024", "White")

    state_disp = []
    for s in common_states:
        state_disp.append({
            "state_abbr": s,
            "state_name": m_post[s]["state_name"],
            "stroke_belt": s in STROKE_BELT,
            "aamr_2015_2017": m_pre[s]["aamr"],
            "aamr_2019_2021": m_cov[s]["aamr"],
            "aamr_2022_2024": m_post[s]["aamr"],
            "pct_change_2015_to_2024": round(100.0 * (m_post[s]["aamr"] - m_pre[s]["aamr"]) / m_pre[s]["aamr"], 2),
        })
    state_disp.sort(key=lambda x: x["aamr_2022_2024"], reverse=True)

    summary = {
        "generated_utc": now_str,
        "total_records": len(all_rows),
        "n_jurisdictions": len(common_states),
        "overall_mean_2015_2017": mean_pre,
        "overall_mean_2019_2021": mean_cov,
        "overall_mean_2022_2024": mean_post,
        "pct_surge_pre_to_covid": pct_surge,
        "p_pre_to_covid": p_precov,
        "pct_net_pre_to_post": pct_net,
        "p_pre_to_post": p_prepost,
        "p_covid_to_post": p_covpost,
        "stroke_belt_mean_2022_2024": mean_belt,
        "non_stroke_belt_mean_2022_2024": mean_nonbelt,
        "stroke_belt_p": p_belt,
        "stroke_belt_t": t_belt,
        "black_aamr_2015_2017": blk_pre,
        "white_aamr_2015_2017": wht_pre,
        "bw_ratio_2015_2017": round(blk_pre / wht_pre, 2) if wht_pre else 0.0,
        "black_aamr_2022_2024": blk_post,
        "white_aamr_2022_2024": wht_post,
        "bw_ratio_2022_2024": round(blk_post / wht_post, 2) if wht_post else 0.0,
    }
    return trend_rows, state_disp, summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze CDC NVSS U.S. stroke mortality (2015-2024).")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--from-snapshot", action="store_true", default=True, help="Verify and summarize local CDC CSV snapshot (default)")
    mode.add_argument("--live", action="store_true", help="Refresh all 7 datasets from live data.cdc.gov Socrata API")
    args = parser.parse_args()

    if args.live:
        now_str = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        all_rows = _fetch_live_rows()
        trend_rows, state_disp, summary = _compute_outputs(all_rows, now_str)
        DATA_DIR.mkdir(parents=True, exist_ok=True)
        with (DATA_DIR / "cdc_stroke_state_2015_2024.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["dataset_id", "period", "mid_year", "state_abbr", "state_name", "sex", "race_ethnicity", "aamr_per_100k"])
            for r in all_rows:
                w.writerow([r["dataset_id"], r["period"], r["mid_year"], r["state_abbr"], r["state_name"], r["sex"], r["race_ethnicity"], r["aamr"]])
        with (DATA_DIR / "temporal_trends_by_group.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["period", "mid_year", "dimension", "group", "n_states", "mean_aamr", "sd_aamr", "median_aamr", "iqr_low", "iqr_high"])
            for t in trend_rows:
                w.writerow([t["period"], t["mid_year"], t["dimension"], t["group"], t["n_states"], t["mean_aamr"], t["sd_aamr"], t["median_aamr"], t["iqr_low"], t["iqr_high"]])
        with (DATA_DIR / "state_disparities_2022_2024.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["rank", "state_abbr", "state_name", "stroke_belt", "aamr_2015_2017", "aamr_2019_2021", "aamr_2022_2024", "pct_change_2015_to_2024"])
            for idx, sd in enumerate(state_disp, 1):
                w.writerow([idx, sd["state_abbr"], sd["state_name"], sd["stroke_belt"], sd["aamr_2015_2017"], sd["aamr_2019_2021"], sd["aamr_2022_2024"], sd["pct_change_2015_to_2024"]])
        summary_save = {k: v for k, v in summary.items() if k != "stroke_belt_t"}
        (DATA_DIR / "summary_stats.json").write_text(json.dumps(summary_save, indent=2), encoding="utf-8")
        print(f"Refreshed {len(all_rows):,} CDC NVSS records into data/.")
        return 0

    all_rows = _load_snapshot_rows()
    expected_summary = json.loads((DATA_DIR / "summary_stats.json").read_text(encoding="utf-8"))
    trend_rows, state_disp, calc_summary = _compute_outputs(all_rows, expected_summary["generated_utc"])

    for key, exp_val in expected_summary.items():
        if isinstance(exp_val, float):
            assert abs(float(calc_summary[key]) - exp_val) < 1e-6, f"Mismatch on {key}: {calc_summary[key]} vs {exp_val}"
        else:
            assert calc_summary[key] == exp_val, f"Mismatch on {key}: {calc_summary[key]} vs {exp_val}"

    with (DATA_DIR / "temporal_trends_by_group.csv").open("r", encoding="utf-8") as fh:
        exp_trends = list(csv.DictReader(fh))
    assert len(trend_rows) == len(exp_trends)

    with (DATA_DIR / "state_disparities_2022_2024.csv").open("r", encoding="utf-8") as fh:
        exp_states = list(csv.DictReader(fh))
    assert len(state_disp) == len(exp_states)
    assert state_disp[0]["state_abbr"] == exp_states[0]["state_abbr"]

    print("=== CDC NVSS U.S. Stroke Mortality Verification (Snapshot Mode) ===")
    print(f"Snapshot UTC: {calc_summary['generated_utc']} | Records: {calc_summary['total_records']:,} | Paired States: {calc_summary['n_jurisdictions']}")
    print(
        f"Overall Mean AAMR: 2015-17 {calc_summary['overall_mean_2015_2017']:.2f} -> "
        f"2019-21 {calc_summary['overall_mean_2019_2021']:.2f} ({calc_summary['pct_surge_pre_to_covid']:+.2f}%, p={fmt_p(calc_summary['p_pre_to_covid'])}) -> "
        f"2022-24 {calc_summary['overall_mean_2022_2024']:.2f} ({calc_summary['pct_net_pre_to_post']:+.2f}%)"
    )
    print(
        f"Stroke Belt (n=11) vs. Non-Belt: {calc_summary['stroke_belt_mean_2022_2024']:.2f} vs. "
        f"{calc_summary['non_stroke_belt_mean_2022_2024']:.2f} (Welch t={calc_summary['stroke_belt_t']}, p={fmt_p(calc_summary['stroke_belt_p'])})"
    )
    print(f"Top Jurisdiction (2022-2024): {state_disp[0]['state_name']} ({state_disp[0]['aamr_2022_2024']}, {state_disp[0]['pct_change_2015_to_2024']:+.2f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
