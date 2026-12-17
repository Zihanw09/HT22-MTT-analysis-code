"""Reproduce the MTT dose-series analysis in Table S2.

Run with Python 3.12 and openpyxl 3.1.5:
    python analysis.py Table_S1.xlsx --out results

The workbook is read only. Each comparison pairs treatment and untreated
OGD/R means from the same culture and acquisition. The primary selection of
490 nm readings was retrospective. A separate sensitivity analysis substitutes
the E2 reading flagged ERR044. No missing dose is imputed. Technical wells
and repeated readings are not independent observations.

The two-sided sign test uses the directions of paired differences. The
exploratory two-sided paired t-test on log means uses the log ratios and
assumes independent, normally distributed log differences. Holm adjustment
is applied separately to the six doses for each test and each read selection.
Only the exact t distributions for 1, 2 and 3 degrees of freedom are needed.
"""
import argparse
import csv
import hashlib
from collections import defaultdict
from math import atan2, comb, exp, expm1, isclose, isfinite, log, pi, sqrt
from pathlib import Path
from statistics import mean, median, stdev

import openpyxl

DOSES = tuple(10**k for k in range(4, 10))
READS = {"E1": "15:23:24", "E2": "15:21:34", "E5": "20:30:25", "E6": "Unrecorded"}
SELECTIONS = ("primary", "sensitivity_ERR044")
SUMMARY = ("analysis", "dose_cfu_eq_ml", "n", "above", "below", "ties",
           "median_pct", "min_pct", "max_pct", "sign_p", "sign_holm_p",
           "geometric_mean_ratio", "change_pct", "t", "df", "t_p", "t_holm_p")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def compare(values, archived, label):
    check(len(values) == len(archived) and all(
        isclose(x, y, rel_tol=1e-10, abs_tol=1e-12)
        for x, y in zip(values, archived)), f"Mismatch in {label}")


def load_mtt(wb):
    # Sheet names and positions refer to Table S1. Only the well-level
    # observations in MTT dose series enter the calculations.
    wells = defaultdict(list)
    seen = set()
    for i, r in enumerate(wb["MTT dose series"].iter_rows(
            min_row=8, min_col=2, max_col=10, values_only=True), 8):
        if all(v is None for v in r):
            continue
        culture, time, nm, dose, source, position, od, origin, status = r
        key = (culture, str(time), nm, status, dose)
        loc = (culture, str(time), nm, source, position)
        check(loc not in seen, f"Duplicate source observation at row {i}")
        check(culture in READS and dose in (0, *DOSES) and isfinite(od),
              f"Invalid MTT observation at row {i}")
        seen.add(loc)
        wells[key].append((i, od))

    # Calculate all means including additional readings for the audit only.
    means = {k: mean(od for _, od in values) for k, values in wells.items()}
    audited = {}
    for i, r in enumerate(wb["MTT read means"].iter_rows(
            min_row=8, min_col=2, max_col=9, values_only=True), 8):
        if all(v is None for v in r):
            continue
        culture, time, nm, dose, n, avg, pct, status = r
        key = (culture, str(time), nm, status, dose)
        ctrl = key[:-1] + (0,)
        check(key in means and ctrl in means and key not in audited,
              f"Unexpected group in MTT read means, row {i}")
        check(n == len(wells[key]), f"Well count mismatch in MTT read means, row {i}")
        check(means[key] > 0 and means[ctrl] > 0, f"Invalid log input for {key}")
        compare((means[key], 100 * means[key] / means[ctrl]), (avg, pct),
                f"MTT read means, row {i}")
        audited[key] = i
    check(means.keys() == audited.keys(), "An acquisition or dose is missing from MTT read means")
    print(f"Verified {len(seen)} well readings and {len(audited)} means.")
    return wells, means, audited


def matched_values(selection, wells, means, audited):
    rows = []
    for culture, time in READS.items():
        status = "Reference read"
        if selection == "sensitivity_ERR044" and culture == "E2":
            time, status = "15:16:48", "Excluded (ERR044)"
        read = (culture, time, 490, status)
        ctrl = read + (0,)
        check(ctrl in means, f"Missing control for {read}")
        for dose in DOSES:
            treated = read + (dose,)
            if treated not in means:
                continue
            a, b = means[treated], means[ctrl]
            rows.append(dict(
                analysis=selection, dose_cfu_eq_ml=dose, culture=culture,
                read_time=time, nm=490, reading_status=status,
                treated_wells=len(wells[treated]), control_wells=len(wells[ctrl]),
                treated_mean_od=a, control_mean_od=b, relative_pct=100 * a / b,
                log_ratio=log(a / b), treated_mean_row=audited[treated],
                control_mean_row=audited[ctrl],
                treated_source_rows=" ".join(str(i) for i, _ in wells[treated]),
                control_source_rows=" ".join(str(i) for i, _ in wells[ctrl])))
    return sorted(rows, key=lambda r: (r["dose_cfu_eq_ml"], r["culture"]))


def sign_p(up, down):
    # Exclude ties from the binomial denominator and double the smaller tail.
    m = up + down
    return min(1.0, 2 * sum(comb(m, k) for k in range(min(up, down) + 1)) / 2**m)


def student_p(t, df):
    """Two-sided tail probability from the integrated Student t density."""
    u = abs(t)
    if df == 1:
        return 2 * atan2(1, u) / pi
    if df == 2:
        h = sqrt(2 + u*u)
        return 2 / (h * (h + u))
    if df == 3:
        return 2 * (atan2(sqrt(3), u) - sqrt(3) * u / (3 + u*u)) / pi
    raise ValueError(f"Unsupported degrees of freedom: {df}")


def holm(rows, p_field, adjusted):
    check(len(rows) == len(DOSES), "Six dose comparisons are required")
    running = 0.0
    for remaining, r in zip(range(len(rows), 0, -1), sorted(rows, key=lambda r: r[p_field])):
        running = max(running, min(1.0, remaining * r[p_field]))
        r[adjusted] = running


def summarize(selection, pairs):
    results = []
    for dose in DOSES:
        group = [r for r in pairs if r["dose_cfu_eq_ml"] == dose]
        n = len(group)
        check(2 <= n <= 4 and n == len({r["culture"] for r in group}),
              f"Invalid number of distinct cultures for dose {dose}")
        pcts = [r["relative_pct"] for r in group]
        up = sum(r["treated_mean_od"] > r["control_mean_od"] for r in group)
        down = sum(r["treated_mean_od"] < r["control_mean_od"] for r in group)
        logs = [r["log_ratio"] for r in group]
        avg, sd = mean(logs), stdev(logs)
        check(sd > 0, f"Zero variance in log ratios for dose {dose}")
        t = avg / (sd / sqrt(n))
        results.append(dict(analysis=selection, dose_cfu_eq_ml=dose, n=n,
                            above=up, below=down, ties=n-up-down, median_pct=median(pcts),
                            min_pct=min(pcts), max_pct=max(pcts), sign_p=sign_p(up, down),
                            geometric_mean_ratio=exp(avg), change_pct=100*expm1(avg),
                            t=t, df=n-1, t_p=student_p(t, n-1)))
    holm(results, "sign_p", "sign_holm_p")
    holm(results, "t_p", "t_holm_p")
    return results


def check_summary(wb, results):
    # Independent cross-check against archived counts, descriptive values
    # and sign tests. The archived sheet contains no exploratory t-tests.
    cols = ("dose_cfu_eq_ml", "n", "above", "median_pct", "min_pct", "max_pct",
            "sign_p", "sign_holm_p")
    for j, start in enumerate((8, 18)):
        archived = wb["MTT sensitivity"].iter_rows(
            min_row=start, max_row=start+5, min_col=2, max_col=9, values_only=True)
        for i, source in enumerate(archived):
            r = results[6*j+i]
            compare([r[k] for k in cols], source, f"MTT sensitivity, row {start+i}")


def save(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} rows in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path, nargs="?", default=Path("Table_S1.xlsx"))
    parser.add_argument("--out", type=Path, default=Path("."), help="Output directory")
    args = parser.parse_args()
    print("Input SHA-256", hashlib.sha256(args.workbook.read_bytes()).hexdigest())
    wb = openpyxl.load_workbook(args.workbook, data_only=True, read_only=True)
    pairs, results = [], []
    try:
        inputs = load_mtt(wb)
        for selection in SELECTIONS:
            matched = matched_values(selection, *inputs)
            pairs.extend(matched)
            results.extend(summarize(selection, matched))
        check_summary(wb, results)
    finally:
        wb.close()
    args.out.mkdir(parents=True, exist_ok=True)
    table, raw = args.out / "Table_S2.csv", args.out / "MTT_pairs.csv"
    if table.exists() or raw.exists():
        raise FileExistsError("Choose a fresh --out directory to preserve existing CSV files.")
    save(table, SUMMARY, results)
    save(raw, pairs[0].keys(), pairs)


if __name__ == "__main__":
    main()
