"""Analyze the frozen USGS RDB export and write tables and figures."""
import calendar
import csv
import hashlib
import itertools
import math
import re
import statistics
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "usgs_daily.rdb"
DAYS = pd.date_range("2021-01-01", "2024-12-31", name="date")
SITES = {
    "08049500": "Grand Prairie",
    "08057000": "Dallas",
    "08057410": "Below Dallas",
}
PARAMETERS = {
    "00010": ("Water temperature", "°C"),
    "00300": ("Dissolved oxygen", "mg/L"),
    "00095": ("Specific conductance", "µS/cm at 25 °C"),
    "00060": ("Streamflow", "ft³/s"),
}
COLORS = ["#087d78", "#3d54a2", "#b45121"]
KEY = ["site", "date", "parameter"]
COLUMN = re.compile(r"\d+_(\d{5})_00003")


def read_usgs(source):
    """Read each station block using its own time-series header."""
    rows = csv.reader(source.splitlines(), delimiter="\t")
    for row in rows:
        if not row or row[0].startswith("#"):
            continue
        if row[:3] == ["agency_cd", "site_no", "datetime"]:
            columns = {}
            for index, name in enumerate(row):
                match = COLUMN.fullmatch(name)
                if match:
                    code = match.group(1)
                    if code in columns or row[index + 1] != name + "_cd":
                        raise ValueError(f"Ambiguous USGS series for {code}")
                    columns[code] = index
            if set(columns) != set(PARAMETERS):
                raise ValueError(f"Unexpected series: {columns}")
            next(rows)  # RDB field-width and type descriptors
            continue
        if row[0] != "USGS" or len(row) != 11:
            raise ValueError(f"Unexpected RDB row: {row}")
        for code, index in columns.items():
            yield row[1], row[2], code, row[index], row[index + 1]


def analyze(raw):
    records = list(read_usgs(raw.decode("utf-8")))
    data = pd.DataFrame(records, columns=KEY + ["value", "qualifier"])
    data["date"] = pd.to_datetime(data["date"], format="%Y-%m-%d")
    data["value"] = pd.to_numeric(data["value"], errors="raise")
    data = data.set_index(KEY, verify_integrity=True)
    index = pd.MultiIndex.from_product([SITES, DAYS, PARAMETERS], names=KEY)
    if len(data.index.difference(index)):
        raise ValueError("Unexpected station, date, or parameter")
    if not data["value"].dropna().map(math.isfinite).all():
        raise ValueError("Non-finite USGS value")
    if (data["value"].dropna() < 0).any():
        raise ValueError("Unexpected negative measurement in this snapshot")
    approved = data["qualifier"].str.split(":").map(lambda flags: "A" in flags)
    data["approved_value"] = data["value"].where(approved)
    data = data.reindex(index)
    values = data["approved_value"]
    grouped = values.groupby(["site", "parameter"], sort=False)
    coverage = grouped.agg(approved_days="count", median="median", minimum="min", maximum="max")
    coverage["expected_days"] = len(DAYS)
    coverage["coverage_percent"] = 100 * coverage["approved_days"] / len(DAYS)
    coverage["estimated_approved_days"] = (
        data["qualifier"].fillna("").str.split(":").map(lambda flags: "e" in flags)
        & values.notna()
    ).groupby(["site", "parameter"]).sum()
    coverage["nonapproved_days"] = (data["value"].notna() & values.isna()).groupby(
        ["site", "parameter"]
    ).sum()
    if (coverage["approved_days"] == 0).any():
        raise ValueError("At least one station/parameter series has no approved values")

    wide = values.unstack("parameter")
    monthly = wide.groupby(["site", pd.Grouper(level="date", freq="MS")]).agg(["median", "count"])
    for code in PARAMETERS:
        medians = monthly[(code, "median")]
        day_counts = monthly[(code, "count")]
        calendar_days = monthly.index.get_level_values("date").days_in_month
        monthly[(code, "median")] = medians.where(day_counts >= 0.75 * calendar_days)

    relation_rows = []
    for site in SITES:
        for x, y in [("00010", "00300"), ("00060", "00095")]:
            pair = wide.loc[site, [x, y]].dropna()
            rho = pair.rank()[x].corr(pair.rank()[y])
            relation_rows.append((site, x, y, len(pair), rho))
    relations = pd.DataFrame(
        relation_rows, columns=["site", "x_parameter", "y_parameter", "paired_days", "spearman_rho"]
    )

    # Recompute station/parameter counts and medians using Python's standard library.
    independent = {(site, code): [] for site, code in itertools.product(SITES, PARAMETERS)}
    for site, _, code, value, qualifier in records:
        if value and "A" in qualifier.split(":"):
            independent[site, code].append(float(value))
    for pair, measurements in independent.items():
        actual = coverage.loc[pair]
        if (len(measurements), statistics.median(measurements)) != (
            actual["approved_days"], actual["median"]
        ):
            raise ValueError(f"Independent summary check failed for {pair}")

    # Source-page spot checks against two dates and stations, including leap day.
    for site, date, code, expected in [
        ("08049500", "2021-01-01", "00010", 8.7),
        ("08049500", "2021-01-01", "00300", 10.5),
        ("08057410", "2024-02-29", "00095", 841),
        ("08057410", "2024-02-29", "00060", 1160),
    ]:
        if values.loc[(site, pd.Timestamp(date), code)] != expected:
            raise ValueError(f"USGS spot check failed for {site}, {date}, {code}")
    return data, coverage, monthly, wide, relations


def style_axis(axis):
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#dce6ec", linewidth=0.8)
    axis.set_axisbelow(True)


def plot(monthly, wide, relations):
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": "#172d40",
                         "axes.labelcolor": "#172d40", "axes.titleweight": "bold"})
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.4), sharex=True, layout="constrained")
    fig.suptitle("Four years on the Trinity River", fontsize=21, fontweight="bold", x=0.01, ha="left")
    for axis, (code, (label, unit)) in zip(axes.flat, PARAMETERS.items()):
        for (site, name), color, pattern in zip(SITES.items(), COLORS, ["-", "--", "-."]):
            series = monthly.loc[site, (code, "median")]
            axis.plot(series.index, series, label=name, color=color, linestyle=pattern, linewidth=1.7, marker="o", markersize=2)
        axis.set_title(label, loc="left")
        axis.set_ylabel(unit)
        style_axis(axis)
    axes[1, 0].xaxis.set_major_locator(mdates.YearLocator())
    axes[1, 0].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[1, 0].set_xlim(pd.Timestamp("2020-12-20"), pd.Timestamp("2024-12-20"))
    axes[0, 0].legend(frameon=False, fontsize=8, loc="upper right")
    fig.supxlabel("Monthly median of USGS approved daily means • gaps indicate <75% coverage", fontsize=10)
    fig.savefig(ROOT / "monthly-patterns.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(12, 6.8), sharex="row", sharey="row", layout="constrained")
    fig.suptitle("How daily water quality varies with temperature and flow",
                 fontsize=18, fontweight="bold", x=0.01, ha="left")
    for panel, row in zip(axes.T, SITES):
        for axis, result in zip(panel, relations[relations["site"] == row].itertuples()):
            x, y = result.x_parameter, result.y_parameter
            pair = wide.loc[row, [x, y]].dropna()
            axis.scatter(pair[x], pair[y], s=9, alpha=0.32, color=COLORS[list(SITES).index(row)],
                         linewidths=0)
            axis.set_xlabel(f"{PARAMETERS[x][0]} ({PARAMETERS[x][1]})", fontsize=9)
            if x == "00060":
                axis.set_xscale("log")
            if row == next(iter(SITES)):
                axis.set_ylabel(f"{PARAMETERS[y][0]}\n({PARAMETERS[y][1]})", fontsize=9)
            axis.set_title(f"{SITES[row]}  ·  ρ {result.spearman_rho:+.2f}  ·  n={result.paired_days:,}",
                           loc="left", fontsize=10)
            style_axis(axis)
    fig.savefig(ROOT / "paired-observations.png", dpi=150)
    plt.close(fig)


def main():
    raw = SOURCE.read_bytes()
    data, coverage, monthly, wide, relations = analyze(raw)
    data.to_csv(ROOT / "daily-observations.csv", date_format="%Y-%m-%d")
    coverage.to_csv(ROOT / "coverage.csv", float_format="%.6f")
    monthly_export = monthly.copy()
    monthly_export.columns = [f"{code}_{metric}" for code, metric in monthly.columns]
    monthly_export.to_csv(ROOT / "monthly.csv", date_format="%Y-%m-%d")
    matched_rows = []
    for code in PARAMETERS:
        shared = wide[code].unstack("site").dropna()
        for site in SITES:
            matched_rows.append((code, site, len(shared), shared[site].median()))
    pd.DataFrame(
        matched_rows, columns=["parameter", "site", "shared_days", "median"]
    ).to_csv(ROOT / "matched-stations.csv", index=False)
    relations.to_csv(ROOT / "paired-relationships.csv", index=False, float_format="%.6f")
    plot(monthly, wide, relations)
    print(f"Snapshot SHA-256 {hashlib.sha256(raw).hexdigest()}")
    print(f"{len(data):,} expected station/date/parameter slots")
    print(f"{int(coverage['approved_days'].sum()):,} approved daily values")
    print("Independent counts, medians, and four official source spot checks passed.")
    print(coverage.to_string())
    print(relations.to_string(index=False))


if __name__ == "__main__":
    main()
