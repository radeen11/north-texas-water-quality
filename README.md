# North Texas Water Quality Analysis

How did water temperature, dissolved oxygen, and specific conductance vary across three Trinity River monitoring stations from 2021 through 2024? This project uses Python, Pandas, and Matplotlib to compare USGS daily means, quantify missing observations, and examine how water quality measures varied with temperature and streamflow.

## Findings

- **Higher flow coincided with lower specific conductance** at all three stations. Same-day Spearman correlations were −0.75 in Grand Prairie, −0.94 in Dallas, and −0.91 below Dallas, based on 960–1,233 paired days per station. Conductance reflects the water's ability to carry an electric current. This pattern alone cannot identify which dissolved substances changed or why.
- **Warmer water coincided with lower dissolved oxygen** at all three stations. Same-day correlations ranged from −0.68 to −0.82 across 916–1,109 paired days. Seasonality and other shared influences can contribute to these relationships.
- **The dissolved oxygen difference persisted on shared dates.** Across 751 days with approved oxygen data at all three stations, median oxygen was 8.1 mg/L in Grand Prairie, 7.9 mg/L in Dallas, and 7.5 mg/L below Dallas. These are descriptive differences between the monitoring locations.

![Four small multiples showing monthly median water temperature, dissolved oxygen, conductance, and streamflow by station. Months below the coverage cutoff are blank.](monthly-patterns.png)

![Six scatterplots showing inverse same-day relationships between temperature and dissolved oxygen and between streamflow and conductance.](paired-observations.png)

## Source and coverage

| USGS station | Water temperature | Dissolved oxygen | Specific conductance | Streamflow |
| --- | ---: | ---: | ---: | ---: |
| [08049500 · West Fork Trinity River at Grand Prairie](https://waterdata.usgs.gov/monitoring-location/USGS-08049500/) | 95.0% | 76.0% | 84.4% | 100% |
| [08057000 · Trinity River at Dallas](https://waterdata.usgs.gov/monitoring-location/USGS-08057000/) | 74.3% | 62.8% | 69.3% | 100% |
| [08057410 · Trinity River below Dallas](https://waterdata.usgs.gov/monitoring-location/USGS-08057410/) | 72.8% | 65.4% | 65.7% | 100% |

The date range is January 1, 2021 through December 31, 2024, inclusive. The [USGS Daily Values query](https://waterservices.usgs.gov/nwis/dv/?format=rdb&sites=08049500,08057000,08057410&startDT=2021-01-01&endDT=2024-12-31&parameterCd=00010,00060,00095,00300&statCd=00003) returns statistic `00003` (daily mean) for the four parameter codes below. The unmodified [RDB snapshot](usgs_daily.rdb) was retrieved November 26, 2026 at 11:02 p.m. Central time. See [USGS service documentation](https://waterservices.usgs.gov/docs/dv-service/daily-values-service-details/).

| Parameter code | Measurement | Unit |
| --- | --- | --- |
| 00010 | Water temperature | °C |
| 00300 | Dissolved oxygen in unfiltered water | mg/L |
| 00095 | Specific conductance in unfiltered water | µS/cm at 25 °C |
| 00060 | Streamflow | ft³/s |

## Reproduce the analysis

With Python 3.11, run from the repository directory.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analyze.py
```

The script rebuilds the CSVs and figures from the included snapshot without network access.

1. Parse each station's RDB block using its own series header. Preserve leading zeros on USGS identifiers and retain the original qualification codes.
2. Align each series to 1,461 calendar days. Use values marked approved (`A`) and retain approved estimates (`A:e`). The snapshot contains 29 approved estimates, all for streamflow. The analysis uses 14,111 of 17,532 expected station-date-parameter slots. Blank measurements stay missing.
3. Compute monthly medians of daily means when approved observations cover at least 75% of that calendar month. Report observed-day counts even where a median is withheld. For cross-station comparisons, compute medians on dates with approved data at every station for the given measure.
4. Calculate Spearman correlations using average ranks and pairwise complete, same-day observations within each station. Streamflow is shown on a log axis in the scatterplots. Correlations are descriptive and the workflow does not estimate statistical significance.

## Outputs

| File | Contents |
| --- | --- |
| [daily-observations.csv](daily-observations.csv) | One row per station, date, and parameter, with raw value, qualifier, and approved analysis value |
| [coverage.csv](coverage.csv) | Expected days, approved days, coverage, estimated and non-approved counts, and descriptive statistics |
| [monthly.csv](monthly.csv) | Calendar-month medians and approved-day counts by station and parameter code |
| [matched-stations.csv](matched-stations.csv) | Medians using dates shared by all three stations, with sample sizes |
| [paired-relationships.csv](paired-relationships.csv) | Spearman correlations and same-day sample sizes |

## Verification and limitations

The pipeline checks station IDs, date bounds, daily-mean series, uniqueness, and numeric values. It recomputes every station-parameter count and median using Python's standard library and checks four values against the official USGS response across two stations and two dates, including leap day. A separate standard-library calculation also verified the six published correlations and paired-day counts, all 576 monthly counts and reported medians, and all 12 shared-date medians and sample sizes. The raw snapshot SHA-256 is `ee3aea8c7a4d9c5b53a106a241b7d9b68ae6657b73ac05af4336bda4c2df3157`.

Sensor gaps can bias summaries if missing days systematically differ from observed days. Matching by date improves comparability while retaining the limitations of the available record. Daily means can hide short events, and station-level associations do not establish causation. These observations describe three monitoring locations. The measurements and study design do not assess regulatory compliance, drinking-water safety, or the rest of North Texas.
