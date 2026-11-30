"""Reproduce weather comparisons independently from the five pinned raw responses."""

import argparse
from calendar import monthrange
from collections import defaultdict
import csv
from datetime import datetime, timedelta, timezone
import hashlib
import json
import math
from pathlib import Path
from statistics import mean, stdev


YEARS = range(2005, 2024)
MONTHS = [(year, month) for year in YEARS for month in range(1, 13)]
SEASONS = {"DJF": (12, 1, 2), "MAM": (3, 4, 5), "JJA": (6, 7, 8), "SON": (9, 10, 11)}
PERIODS = {**SEASONS, "annual": tuple(range(1, 13))}
PVGIS_LOCATIONS = {"center": (44.43, 26.10), "northwest": (44.50, 26.04), "southeast": (44.37, 26.18)}
POWER_PARAMETER = "ALLSKY_SFC_SW_DWN"
COMPONENTS = ("Gb(i)", "Gd(i)", "Gr(i)")
HOUR = timedelta(hours=1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pvgis_inputs(response, location, hourly=False):
    params = response["inputs"]
    meteo = params["meteo_data"]
    require(meteo["radiation_db"] == "PVGIS-SARAH3", "Expected PVGIS-SARAH3")
    require(meteo["use_horizon"] in (False, 0) and (meteo["year_min"], meteo["year_max"]) == (2005, 2023),
            "PVGIS horizon or reference period differs")
    coords = params["location"]
    require((coords["latitude"], coords["longitude"]) == location, "Unexpected PVGIS coordinates")
    plane = params["mounting_system"]["fixed"] if hourly else params["plane"]["fixed_horizontal"]
    require(plane["slope"]["value"] == 0, "Expected horizontal irradiance")


def pvgis_hourly(response):
    pvgis_inputs(response, PVGIS_LOCATIONS["center"], hourly=True)
    meta = response["meta"]["outputs"]["hourly"]
    require(all(meta["variables"][col]["units"] == "W/m2" for col in COMPONENTS),
            "Hourly components must be in W/m²")
    series = response["outputs"]["hourly"]
    first = datetime.strptime(series[0]["time"], "%Y%m%d:%H%M").replace(tzinfo=timezone.utc)
    require(first == datetime(2005, 1, 1, 0, 10, tzinfo=timezone.utc), "Unexpected PVGIS timestamp origin")
    exclusive_end = first.replace(year=2024)
    require(len(series) == (exclusive_end - first) / HOUR, "Incomplete PVGIS hourly response")
    monthly = defaultdict(list)
    reconstructed = 0
    reflected_peak = 0.0
    midnight_peak = 0.0
    for row_index, row in enumerate(series):
        time = datetime.strptime(row["time"], "%Y%m%d:%H%M").replace(tzinfo=timezone.utc)
        require(time == first + row_index * HOUR, f"Missing/irregular UTC sample at {row['time']}")
        values = [row[component] for component in COMPONENTS]
        require(all(math.isfinite(value) and 0 <= value <= 1500 for value in values),
                f"Implausible W/m² irradiance at {row['time']}")
        reflected_peak = max(reflected_peak, values[2])
        total = math.fsum(values)
        if time.hour == 0:
            midnight_peak = max(midnight_peak, total)
        monthly[(time.year, time.month)].append(total)
        reconstructed += int(row["Int"] != 0)
    require(reflected_peak == 0 and midnight_peak == 0, "Unexpected reflected horizontal or UTC-midnight radiation")
    require(all(len(monthly[(y, m)]) == 24 * monthrange(y, m)[1] for y, m in MONTHS),
            "PVGIS hour counts do not match the calendar")
    integration = {key: math.fsum(values) / 1000 for key, values in monthly.items()}
    return integration, {
        "source_rows": len(series), "time_standard": "UTC", "hour_minute_offset": first.minute,
        "duration_per_sample_hours": 1, "flagged_reconstructed_hours": reconstructed,
        "utc_midnight_peak_w_m2": midnight_peak, "reflected_horizontal_peak_w_m2": reflected_peak,
        "leap_days": sum(monthrange(y, 2)[1] == 29 for y in YEARS),
    }


def pvgis_monthly(response, location):
    pvgis_inputs(response, location)
    meta = response["meta"]["outputs"]["monthly"]["variables"]["H(h)_m"]
    require(meta["units"] == "kWh/m2/mo", "Unexpected PVGIS monthly units")
    rows = response["outputs"]["monthly"]
    values = {(row["year"], row["month"]): row["H(h)_m"] for row in rows}
    require(len(rows) == len(values) and sorted(values) == MONTHS, "Incomplete PVGIS calendar")
    return values


def nasa_power_monthly(response):
    header = response["header"]
    require(header["time_standard"] == "LST" and "SYN1DEG" in header["sources"], "Expected CERES SYN1deg LST")
    require((header["start"], header["end"]) == ("20050101", "20231231"), "Unexpected NASA POWER date span")
    require(response["parameters"][POWER_PARAMETER]["units"] == "kW-hr/m^2/day", "Unexpected NASA POWER units")
    require(tuple(response["geometry"]["coordinates"][:2]) == PVGIS_LOCATIONS["center"][::-1],
            "Unexpected NASA POWER coordinates")
    values = response["properties"]["parameter"][POWER_PARAMETER]
    totals = {}
    for year, month in MONTHS:
        daily = values[f"{year}{month:02d}"]
        require(math.isfinite(daily) and daily != header["fill_value"] and daily > 0,
                f"Missing NASA POWER value for {year}-{month:02d}")
        totals[(year, month)] = daily * monthrange(year, month)[1]
    return totals


def write_table(path, heading, rows):
    pending = path.with_suffix(".part")
    with pending.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(heading)
        writer.writerows(rows)
    pending.replace(path)


def run(raw, output):
    receipts = []

    def read(name):
        item = raw / f"{name}.json"
        payload = item.read_bytes()
        receipts.append({"path": str(item), "bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()})
        return json.loads(payload)

    hourly, evidence = pvgis_hourly(read("series_center"))
    sources = {"center_hourly": hourly}
    sources.update({label: pvgis_monthly(read(f"monthly_{label}"), loc) for label, loc in PVGIS_LOCATIONS.items()})
    sources["power"] = nasa_power_monthly(read("power_monthly_center"))
    require(all(sorted(values) == MONTHS for values in sources.values()), "Incomplete matched monthly cohort")
    require(all(math.isfinite(value) and value > 0 for values in sources.values() for value in values.values()),
            "Missing or invalid monthly irradiation")
    normals = {
        period: {label: mean(math.fsum(values[(year, month)] for month in subset) for year in YEARS)
                 for label, values in sources.items()}
        for period, subset in PERIODS.items()
    }
    require(all(math.isclose(
        normals["annual"][name], math.fsum(normals[season][name] for season in SEASONS), abs_tol=1e-8,
    ) for name in sources), "Annual and seasonal climate normals fail energy closure")
    annual = [math.fsum(hourly[(year, m)] for m in range(1, 13)) for year in YEARS]
    complete_djf = [math.fsum((hourly[(year - 1, 12)], hourly[(year, 1)], hourly[(year, 2)])) for year in YEARS[1:]]
    delta = [hourly[key] - sources["center"][key] for key in MONTHS]
    checks = {
        **evidence, "input_receipts": receipts, "matched_months": len(MONTHS),
        "central_hourly_minus_monthly_max_abs_kwh_m2": max(map(abs, delta)),
        "central_hourly_minus_monthly_mean_abs_kwh_m2": mean(map(abs, delta)),
        "annual_interannual_range_kwh_m2": [min(annual), max(annual)], "annual_sample_std_kwh_m2": stdev(annual),
        "complete_djf_count": len(complete_djf),
        "complete_djf_range_kwh_m2": [min(complete_djf), max(complete_djf)],
        "mean_annual_kwh_m2": normals["annual"],
    }
    output.mkdir(parents=True, exist_ok=True)
    write_table(output / "matched_months.csv", ("year", "month", *sources), (
        (year, month, *(f"{values[(year, month)]:.6f}" for values in sources.values())) for year, month in MONTHS
    ))
    write_table(output / "normals.csv", ("period", *sources), (
        (period, *(f"{values[name]:.6f}" for name in sources)) for period, values in normals.items()
    ))
    (output / "crosscheck.json").write_text(json.dumps(checks, indent=2) + "\n")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("data/raw/weather"))
    parser.add_argument("--output", type=Path, default=Path("outputs/weather"))
    cli = parser.parse_args()
    run(cli.raw, cli.output)
