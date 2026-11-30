"""Validate PVGIS SARAH3 horizontal hourly data and prepare the model weather."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pvlib.solarposition import get_solarposition


COMPONENTS = {"Gb(i)": "beam", "Gd(i)": "diffuse", "Gr(i)": "reflected"}


def process_weather(source, output):
    payload = source.read_bytes()
    response = json.loads(payload)
    inputs = response["inputs"]
    meteo = inputs["meteo_data"]
    if meteo["radiation_db"] != "PVGIS-SARAH3" or meteo["use_horizon"] not in (False, 0):
        raise ValueError("Expected PVGIS-SARAH3 with horizon disabled")
    if inputs["mounting_system"]["fixed"]["slope"]["value"] != 0:
        raise ValueError("Weather request must use a horizontal plane")
    variables = response["meta"]["outputs"]["hourly"]["variables"]
    for component in COMPONENTS:
        units = variables[component]["units"].replace(" ", "").replace("²", "2").replace("^", "")
        if units != "W/m2":
            raise ValueError(f"Unexpected units for {component}: {units}")

    hourly = pd.DataFrame(response["outputs"]["hourly"])
    timestamp = pd.DatetimeIndex(pd.to_datetime(hourly["time"], format="%Y%m%d:%H%M", utc=True))
    sample_minute = int(timestamp[0].minute)
    expected = pd.date_range("2005-01-01", "2024-01-01", freq="h", tz="UTC", inclusive="left")
    if not timestamp.equals(expected + pd.Timedelta(minutes=sample_minute)):
        raise ValueError("Incomplete or irregular 2005–2023 hourly weather")
    radiation = hourly[list(COMPONENTS)].rename(columns=COMPONENTS).astype(float)
    if not np.isfinite(radiation.to_numpy()).all() or (radiation < 0).any().any():
        raise ValueError("Missing, nonfinite or negative shortwave irradiance")
    if radiation["reflected"].max() > 0.02:
        raise ValueError("A horizontal plane should receive zero ground-reflected irradiance")
    ghi = radiation["beam"] + radiation["diffuse"]
    if ghi.max() > 1500 or not ghi.any():
        raise ValueError("Implausible total irradiance or energy units")

    location = inputs["location"]
    position = get_solarposition(
        timestamp, location["latitude"], location["longitude"], altitude=location["elevation"]
    )
    weather = radiation[["beam", "diffuse"]].assign(
        timestamp_utc=timestamp, year=timestamp.year, month=timestamp.month, ghi=ghi,
        azimuth_deg=position["azimuth"].to_numpy(), elevation_deg=position["elevation"].to_numpy(),
    )
    monthly = weather.groupby(["year", "month"])[["beam", "diffuse", "ghi"]].sum() / 1000
    monthly["hours"] = weather.groupby(["year", "month"]).size()
    normals = monthly.groupby("month")[["beam", "diffuse", "ghi"]].mean()
    if not np.allclose(normals.sum(), monthly.groupby("year").sum().mean()[normals.columns]):
        raise ValueError("Monthly and annual climate totals fail closure")
    winter = monthly.reset_index()
    winter = winter[winter["month"].isin([12, 1, 2])].assign(
        winter_year=lambda frame: frame["year"] + (frame["month"] == 12)
    )
    winter = winter.groupby("winter_year").agg(ghi=("ghi", "sum"), months=("month", "size"))
    winter = winter[winter["months"] == 3]["ghi"]
    lit_geometric_night = (weather["elevation_deg"] < 0) & (weather["ghi"] > 0)
    if (weather.loc[weather["elevation_deg"] < -6, "ghi"] > 0).any():
        raise ValueError("Positive surface radiation at astronomical elevations below −6 degrees")
    summary = {
        "source": str(source),
        "source_sha256": hashlib.sha256(payload).hexdigest(),
        "radiation_db": meteo["radiation_db"],
        "use_horizon": meteo["use_horizon"],
        "location": location,
        "coverage_utc": [timestamp[0].isoformat(), timestamp[-1].isoformat()],
        "hours": len(weather),
        "source_sample_minute_utc": sample_minute,
        "timestep_hours": 1,
        "hourly_irradiance_unit": "W/m²",
        "period_irradiation_unit": "kWh/m²",
        "below_geometric_horizon_nonzero_ghi_hours": int(lit_geometric_night.sum()),
        "below_geometric_horizon_ghi_kwh_m2_per_year": float(
            weather.loc[lit_geometric_night, "ghi"].sum() / 1000 / 19
        ),
        "ghi_kwh_m2": {
            name: float(normals.loc[months, "ghi"].sum())
            for name, months in {
                "annual": list(range(1, 13)), "DJF": [12, 1, 2], "MAM": [3, 4, 5],
                "JJA": [6, 7, 8], "SON": [9, 10, 11],
            }.items()
        },
        "winter_ghi_kwh_m2_by_complete_djf": {int(year): float(value) for year, value in winter.items()},
    }
    if "H_sun" in hourly:
        daylight = radiation["beam"] > 0
        differences = np.abs(weather.loc[daylight, "elevation_deg"] - hourly.loc[daylight, "H_sun"])
        summary["source_solar_elevation_mean_abs_difference_deg"] = float(differences.mean())
    output.parent.mkdir(parents=True, exist_ok=True)
    weather.to_parquet(output, index=False)
    monthly.to_csv(output.with_suffix(".months.csv"))
    output.with_suffix(".validation.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("data/raw/weather/series_center.json"))
    parser.add_argument("--output", type=Path, default=Path("data/processed/weather.parquet"))
    arguments = parser.parse_args()
    print(json.dumps(process_weather(arguments.source, arguments.output), indent=2))
