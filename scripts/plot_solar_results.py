"""Make figures from the saved pilot, holdout, sensitivity and city exports."""

import argparse
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd

from assess_solar_experiments import PERIODS


ZONE_NAMES = {
    "lipscani": "Lipscani", "drumul_taberei": "Drumul Taberei", "cotroceni": "Cotroceni",
    "primaverii": "Primăverii", "vatra_luminoasa": "Vatra Luminoasă", "tei": "Tei",
    "bucurestii_noi": "Bucureștii Noi", "all": "All pilots",
}
VARIANTS = {
    "spacing_fine": "Finer roof-point spacing", "azimuth_fine": "Finer azimuth bins",
    "raster_fine": "Finer obstacle raster", "buffer_short": "Shorter caster buffer",
    "buffer_long": "Longer caster buffer", "height_low": "Lower heights", "height_high": "Higher heights",
    "imputed_heterogeneous_a": "Imputed height pattern A", "imputed_heterogeneous_b": "Imputed height pattern B",
    "globfp_bias_stress": "Lower 3D-GloBFP heights", "terrain": "Copernicus DSM terrain proxy",
    "opaque_canopy": "Opaque canopy", "seasonal_canopy": "Seasonally adjusted canopy",
}
ATTRIBUTION = (
    "© OpenStreetMap contributors · Overture Maps Foundation · Esri Community Maps contributors · "
    "Microsoft Global ML Building Footprints · 3D-GloBFP · PVGIS-SARAH3"
)


def zone_name(zone):
    return ZONE_NAMES.get(zone, zone.replace("_", " ").title())


def headings(figure, title, subtitle, footer=ATTRIBUTION):
    figure.suptitle(title, x=0.06, y=0.967, ha="left", fontsize=17, weight="bold")
    figure.text(0.06, 0.921, subtitle, fontsize=9, color="#475569")
    figure.text(0.06, 0.025, footer, fontsize=7, color="#475569")


def owner_axis(ax, bounds):
    xmin, ymin, xmax, ymax = bounds
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)
    ax.set_aspect("equal")
    ax.set_axis_off()


def plot_zones(source, inventory, output):
    experiment = source / "experiments"
    buildings = gpd.read_parquet(inventory / "buildings.parquet", columns=["building_id", "geometry"])
    rows, zones = [], []
    for phase in ("pilot", "holdout"):
        data = pd.read_parquet(experiment / f"{phase}_by_building.parquet", columns=[
            "building_id", "zone", "baseline_djf_kwh_m2", "block_djf_kwh_m2",
            "baseline_jja_kwh_m2", "block_jja_kwh_m2",
        ])
        zones.append(gpd.read_parquet(experiment / f"{phase}_zones.parquet"))
        rows.append(data)
    boundaries = pd.concat(zones, ignore_index=True)
    merged = buildings.merge(pd.concat(rows, ignore_index=True), on="building_id", validate="1:1")
    for season in ("djf", "jja"):
        baseline = merged[f"baseline_{season}_kwh_m2"]
        merged[f"loss_{season}"] = (1 - merged[f"block_{season}_kwh_m2"] / baseline.where(baseline.ge(1))) * 100
    cap = min(100, max(10, 5 * np.ceil(np.nanquantile(merged[["loss_djf", "loss_jja"]].to_numpy(), 0.98) / 5)))
    norm = Normalize(0, cap)
    cmap = plt.colormaps["YlOrRd"]
    zones_n = len(boundaries)
    fig, axes = plt.subplots(2, zones_n, figsize=(3.25 * zones_n, 8.4), squeeze=False)
    for column, region in enumerate(boundaries.itertuples()):
        zone = merged[merged.zone.eq(region.zone)].clip(region.geometry, keep_geom_type=True)
        for row, season in enumerate(("djf", "jja")):
            ax = axes[row, column]
            zone.plot(column=f"loss_{season}", cmap=cmap, vmin=0, vmax=cap, ax=ax,
                      linewidth=0.10, edgecolor="#57616b", missing_kwds={"color": "#cbd5e1"})
            gpd.GeoSeries([region.geometry], crs=buildings.crs).boundary.plot(ax=ax, color="#64748b", linewidth=0.65)
            owner_axis(ax, region.geometry.bounds)
            if row == 0:
                ax.set_title(zone_name(region.zone), fontsize=11, weight="bold", pad=13)
                ax.text(0.5, 1.013, f"{region.role.title()} · {region.receiver_count:,} buildings",
                        ha="center", va="bottom", fontsize=8, color="#475569", transform=ax.transAxes)
            if column == 0:
                ax.text(-0.045, 0.50, season.upper(), transform=ax.transAxes, rotation=90,
                        fontsize=10, weight="bold", ha="right", va="center")
    xmin, ymin, xmax, ymax = boundaries.geometry.iloc[0].bounds
    axes[1, 0].plot([xmin + 45, xmin + 345], [ymin + 58] * 2, color="#0f172a", linewidth=2)
    axes[1, 0].text(xmin + 195, ymin + 73, "300 m", ha="center", va="bottom", fontsize=8,
                    bbox={"fc": "white", "ec": "none", "alpha": 0.7, "pad": 1})
    guide = fig.add_axes((0.23, 0.082, 0.54, 0.022))
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=guide, orientation="horizontal",
                      extend="max" if cap < 100 else "neither")
    cb.set_label("Irradiation loss against the unshaded horizontal baseline (%)", fontsize=9)
    cb.ax.tick_params(labelsize=8)
    cb.outline.set_visible(False)
    headings(fig, "Modeled rooftop shade in the pilots and holdout",
             "A common color scale shows winter and summer losses for each fixed building cohort.")
    fig.subplots_adjust(left=0.07, right=0.965, top=0.835, bottom=0.136, wspace=0.045, hspace=0.07)
    fig.savefig(output / "pilot_holdout_shade.png", dpi=180, facecolor="white")
    plt.close(fig)


def heatmap(ax, matrix, labels, title, norm):
    plot = ax.imshow(matrix.to_numpy(), cmap="YlGnBu", norm=norm, aspect="auto")
    ax.set_xticks(range(len(PERIODS)), [period.upper() if period != "annual" else "Annual" for period in PERIODS])
    ax.set_yticks(range(len(matrix)), labels)
    for (i, j), value in np.ndenumerate(matrix.to_numpy()):
        if np.isfinite(value):
            ax.text(j, i, f"{value:.1f}", va="center", ha="center", fontsize=8,
                    color="white" if norm(value) > 0.52 else "#0f172a")
    ax.tick_params(axis="both", length=0, labelsize=8, pad=5)
    ax.spines[:].set_visible(False)
    ax.set_title(title, fontsize=11, weight="bold", pad=11)
    return plot


def plot_sensitivity(source, verification, output):
    pair = pd.read_csv(source / "experiments" / "pilot_pair_metrics.csv")
    terrain = source / "experiments" / "terrain_pair_metrics.csv"
    if terrain.is_file():
        pair = pd.concat([pair, pd.read_csv(terrain)], ignore_index=True)
    pair = pair[pair.group_kind.eq("all") & pair.candidate.isin(VARIANTS)]
    selected = [name for name in VARIANTS if name in set(pair.candidate)]
    aggregate = pair.groupby(["candidate", "period"])["p90_abs_delta_kwh_m2"].max()
    model = aggregate.unstack().reindex(index=selected, columns=PERIODS)
    scenario = pd.read_csv(verification / "roof_scenario_spread_by_season.csv")
    spread = scenario.pivot(index="zone", columns="period", values="p90_spread_kwh_m2").reindex(columns=PERIODS)
    names = [zone_name(zone) for zone in spread.index]
    norm = Normalize(0.0, float(max(np.nanmax(model), np.nanmax(spread), 1.0)))
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.8), gridspec_kw={"width_ratios": (1.12, 1)})
    first = heatmap(axes[0], model, [VARIANTS[name] for name in selected], "Geometry and canopy perturbations", norm)
    heatmap(axes[1], spread, names, "Ranges across four roof settings", norm)
    headings(fig, "Pilot sensitivity by season",
             "Left shows the largest pilot P90 for each change. Right shows the P90 of the per-roof range.",
             "Ranges summarize scenario variation in kWh/m². Each comparison holds its building cohort and weather fixed.")
    scale = fig.add_axes((0.30, 0.098, 0.45, 0.024))
    bar = fig.colorbar(first, cax=scale, orientation="horizontal")
    bar.set_label("Absolute irradiation difference or range (kWh/m²)", fontsize=9)
    bar.ax.tick_params(labelsize=8)
    bar.outline.set_visible(False)
    fig.subplots_adjust(left=0.20, right=0.96, top=0.845, bottom=0.181, wspace=0.44)
    fig.savefig(output / "geometry_sensitivity_by_season.png", dpi=180, facecolor="white")
    plt.close(fig)


def grid_mean(points, roofs, values, bounds, width=400):
    west, south, east, north = bounds
    nx, ny = int(round((east - west) / width)), int(round((north - south) / width))
    x_position = np.floor((points.x.to_numpy() - west) / width).astype(int)
    y_position = np.floor((points.y.to_numpy() - south) / width).astype(int)
    valid = np.isfinite(values) & (0 <= x_position) & (x_position < nx) & (0 <= y_position) & (y_position < ny)
    index = (x_position + nx * y_position)[valid]
    width_array = roofs.to_numpy()[valid]
    numerator = np.bincount(index, weights=(width_array * np.asarray(values)[valid]), minlength=ny * nx)
    denominator = np.bincount(index, weights=width_array, minlength=ny * nx)
    count = np.bincount(index, minlength=ny * nx)
    with np.errstate(divide="ignore", invalid="ignore"):
        weighted = np.where(count >= 8, numerator / denominator, np.nan)
    return weighted.reshape(ny, nx)


def plot_city(source, inventory, output):
    city = gpd.read_parquet(source / "solar_buildings.parquet", columns=[
        "geometry", "roof_area_m2", "estimate_model", "baseline_djf_kwh_m2", "block_djf_kwh_m2",
    ])
    admin = gpd.read_parquet(inventory / "admin.parquet")
    sectors = admin[admin.admin_kind.eq("sector")]
    xmin, ymin, xmax, ymax = sectors.total_bounds
    west, south = np.floor(np.array([xmin, ymin]) / 400) * 400 - 400
    east, north = np.ceil(np.array([xmax, ymax]) / 400) * 400 + 400
    bounds = (west, south, east, north)
    points = city.geometry.representative_point()
    comparison = city.block_djf_kwh_m2 / city.baseline_djf_kwh_m2.where(city.baseline_djf_kwh_m2.ge(1))
    diagnostic = grid_mean(points, city.roof_area_m2, (1 - comparison) * 100, bounds)
    promoted = grid_mean(points, city.roof_area_m2, city.estimate_model.isin(("block", "facet")) * 100, bounds)
    cap = min(100, max(10, 5 * np.ceil(np.nanquantile(diagnostic, 0.97) / 5)))
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.65))
    panels = (
        (diagnostic, "Winter shade loss in the block model", "YlOrRd", cap),
        (promoted, "Roof area with a shaded estimate", "GnBu", 100),
    )
    for ax, (grid, title, cmap, vmax) in zip(axes, panels):
        color = ax.imshow(grid, origin="lower", extent=(west, east, south, north), interpolation="nearest",
                          cmap=cmap, vmin=0, vmax=vmax)
        sectors.boundary.plot(ax=ax, color="#475569", linewidth=0.65)
        owner_axis(ax, bounds)
        ax.set_title(title, fontsize=11, weight="bold", pad=9)
        for region in sectors.itertuples():
            point = region.geometry.representative_point()
            ax.text(point.x, point.y, str(region.sector), color="#172554", ha="center", va="center",
                    weight="bold", fontsize=8, bbox={"boxstyle": "circle,pad=0.24", "fc": "white", "ec": "#cbd5e1"})
        bar = fig.colorbar(color, ax=ax, orientation="horizontal", fraction=0.042, pad=0.025, aspect=31,
                           extend="max" if vmax < 100 else "neither")
        ticks = np.linspace(0, vmax, 5 if vmax >= 20 else 3)
        bar.set_ticks(ticks, labels=[f"{tick:g}%" for tick in ticks])
        bar.ax.tick_params(length=2, labelsize=8)
        bar.outline.set_visible(False)
    headings(fig, "Citywide rooftop irradiation and model coverage",
             "Area-weighted summaries in 400 m cells with at least eight buildings · 2005–2023 climate normals.")
    fig.subplots_adjust(left=0.055, right=0.945, top=0.845, bottom=0.11, wspace=0.12)
    fig.savefig(output / "city_shade_and_model_coverage.png", dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("study", "city", "all"))
    parser.add_argument("--source", type=Path, default=Path("outputs"))
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    parser.add_argument("--verification", type=Path, default=Path("outputs/verification"))
    parser.add_argument("--output", type=Path, default=Path("outputs/figures"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.phase in ("study", "all"):
        plot_zones(args.source, args.inventory, args.output)
        plot_sensitivity(args.source, args.verification, args.output)
    if args.phase in ("city", "all"):
        plot_city(args.source, args.inventory, args.output)
