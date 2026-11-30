"""Make the spatial coverage QA figure from an emitted inventory."""

import argparse
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np


def plot(inventory):
    buildings = gpd.read_parquet(
        inventory / "buildings.parquet", columns=["geometry", "match_iou", "geometry_source", "height_source"],
    )
    sectors = gpd.read_parquet(inventory / "admin.parquet")
    sectors = sectors[sectors.admin_kind.eq("sector")]
    status = gpd.read_parquet(inventory / "osm_outline_disposition.parquet")
    status = status[status.sector.notna() & status.match_status.eq("unresolved_overlap")]
    points = buildings.representative_point()
    unmatched = status.representative_point()
    x0, y0, x1, y1 = sectors.total_bounds
    bounds = (x0 - 300, x1 + 300, y0 - 300, y1 + 300)
    panels = (
        (buildings.match_iou.isna() & buildings.geometry_source.eq("overture"), "Overture outlines without an OSM match", "Blues"),
        (buildings.height_source.eq("imputed"), "Buildings using class or area height assumptions", "Oranges"),
    )

    fig, axes = plt.subplots(1, 2, figsize=(12, 6.65))
    for ax, (share, title, cmap) in zip(axes, panels):
        cell = ax.hexbin(
            points.x, points.y, C=share.astype(float) * 100, gridsize=53,
            reduce_C_function=np.mean, extent=bounds, mincnt=8, linewidths=0,
            cmap=cmap, vmin=0, vmax=100,
        )
        sectors.boundary.plot(ax=ax, color="#475569", linewidth=0.65)
        for outline in sectors.itertuples():
            point = outline.geometry.representative_point()
            ax.text(point.x, point.y, str(outline.sector), color="#172554", ha="center", va="center",
                    weight="bold", fontsize=8, bbox={"boxstyle": "circle,pad=0.27", "fc": "white", "ec": "#cbd5e1"})
        ax.set_title(title, fontsize=11, weight="bold", pad=12)
        ax.set(xlim=bounds[:2], ylim=bounds[2:], aspect="equal")
        ax.set_axis_off()
        color = fig.colorbar(cell, ax=ax, orientation="horizontal", fraction=0.043, pad=0.028, aspect=30)
        color.set_ticks([0, 25, 50, 75, 100], labels=["0%", "25%", "50%", "75%", "100%"])
        color.ax.tick_params(length=2, labelsize=8)
        color.outline.set_visible(False)

    axes[0].scatter(unmatched.x, unmatched.y, color="#be123c", s=7, linewidths=0, alpha=0.65, zorder=4)
    fig.suptitle("Bucharest building inventory coverage", x=0.055, y=0.968, ha="left", fontsize=17, weight="bold")
    fig.text(0.055, 0.916, "Share of mapped buildings per local cell · Numbered markers identify municipal sectors.",
             fontsize=9, color="#475569")
    fig.text(0.055, 0.052, "Red points mark unresolved OSM outlines with overlapping Overture coverage. "
             "Cells with fewer than eight buildings are blank.", fontsize=8, color="#475569")
    fig.text(0.055, 0.026, "© OpenStreetMap contributors · Overture Maps Foundation · Esri Community Maps contributors · "
             "Microsoft Global ML Building Footprints · 3D-GloBFP", fontsize=7, color="#475569")
    fig.subplots_adjust(left=0.055, right=0.945, top=0.845, bottom=0.12, wspace=0.11)
    fig.savefig(inventory / "coverage_qa.png", dpi=180, facecolor="white")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, default=Path("outputs/inventory"))
    plot(parser.parse_args().inventory)
