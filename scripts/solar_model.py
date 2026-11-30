"""Model irradiation on the fixed building inventory and its buffered obstacle scene."""

from dataclasses import dataclass, replace
import math
from pathlib import Path
import platform
import resource
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import Resampling, reproject
import shapely
from shapely.geometry import box

from solar_energy import PERIODS, Radiation
from solar_geometry import (
    Grid, TO_PROJECTED, horizon, projected_north, raster_surface, receiver_surfaces, reconstruct,
    sample_areas,
)

INVENTORY_FIELDS = [
    "building_id", "sector", "building_class", "geometry_status", "roof_area_m2", "height_m",
    "height_low_m", "height_high_m", "height_source", "roof_shape", "roof_height_m", "roof_pitch_deg",
    "roof_direction_deg", "roof_orientation", "facet_eligible", "facet_support", "osm_id", "overture_id", "geometry",
    "base_height_m", "roof_shape_source", "roof_height_source", "roof_pitch_source",
    "roof_direction_source", "roof_orientation_source",
]


@dataclass(frozen=True)
class Settings:
    cell_m: float
    spacing_m: float
    azimuth_bins: int
    buffer_m: float
    elevation_step_deg: float
    albedo: float
    height_scenario: str = "central"

    @property
    def height_field(self):
        fields = {"central": "height_m", "low": "height_low_m", "high": "height_high_m"}
        return fields.get(self.height_scenario, "height_m")


@dataclass
class RoofRun:
    frame: pd.DataFrame
    obstacles: gpd.GeoDataFrame
    sample_owner: np.ndarray
    sample_xy: np.ndarray
    sample_z: np.ndarray
    sample_rays: np.ndarray
    timing: dict


def rss_gib():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 2**30 if platform.system() == "Darwin" else rss / 2**20


def zone_bounds(center_lon_lat, width):
    x, y = TO_PROJECTED.transform(*center_lon_lat)
    return (x - width / 2, y - width / 2, x + width / 2, y + width / 2)


def numeric(frame, key):
    if key not in frame:
        return np.full(len(frame), np.nan)
    return pd.to_numeric(frame[key], errors="coerce").to_numpy(dtype=float, na_value=np.nan)


def period_columns(monthly, name, unit="kwh_m2", months=True):
    values = {f"{name}_{period}_{unit}": np.sum(monthly[:, cols], axis=1)
              for period, cols in PERIODS.items()}
    if months:
        values.update({f"{name}_m{i + 1:02d}_{unit}": monthly[:, i] for i in range(12)})
    return values


def read_gridded(paths, grid, resampling, overlap):
    if not paths:
        return None
    data = np.full(grid.shape, np.nan, dtype=np.float32)
    for path in paths:
        with rasterio.open(path) as raster:
            layer = np.full(grid.shape, np.nan, dtype=np.float32)
            reproject(
                rasterio.band(raster, 1), layer, src_nodata=raster.nodata, dst_transform=grid.transform,
                dst_crs="EPSG:3844", dst_nodata=np.nan, resampling=resampling,
            )
            if overlap == "max":
                np.fmax(data, layer, out=data)
            else:
                np.copyto(data, layer, where=np.isfinite(layer))
    return data


class Model:
    def __init__(self, buildings, obstacles, weather, config, trees=None, canopy=(), terrain=()):
        self.buildings = gpd.read_parquet(
            buildings, columns=[*INVENTORY_FIELDS, "outline_overlap_count", "outline_overlap_max_iou"]
        ).reset_index(drop=True)
        if (self.buildings.crs.to_epsg() != 3844 or self.buildings["building_id"].isna().any()
                or self.buildings["building_id"].duplicated().any()):
            raise ValueError("Expected a unique building inventory in EPSG:3844")
        self.obstacles = gpd.read_parquet(
            obstacles, columns=[*INVENTORY_FIELDS, "obstacle_id", "obstacle_type", "inside_city"]
        ).reset_index(drop=True)
        if self.obstacles.crs.to_epsg() != 3844:
            raise ValueError("Expected obstacles in EPSG:3844")
        self.config = config
        self.settings = Settings(**config["resolution"])
        self.weather = Radiation(pd.read_parquet(weather), self.settings.elevation_step_deg,
                                 self.settings.albedo)
        self.north = projected_north(*config["model_origin_lon_lat"])
        self.building_index_by_id = pd.Series(self.buildings.index, index=self.buildings["building_id"])
        self.points = self.buildings.representative_point()
        self.x, self.y = self.points.x.to_numpy(), self.points.y.to_numpy()
        self.trees = None
        self.canopy, self.terrain = tuple(canopy), tuple(terrain)
        if trees is not None and Path(trees).exists():
            self.trees = gpd.read_parquet(trees).to_crs(3844).reset_index(drop=True)
        self.obstacle_index = self.obstacles.sindex

    def indices(self, bounds):
        x0, y0, x1, y1 = bounds
        return np.flatnonzero((self.x >= x0) & (self.x < x1) & (self.y >= y0) & (self.y < y1))

    def queue(self):
        size = self.config["core_tile_m"]
        valid = np.isfinite(self.x) & np.isfinite(self.y)
        tile = pd.DataFrame({
            "x": np.floor(self.x[valid] / size).astype(int),
            "y": np.floor(self.y[valid] / size).astype(int),
            "position": np.flatnonzero(valid),
        })
        for (i, j), rows in tile.groupby(["x", "y"], sort=True):
            yield f"{i}_{j}", (i * size, j * size, (i + 1) * size, (j + 1) * size), rows["position"].to_numpy()
        if not valid.all():
            yield "no_geometry", None, np.flatnonzero(~valid)

    def local_obstacles(self, grid):
        positions = self.obstacle_index.query(box(*grid.bounds), predicate="intersects")
        return self.obstacles.iloc[np.sort(positions)].reset_index(drop=True)

    def tree_shapes(self, grid):
        trees = self.trees
        if trees is None or trees.empty:
            return [], np.empty(0)
        radius_default = self.config["tree_extremes"]["crown_radius_fallback_m"]
        positions = trees.sindex.query(box(*grid.bounds).buffer(20), predicate="intersects")
        trees = trees.iloc[np.sort(positions)]
        height = numeric(trees, "height_m")
        radius = numeric(trees, "crown_diameter_m") / 2
        height = np.where(np.isfinite(height) & (height >= 2) & (height <= 45), height,
                          self.config["tree_extremes"]["height_fallback_m"])
        radius = np.where(np.isfinite(radius) & (radius >= 1) & (radius <= 15), radius, radius_default)
        return shapely.buffer(trees.geometry.to_numpy(), radius), height

    def vegetation(self, grid, kind):
        if kind == "observed":
            measured = read_gridded(self.canopy, grid, Resampling.max, "max")
            if measured is None:
                return None
            minimum = self.config["tree_extremes"]["minimum_gridded_canopy_m"]
            return np.where(np.isfinite(measured) & (measured >= minimum) & (measured <= 45), measured, 0)
        if kind == "mapped":
            geometry, height = self.tree_shapes(grid)
            return raster_surface(grid, geometry, height)
        return None

    def baseline(self, indices):
        b = self.buildings.iloc[indices]
        monthly = np.broadcast_to(self.weather.baseline, (len(b), 12)).copy()
        valid = b.geometry.notna() & ~b.geometry.is_empty
        area = numeric(b, "roof_area_m2")
        valid &= np.isfinite(area) & (area > 0)
        monthly[~valid.to_numpy()] = np.nan
        return pd.DataFrame({
            "building_id": b["building_id"].to_numpy(),
            **period_columns(monthly, "baseline"),
            **period_columns(monthly * area[:, None], "baseline_incident", "kwh", months=False),
        })

    def heights(self, records, settings):
        values = numeric(records, settings.height_field)
        if settings.height_scenario.startswith("imputed_"):
            masks = pd.util.hash_pandas_object(records["building_id"], index=False).to_numpy() % 2 == 0
            low = masks if settings.height_scenario.endswith("_a") else ~masks
            imputed = records["height_source"].eq("imputed").fillna(False).to_numpy()
            values = np.where(imputed, np.where(low, numeric(records, "height_low_m"),
                                                numeric(records, "height_high_m")), values)
        elif settings.height_scenario == "globfp_stress":
            selected = records["height_source"].str.contains("globfp", case=False, na=False).to_numpy(dtype=bool)
            minimum = np.nan_to_num(numeric(records, "base_height_m")) + 0.5
            lowered = np.maximum(minimum, values - self.config["globfp_bias_stress_reduction_m"])
            values = np.where(selected, np.minimum(values, lowered), values)
        return values

    def block(self, indices, bounds, settings=None, tree_mode=None, use_terrain=False, exterior_mask=None,
              keep_rays=False):
        started = time.perf_counter()
        settings = self.settings if settings is None else settings
        buildings = self.buildings.iloc[indices].reset_index(drop=True)
        result = self.baseline(indices)
        result["roof_sample_area_m2"] = 0.0
        result["roof_sample_count"] = 0
        result["higher_start_cell_sample_fraction"] = np.nan
        result["density_150m"] = np.nan
        if bounds is None:
            columns = period_columns(np.full((len(indices), 12), np.nan), "block")
            result = result.assign(**columns, sky_view_factor=np.nan, block_beam_annual_kwh_m2=np.nan,
                                   block_diffuse_annual_kwh_m2=np.nan)
            return RoofRun(result, self.obstacles.iloc[[]], np.array([], dtype=int), np.empty((0, 2)),
                           np.array([]), np.empty((0, settings.azimuth_bins)),
                           {"seconds": time.perf_counter() - started, "samples": 0, "obstacles": 0,
                            "peak_rss_gib": rss_gib()})
        xmin, ymin, xmax, ymax = bounds
        geometry_bounds = buildings.total_bounds
        xmin, ymin = min(xmin, geometry_bounds[0]), min(ymin, geometry_bounds[1])
        xmax, ymax = max(xmax, geometry_bounds[2]), max(ymax, geometry_bounds[3])
        grid = Grid.from_bounds((xmin, ymin, xmax, ymax), settings.cell_m,
                                settings.buffer_m + 2 * settings.cell_m)
        obstacles = self.local_obstacles(grid)
        if exterior_mask is not None:
            obstacles = obstacles[~obstacles["obstacle_id"].isin(exterior_mask)].reset_index(drop=True)
        top_buildings = self.heights(buildings, settings)
        top_obstacles = self.heights(obstacles, settings)
        surface_owner, surfaces, surface_height = receiver_surfaces(
            buildings, obstacles, top_buildings, top_obstacles
        )
        terrain = read_gridded(self.terrain, grid, Resampling.bilinear, "first") if use_terrain else None
        if terrain is not None:
            if not np.isfinite(terrain).all():
                raise ValueError("Terrain sensitivity tile lacks full ground coverage")
            terrain -= float(np.median(terrain))
        base_surface = raster_surface(grid, obstacles.geometry.to_numpy(), top_obstacles)
        if tree_mode is not None:
            canopy = self.vegetation(grid, tree_mode)
            if canopy is None:
                raise ValueError(f"No {tree_mode} canopy layer")
            surface = np.where(base_surface > 0, base_surface, canopy).astype("float32")
        else:
            surface = base_surface
        if terrain is not None:
            surface = surface + terrain
        if len(surfaces):
            local_owner, xy, area = sample_areas(surfaces, settings.spacing_m)
            owners = surface_owner[local_owner]
            z = surface_height[local_owner]
            if terrain is not None:
                z = z + grid.ground_at(terrain, xy)
            rays = horizon(grid, surface, xy, z, settings.azimuth_bins, settings.buffer_m, self.north)
            pixels = grid.pixels(xy).astype(int)
            above = surface[pixels[:, 1], pixels[:, 0]] > z + 0.05
        else:
            owners, xy, area, z = np.array([], dtype=int), np.empty((0, 2)), np.array([]), np.array([])
            rays = np.empty((0, settings.azimuth_bins), dtype=np.float32)
            above = np.array([], dtype=bool)
        beam, diffuse, reflection, model_area, sky, _ = self.weather.evaluate(rays, area, owners, len(result))
        with np.errstate(invalid="ignore", divide="ignore"):
            columns = period_columns((beam + diffuse + reflection) / model_area[:, None], "block")
            result = result.assign(
                **columns, sky_view_factor=sky / model_area, roof_sample_area_m2=model_area,
                block_beam_annual_kwh_m2=beam.sum(axis=1) / model_area,
                block_diffuse_annual_kwh_m2=diffuse.sum(axis=1) / model_area,
                roof_sample_count=np.bincount(owners, minlength=len(result)),
                higher_start_cell_sample_fraction=np.bincount(owners, weights=above * area,
                                                              minlength=len(result)) / model_area,
            )
        usable = np.isfinite(self.x[indices]) & np.isfinite(self.y[indices])
        if usable.any():
            pixel = grid.pixels(np.column_stack((self.x[indices][usable], self.y[indices][usable]))).astype(int)
            d = int(round(self.config["density_square_half_width_m"] / settings.cell_m))
            area_lookup = np.pad((base_surface > 0).astype(np.int32), ((1, 0), (1, 0)))
            area_lookup = np.cumsum(np.cumsum(area_lookup, axis=0, dtype=np.int32), axis=1, dtype=np.int32)
            x0, x1 = pixel[:, 0] - d, pixel[:, 0] + d + 1
            y0, y1 = pixel[:, 1] - d, pixel[:, 1] + d + 1
            counts = area_lookup[y1, x1] - area_lookup[y0, x1] - area_lookup[y1, x0] + area_lookup[y0, x0]
            result.loc[usable, "density_150m"] = counts / (2 * d + 1)**2
        metrics = {"seconds": time.perf_counter() - started, "samples": len(area),
                   "obstacles": len(obstacles), "peak_rss_gib": rss_gib()}
        return RoofRun(result, obstacles, owners, xy, z, rays if keep_rays else rays[:0], metrics)

    def model_facets(self, building, settings, variant=None, part=None):
        """Replace a simple receiver volume while keeping its neighboring obstacle geometry fixed."""
        receiver = building if part is None else part
        shape = receiver.get("roof_shape")
        rise, pitch, direction = (receiver.get(column) for column in
                                  ("roof_height_m", "roof_pitch_deg", "roof_direction_deg"))
        orientation = receiver.get("roof_orientation")
        top = float(receiver["height_m"]) if pd.notna(receiver["height_m"]) else np.nan
        base_value = receiver.get("base_height_m")
        base = float(base_value) if pd.notna(base_value) else 0.
        if variant is not None:
            shape, rise, direction, (orientation, pitch) = "gabled", np.nan, np.nan, variant
        geometry = receiver.geometry
        if geometry is None or geometry.is_empty:
            return [], "complex_or_missing_footprint"
        name = receiver.get("obstacle_id")
        values = (float(value) if pd.notna(value) else np.nan for value in (rise, pitch, direction))
        facets, status = reconstruct(geometry, top, shape, *values, orientation, self.north, base)
        if not facets:
            return [], status
        # A minimum-of-planes roof has a supporting tangent plane at every sample.
        # It cannot shadow that sample in any front-facing direction.
        grid = Grid.from_bounds(geometry.bounds, settings.cell_m, settings.buffer_m + 2 * settings.cell_m)
        obstacles = self.local_obstacles(grid)
        if part is None:
            own = obstacles[obstacles["building_id"] == building["building_id"]]
            if len(own) > 1 and (numeric(own, "height_m").max() - numeric(own, "height_m").min() > 0.5):
                return [], "complex_stacked_receiver_parts"
            other = obstacles[obstacles["building_id"] != building["building_id"]]
            exposed = geometry
        else:
            other = obstacles[obstacles["obstacle_id"] != name]
            above = other[(other["building_id"] == building["building_id"]) & (other["height_m"] >= top)]
            exposed = geometry.intersection(building.geometry)
            if not above.empty:
                exposed = exposed.difference(shapely.union_all(above.geometry))
            if exposed.area < 1:
                return [], "part_shadowed_by_own_upper_surfaces"
        surface = raster_surface(grid, other.geometry.to_numpy(), numeric(other, "height_m"))
        result = []
        for index, facet in enumerate(facets):
            face = facet.geometry.intersection(exposed)
            if face.area <= 0:
                continue
            owner, xy, weight = sample_areas(np.asarray([face], dtype=object), settings.spacing_m)
            position = facet.surface_height(xy)
            area = weight / np.cos(np.deg2rad(facet.pitch_deg))
            actual = horizon(grid, surface, xy, position, settings.azimuth_bins, settings.buffer_m, self.north)
            flat = horizon(grid, surface, xy, np.full(len(xy), top), settings.azimuth_bins,
                           settings.buffer_m, self.north)
            beam, diffuse, reflection, _, sky, unshaded = self.weather.evaluate(
                actual, area, owner, 1, facet.pitch_deg, facet.aspect_deg
            )
            flat_beam, flat_diffuse, _, _, _, _ = self.weather.evaluate(flat, weight, owner, 1)
            result.append({
                "geometry": face, "building_id": building["building_id"],
                "sector": building["sector"], "building_class": building["building_class"],
                "obstacle_id": name, "facet_index": index + 1, "roof_shape": shape,
                "roof_pitch_deg": facet.pitch_deg, "aspect_true_deg": facet.aspect_deg,
                "height_source": receiver["height_source"], "receiver_top_height_m": top,
                "projected_area_m2": float(weight.sum()), "facet_area_m2": float(area.sum()),
                "sky_view_factor": float(sky[0] / area.sum()),
                "facet_beam_annual_kwh_m2": float(beam.sum() / area.sum()),
                "facet_diffuse_annual_kwh_m2": float(diffuse.sum() / area.sum()),
                "facet_reflected_annual_kwh_m2": float(reflection.sum() / area.sum()),
                "facet_monthly": (beam[0] + diffuse[0] + reflection[0]) / area.sum(),
                "unshaded_facet_monthly": unshaded,
                "matched_flat_monthly": (flat_beam[0] + flat_diffuse[0]) / weight.sum(),
                **{key: receiver.get(key) for key in (
                    "roof_shape_source", "roof_height_source", "roof_pitch_source",
                    "roof_direction_source", "roof_orientation_source",
                )},
            })
        return result, status if result else "no_exposed_roof_facet"

    def with_settings(self, overrides):
        return replace(self.settings, **overrides)
