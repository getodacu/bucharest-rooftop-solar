"""Projected roof sampling, height rasters, horizon casting, and simple roof facets."""

from dataclasses import dataclass
import math

import numpy as np
from numba import njit, prange
from pyproj import Geod, Transformer
import shapely
from shapely.affinity import affine_transform
from shapely.geometry import LineString, Point, Polygon, box
from rasterio.features import rasterize
from rasterio.transform import from_origin


TO_PROJECTED = Transformer.from_crs(4326, 3844, always_xy=True)


def projected_north(lon, lat):
    north_lon, north_lat, _ = Geod(ellps="WGS84").fwd(lon, lat, 0, 1000)
    x, y = TO_PROJECTED.transform(lon, lat)
    nx, ny = TO_PROJECTED.transform(north_lon, north_lat)
    return math.degrees(math.atan2(nx - x, ny - y))


@dataclass
class Grid:
    cell: float
    left: float
    top: float
    shape: tuple

    @classmethod
    def from_bounds(cls, bounds, cell, pad):
        west, south, east, north = bounds
        left = math.floor((west - pad) / cell) * cell
        top = math.ceil((north + pad) / cell) * cell
        width = math.ceil((east + pad - left) / cell)
        height = math.ceil((top - south + pad) / cell)
        return cls(cell, left, top, (height, width))

    @property
    def transform(self):
        return from_origin(self.left, self.top, self.cell, self.cell)

    @property
    def bounds(self):
        return (self.left, self.top - self.cell * self.shape[0],
                self.left + self.cell * self.shape[1], self.top)

    def pixels(self, xy):
        return np.column_stack(((xy[:, 0] - self.left) / self.cell,
                                (self.top - xy[:, 1]) / self.cell))

    def ground_at(self, ground, xy):
        pixels = self.pixels(xy) - 0.5
        col = np.clip(pixels[:, 0], 0, self.shape[1] - 1 - 1e-8)
        row = np.clip(pixels[:, 1], 0, self.shape[0] - 1 - 1e-8)
        c0, r0 = col.astype(int), row.astype(int)
        dc, dr = col - c0, row - r0
        return ((1 - dr) * ((1 - dc) * ground[r0, c0] + dc * ground[r0, c0 + 1])
                + dr * ((1 - dc) * ground[r0 + 1, c0] + dc * ground[r0 + 1, c0 + 1]))


def raster_surface(grid, obstacles, heights, ground=None, canopy=None):
    heights = np.asarray(heights)
    order = np.argsort(heights, kind="stable")
    shapes = [(obstacles[i], heights[i]) for i in order
              if np.isfinite(heights[i]) and heights[i] > 0 and not obstacles[i].is_empty]
    raised = np.zeros(grid.shape, dtype=np.float32)
    if shapes:
        rasterize(shapes, out=raised, transform=grid.transform)
    if canopy is not None:
        # Exclude canopy where a mapped volume occupies the scene cell.
        np.copyto(raised, canopy, where=raised == 0)
    if ground is not None:
        raised += ground
    return raised


def sample_areas(geometries, spacing):
    """Sample every roof–grid intersection and weight by its projected area."""
    bounds = shapely.bounds(geometries)
    starts = np.floor(bounds[:, :2] / spacing).astype(np.int64)
    stops = np.ceil(bounds[:, 2:] / spacing).astype(np.int64)
    spans = np.maximum(stops - starts, 1)
    counts = spans[:, 0] * spans[:, 1]
    owners = np.repeat(np.arange(len(geometries)), counts)
    index = np.arange(len(owners)) - np.repeat(np.cumsum(counts) - counts, counts)
    west = (starts[owners, 0] + index % spans[owners, 0]) * spacing
    south = (starts[owners, 1] + index // spans[owners, 0]) * spacing
    pieces = np.asarray(geometries, dtype=object)[owners].copy()
    multiple = counts[owners] > 1
    cells = shapely.box(west[multiple], south[multiple], west[multiple] + spacing, south[multiple] + spacing)
    pieces[multiple] = shapely.intersection(pieces[multiple], cells)
    area = shapely.area(pieces)
    valid = area > 0
    pieces, owners, area = pieces[valid], owners[valid], area[valid]
    points = shapely.centroid(pieces)
    outside = ~shapely.contains(pieces, points)
    points[outside] = shapely.point_on_surface(pieces[outside])
    return owners, shapely.get_coordinates(points), area


def ray_directions(n_azimuth, north_deg):
    azimuth = np.deg2rad(np.arange(n_azimuth) * 360 / n_azimuth + north_deg)
    return np.sin(azimuth), -np.cos(azimuth)


@njit(cache=True, parallel=True)
def cast_horizons(surface, points, heights, dx, dy, cell, distance, max_height):
    """DDA traversal returns the largest positive elevation tangent by azimuth."""
    n_points, n_azimuths = len(points), len(dx)
    rays = np.zeros((n_points, n_azimuths), dtype=np.float32)
    n_rows, n_cols = surface.shape
    for p in prange(n_points):
        x, y = points[p]
        x0, y0 = int(math.floor(x)), int(math.floor(y))
        ceiling = max_height - heights[p]
        if ceiling <= 0.005:
            continue
        for a in range(n_azimuths):
            sx = 1 if dx[a] >= 0 else -1
            sy = 1 if dy[a] >= 0 else -1
            stepx = cell / max(abs(dx[a]), 1e-12)
            stepy = cell / max(abs(dy[a]), 1e-12)
            next_x = (x0 + 1 - x if sx == 1 else x - x0) * stepx
            next_y = (y0 + 1 - y if sy == 1 else y - y0) * stepy
            col, row = x0, y0
            highest = 0.0
            while True:
                along = min(next_x, next_y)
                if along > distance or highest * along >= ceiling:
                    break
                if next_x <= along + 1e-8:
                    col += sx
                    next_x += stepx
                if next_y <= along + 1e-8:
                    row += sy
                    next_y += stepy
                if row < 0 or row >= n_rows or col < 0 or col >= n_cols:
                    break
                rise = surface[row, col] - heights[p]
                if rise > 0.005:
                    # The near limit avoids resolving subcell wall/receiver distances from a raster.
                    tangent = rise / max(along, cell / 2)
                    highest = max(highest, tangent)
            rays[p, a] = highest
    return rays


def horizon(grid, surface, xy, z, n_azimuths, range_m, north):
    dx, dy = ray_directions(n_azimuths, north)
    return cast_horizons(surface, grid.pixels(xy), z, dx, dy, grid.cell, range_m, float(surface.max()))


def vector_horizon(geometries, top_heights, xy, z, az_grid_deg, range_m, index=None, details=False):
    """Independent exact horizontal polygon intersection on a level-ground scene."""
    direction = math.radians(az_grid_deg)
    end = xy + range_m * np.array([math.sin(direction), math.cos(direction)])
    ray = LineString([xy, end])
    highest, selected, selected_distance = 0.0, -1, np.nan
    start = Point(xy)
    positions = range(len(geometries)) if index is None else index.query(ray, predicate="intersects")
    for position in positions:
        geometry, height = geometries[position], top_heights[position]
        if not np.isfinite(height) or height <= z + 0.005 or not geometry.intersects(ray):
            continue
        crossing = ray.intersection(geometry)
        distance = crossing.distance(start)
        tangent = (height - z) / max(distance, 1e-8)
        if tangent > highest:
            highest, selected, selected_distance = tangent, position, distance
    angle = math.degrees(math.atan(highest))
    return (angle, selected, selected_distance) if details else angle


def receiver_surfaces(buildings, obstacles, heights, obstacle_heights):
    """Partition each footprint into the upper surfaces of its recorded parts and outline."""
    own_parts = obstacles.groupby("building_id", sort=False).indices
    obstacle_geometry = obstacles.geometry.to_numpy()
    owners, geoms, tops = [], [], []
    for i, (building_id, geometry, height) in enumerate(zip(
        buildings["building_id"], buildings.geometry, heights
    )):
        if geometry is None or geometry.is_empty or not np.isfinite(height):
            continue
        positions = own_parts.get(building_id, ())
        if len(positions) == 1 and obstacles["obstacle_type"].iloc[positions[0]] == "outline":
            positions = ()
        remaining = geometry
        for position in sorted(positions, key=lambda j: -obstacle_heights[j]):
            part_top = obstacle_heights[position]
            if not np.isfinite(part_top):
                continue
            part = remaining.intersection(obstacle_geometry[position])
            if part.area > 0:
                owners.append(i)
                geoms.append(part)
                tops.append(part_top)
                remaining = remaining.difference(part)
            if remaining.is_empty:
                break
        if remaining.area > 0:
            owners.append(i)
            geoms.append(remaining)
            tops.append(height)
    return np.asarray(owners, dtype=np.int64), np.asarray(geoms, dtype=object), np.asarray(tops)


@dataclass
class Facet:
    geometry: object
    anchor_xy: tuple
    top_height_m: float
    pitch_deg: float
    aspect_deg: float
    grid_aspect_deg: float

    def surface_height(self, xy):
        aspect = math.radians(self.grid_aspect_deg)
        down = np.array([math.sin(aspect), math.cos(aspect)])
        return self.top_height_m - math.tan(math.radians(self.pitch_deg)) * ((xy - self.anchor_xy) @ down)

    @property
    def area(self):
        return self.geometry.area / math.cos(math.radians(self.pitch_deg))


def reconstruct(geometry, top, shape, rise, pitch, direction, orientation, north_deg, base=0.):
    """Fit continuous single-ridge/plane surfaces from sufficient mapped dimensions."""
    if not isinstance(shape, str) or shape not in ("skillion", "gabled", "hipped", "pyramidal"):
        return [], "unsupported_or_missing_shape"
    if geometry is None or geometry.geom_type != "Polygon" or geometry.interiors or geometry.area <= 0:
        return [], "complex_or_missing_footprint"
    if not np.isfinite(top) or not (np.isfinite(pitch) or np.isfinite(rise)):
        return [], "missing_roof_pitch_or_height"
    center = np.asarray(geometry.centroid.coords[0])
    if np.isfinite(direction) and shape != "pyramidal":
        aspect = float(direction) % 360
    elif (shape == "pyramidal" or (shape in ("gabled", "hipped") and isinstance(orientation, str)
                                 and orientation in ("along", "across"))):
        rect = np.asarray(geometry.minimum_rotated_rectangle.exterior.coords)
        edges = np.diff(rect, axis=0)
        lengths = np.linalg.norm(edges, axis=1)
        if shape != "pyramidal" and lengths.max() < 1.1 * lengths.min():
            return [], "ambiguous_ridge_axis"
        dx, dy = edges[lengths.argmax()]
        along = math.degrees(math.atan2(dx, dy)) - north_deg
        aspect = (along + (90 if shape == "pyramidal" or orientation == "along" else 0)) % 360
    else:
        return [], "missing_slope_or_ridge_direction"
    grid_aspect = math.radians(aspect + north_deg)
    s, c = math.sin(grid_aspect), math.cos(grid_aspect)
    to_local = [s, c, c, -s, -(s * center[0] + c * center[1]), -(c * center[0] - s * center[1])]
    to_projected = [s, c, c, -s, *center]
    local = affine_transform(geometry, to_local)
    u0, v0, u1, v1 = local.bounds
    width, length = u1 - u0, v1 - v0
    if min(width, length) <= 1 or local.area / (width * length) < (0.90 if shape in ("hipped", "pyramidal") else 0.80):
        return [], "poor_simple_roof_fit"
    if shape == "hipped" and length + 0.01 < width:
        return [], "hip_ridge_shorter_than_span"
    half = width / 2
    run = width if shape == "skillion" else half
    if shape == "pyramidal":
        if not np.isfinite(rise) or not 0 < rise <= top - base + 0.05:
            return [], "roof_dimensions_incompatible"
        pitch = math.degrees(math.atan2(rise, half))
    elif not np.isfinite(pitch):
        pitch = math.degrees(math.atan2(rise, run))
    predicted_rise = run * math.tan(math.radians(pitch))
    if (not 5 <= pitch <= 65 or predicted_rise > top - base + 0.05
            or (np.isfinite(rise) and abs(predicted_rise - rise) > max(1, 0.25 * rise))):
        return [], "roof_dimensions_incompatible"
    mid = u0 + half
    if shape == "skillion":
        planes = [(local, (u0, v0), 0, pitch)]
    elif shape == "gabled":
        planes = [(box(u0, v0, mid, v1), (mid, v0), 180, pitch),
                  (box(mid, v0, u1, v1), (mid, v0), 0, pitch)]
    elif shape == "hipped":
        lower, upper = v0 + half, v1 - half
        planes = [
            (Polygon([(u0, v0), (mid, lower), (mid, upper), (u0, v1)]), (mid, lower), 180, pitch),
            (Polygon([(u1, v0), (mid, lower), (mid, upper), (u1, v1)]), (mid, lower), 0, pitch),
            (Polygon([(u0, v0), (mid, lower), (u1, v0)]), (mid, lower), 270, pitch),
            (Polygon([(u0, v1), (mid, upper), (u1, v1)]), (mid, upper), 90, pitch),
        ]
    else:
        v_pitch = math.degrees(math.atan2(rise, length / 2))
        if not 5 <= v_pitch <= 65:
            return [], "roof_dimensions_incompatible"
        apex = (mid, (v0 + v1) / 2)
        planes = [
            (Polygon([(u0, v0), apex, (u0, v1)]), apex, 180, pitch),
            (Polygon([(u1, v0), apex, (u1, v1)]), apex, 0, pitch),
            (Polygon([(u0, v0), apex, (u1, v0)]), apex, 270, v_pitch),
            (Polygon([(u0, v1), apex, (u1, v1)]), apex, 90, v_pitch),
        ]
    facets = []
    for footprint, (u, v), turn, face_pitch in planes:
        clipped = local.intersection(footprint)
        if clipped.area <= 0:
            continue
        anchor = (center[0] + s * u + c * v, center[1] + c * u - s * v)
        facets.append(Facet(affine_transform(clipped, to_projected), anchor, top, face_pitch,
                            (aspect + turn) % 360, (aspect + turn + north_deg) % 360))
    if not np.isclose(sum(f.geometry.area for f in facets), geometry.area, rtol=1e-8, atol=1e-5):
        return [], "facet_area_failed_closure"
    return facets, "tag_facets"
