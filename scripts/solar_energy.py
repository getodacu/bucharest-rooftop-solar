"""Hourly incidence and reusable monthly energy tables for cached roof horizons."""

from functools import lru_cache

import numpy as np
from numba import njit, prange


PERIODS = {
    "annual": tuple(range(12)),
    "djf": (11, 0, 1),
    "mam": (2, 3, 4),
    "jja": (5, 6, 7),
    "son": (8, 9, 10),
}


def incident_beam(beam, solar_elevation, solar_azimuth, pitch, aspect):
    if pitch == 0:
        return beam
    slope = np.deg2rad(pitch)
    sine = np.sin(solar_elevation)
    # Bound the unstable horizontal-to-normal conversion at very low solar elevations.
    dni = np.minimum(beam / np.maximum(sine, np.sin(np.deg2rad(3))), 1400)
    cosine_incidence = (np.cos(slope) * sine + np.sin(slope) * np.cos(solar_elevation)
                        * np.cos(solar_azimuth - np.deg2rad(aspect)))
    return dni * np.maximum(cosine_incidence, 0)


class Radiation:
    def __init__(self, frame, elevation_step, albedo):
        self.year, years = np.asarray(frame["year"]), np.unique(frame["year"])
        self.month = np.asarray(frame["month"], dtype=int) - 1
        self.group = (self.year - years.min()) * 12 + self.month
        self.year_start = int(years.min())
        self.n_years = len(years)
        if years.max() - self.year_start + 1 != self.n_years:
            raise ValueError("Missing years in the climate window")
        self.azimuth = np.deg2rad(np.asarray(frame["azimuth_deg"]))
        self.elevation = np.deg2rad(np.asarray(frame["elevation_deg"]))
        self.beam = frame["beam"].to_numpy()
        self.diffuse_month = np.bincount(self.group, weights=frame["diffuse"] / 1000,
                                         minlength=self.n_years * 12)
        self.ghi_month = np.bincount(self.group, weights=frame["ghi"] / 1000,
                                    minlength=self.n_years * 12)
        self.elevation_step = elevation_step
        self.albedo = albedo

    @property
    def baseline(self):
        return self.ghi_month.reshape(self.n_years, 12).mean(axis=0)

    @lru_cache(maxsize=32)
    def table(self, n_azimuths, pitch=0., aspect=0., separate_years=False):
        n_elevations = round(90 / self.elevation_step) + 1
        indices_azimuth = np.floor(self.azimuth * n_azimuths / (2 * np.pi) + 0.5).astype(int) % n_azimuths
        indices_elevation = np.maximum(
            np.ceil(np.rad2deg(self.elevation) / self.elevation_step).astype(int), 1
        )
        shape = (n_azimuths, n_elevations, self.n_years * 12)
        flat = np.ravel_multi_index((indices_azimuth, indices_elevation, self.group), shape)
        energy = incident_beam(self.beam, self.elevation, self.azimuth, pitch, aspect) / 1000
        binned = np.bincount(flat, weights=energy, minlength=np.prod(shape)).reshape(shape)
        if not separate_years:
            binned = binned.reshape(*shape[:2], self.n_years, 12).mean(axis=2)
        above = np.cumsum(binned[:, ::-1], axis=1)[:, ::-1]
        above[:, :-1] = above[:, 1:]
        above[:, -1] = 0
        return np.ascontiguousarray(above)

    def evaluate(self, tangents, weights, owners, count, pitch=0., aspect=0., separate_years=False):
        n_azimuths = tangents.shape[1]
        table = self.table(n_azimuths, pitch, aspect, separate_years)
        cutoff = np.rint(np.rad2deg(np.arctan(tangents)) / self.elevation_step).astype(np.int16)
        direct = integrate_beam(cutoff, table)
        area = np.bincount(owners, weights=weights, minlength=count)
        beam = np.stack([
            np.bincount(owners, weights=column * weights, minlength=count) for column in direct.T
        ], axis=1)
        sky = sky_factor(tangents, pitch, aspect)
        view = np.bincount(owners, weights=sky * weights, minlength=count)
        cosine = np.cos(np.deg2rad(pitch))
        diffuse_month, ghi_month = self.diffuse_month, self.ghi_month
        if not separate_years:
            diffuse_month = diffuse_month.reshape(-1, 12).mean(axis=0)
            ghi_month = ghi_month.reshape(-1, 12).mean(axis=0)
        diffuse = view[:, None] * diffuse_month
        reflected = area[:, None] * ghi_month * self.albedo * (1 - cosine) / 2
        unshaded = (table[:, 0, :].sum(axis=0) + diffuse_month * (1 + cosine) / 2
                    + ghi_month * self.albedo * (1 - cosine) / 2)
        return beam, diffuse, reflected, area, view, unshaded


@njit(cache=True, parallel=True)
def integrate_beam(cutoff, lookup):
    n_points, n_azimuths = cutoff.shape
    n_slots = lookup.shape[-1]
    direct = np.zeros((n_points, n_slots), dtype=np.float64)
    for p in prange(n_points):
        for a in range(n_azimuths):
            row = lookup[a, cutoff[p, a]]
            for month in range(n_slots):
                direct[p, month] += row[month]
    return direct


def sky_factor(tangents, pitch, aspect):
    if pitch == 0:
        return np.mean(1 / (1 + tangents ** 2), axis=1, dtype=np.float64)
    slope = np.deg2rad(pitch)
    ray_azimuths = np.arange(tangents.shape[1]) * 2 * np.pi / tangents.shape[1]
    horizontal = np.sin(slope) * np.cos(ray_azimuths - np.deg2rad(aspect))
    vertical = np.cos(slope)
    bottom = np.maximum(np.arctan(-horizontal / vertical), 0)
    top = np.maximum(np.arctan(tangents), bottom)
    removed = horizontal * ((top - bottom) / 2 + (np.sin(2 * top) - np.sin(2 * bottom)) / 4)
    removed += vertical * (np.sin(top) ** 2 - np.sin(bottom) ** 2) / 2
    return np.clip((1 + vertical) / 2 - 2 * removed.mean(axis=1), 0, 1)
