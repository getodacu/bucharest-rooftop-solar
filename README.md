# Rooftop solar irradiation in Bucharest

This project estimates typical incident shortwave energy per square metre of roof surface in the Municipality of Bucharest. It applies the same 2005–2023 weather to a fixed November 2026 building inventory. A horizontal estimate uses projected footprint area. A reconstructed pitched surface uses its sloping area. All local data products are for screening at the resolution and completeness of the mapped geometry.

## Citywide research, iteration 2

The second release compares building shadows and tree canopy across all **174,295 buildings in six sectors**, using twelve reserved neighbourhood windows and a finer numerical run on all 206 tiles. **86,489 buildings qualify for a shaded annual estimate**, covering 31.24 km² or 72.3% of mapped roof area. That adds 4,648 buildings and 0.857 km² net. The accompanying monthly series uses one consistent model per roof. [Iteration 2 results, recommendations and reproduction commands](docs/iteration2-results.md) · [Original research plan](docs/citywide-iteration-2.md)

Download the [study output archive](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/bucharest-solar-outputs.zip) for both versions of the GeoParquet data, the inventory and audit layers, the offline atlas, and supporting tables. The archive preserves the `outputs/` paths used in the runbook and includes the [source attribution](outputs/ATTRIBUTION.md).

| Iteration 2 product | Use |
|---|---|
| [Download the interactive Bucharest Solar Atlas](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/bucharest-solar-atlas.html) | Switch between irradiation, shaded-estimate coverage and consistently sunny roofs for any season or the full year. Select a 400 m cell to inspect individual buildings. The HTML file works offline in a current browser. |
| [Building estimates and scenario ranges](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_buildings.parquet) | Use `screened_shaded_annual_kwh_m2` for annual screening, `estimate_model` for the coherent monthly series, and `stable_sunniest_fifth_annual` for a scenario-tested sector shortlist. |
| [Sector transitions](outputs/experiments/iteration2_release_sector_period.csv) · [Annual map](outputs/figures/iteration2_sector_annual_support.png) | Compare newly supported, lost and unresolved roofs by count and projected area. |
| [Copernicus height matches](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/height_bbh_city_matches.parquet) · [Source notes](docs/iteration2-sources.md) | Join by `building_id` for cell counts, median heights and within-roof variation. |
| [Release checks](outputs/experiments/iteration2_release_checks.json) · [Canopy rank comparisons](outputs/experiments/iteration2_release_rank_opportunity.csv) | Check inputs, sector denominators, period sums and rank eligibility. |

## First release downloads

Every one of the **174,295 mapped buildings** has annual, seasonal and monthly values. The citywide unshaded horizontal reference is **1,431.0 kWh/m² per year**. Building shadows were calculated on all **206 tiles**, including exterior obstructions. The release selects shaded blocks for **81,840 buildings** and a whole-roof facet estimate for **one building**. Together they cover **70.3% of projected area**. The other **92,454 buildings** carry the common unshaded baseline, an explicit fallback reason and diagnostic shadow estimates. Treating those fallback values as evidence of sunny roofs would distort a ranking.

Winter shading had the greatest relative effect in Lipscani. The median winter loss was **11.3%**, compared with **3.1%** in Drumul Taberei and **8.8%** in Primăverii. Assumed heights, canopy and roof geometry could each alter rankings materially. On the separate Tei holdout, a finer angular and distance calculation changed the annual estimate by less than 4.15 kWh/m² for 90% of the roofs. [Full research report](docs/research-report.md) · [Pilot and holdout evidence](outputs/experiments/)

| First release product | Contents |
|---|---|
| [Citywide building estimates](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_buildings_v1.parquet) | One GeoParquet row per mapped building, including geometry, sector, selected model, height provenance, irradiation per m², incident kWh, competing estimates and quality flags. |
| [Horizontal baseline](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_baseline.parquet) | All 174,295 footprints with their common horizontal annual, seasonal and monthly reference. |
| [Mapped roof facets](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_facets.parquet) | 103 faces on 20 buildings, including 99 faces on partial roofs. Each face has matched flat and unshaded comparators. |
| [Canopy proximity](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_canopy_proximity.parquet) | One row per building with 2019 canopy proximity and coverage flags. Join by `building_id`. |
| [Six-sector audit](outputs/inventory/coverage_by_sector.csv) | Counts, areas, source agreement, usable heights, roof attributes and boundary-crossing records. [Sector and class breakdown](outputs/inventory/coverage_by_sector_class.csv) |
| [Source manifest](data-manifest/README.md) | Pinned public inputs, release-specific reuse terms, attribution, access routes and checksums. [Source notes](docs/sources.md) · Include the [redistribution notice](data-manifest/ATTRIBUTION.md) when sharing data. |
| [Independent checks](outputs/verification/final_export_checks.json) | Export hashes and counts, geometry and ID reconciliation, area and energy checks. [Fresh-environment pilot reproduction](outputs/verification/isolated_pilot_reproduction.json) |

In the building layer, `irradiation_annual_kwh_m2` and its `djf`, `mam`, `jja` and `son` counterparts hold the selected estimate. Inspect `estimate_model`, `fallback_reason` and `height_source` before comparing buildings. `block_annual_kwh_m2` retains the central height scenario wherever computed. The data use the metric Stereo 70 coordinate system (EPSG:3844). [Methods and field definitions](docs/model-method.md)

### Milestone evidence

| Milestone | Result |
|---|---|
| M1 · Inputs and design | Public releases acquired and checked. [Source manifest](data-manifest/) · [Comparison design and thresholds](config/solar_experiments.json) |
| M2 · Audit and baseline | Six sectors, 174,295 unique receivers with baseline values, annual and seasonal closure verified. [Coverage audit](outputs/inventory/coverage_by_sector.csv) · [Baseline checks](outputs/verification/baseline_checks.json) |
| M3 · Controlled pilots | Three fixed cohorts, 2,540 buildings, matched scenarios, analytical tests and independent rays. [Paired experiments](outputs/experiments/pilot_pair_metrics.csv) · [Reference ray results](outputs/experiments/independent_ray_energy.csv) |
| M4 · Holdout and city | Tei passed the declared comparison tolerances, all 206 city tiles completed and the facet subset was exported. [Holdout tests](outputs/experiments/holdout_pair_metrics.csv) · [City completion](outputs/experiments/city_run_summary.json) |
| M5 · Reproduction and release | Independent inventory and three-pilot reproductions matched. Published GeoParquet checks passed, with a clean populated-tile replay and two identical resumed city exports. [Pilot hashes](outputs/verification/isolated_pilot_reproduction.json) · [City replay evidence](outputs/experiments/city_orchestration_replay.json) · [Release checks](outputs/verification/final_export_checks.json) |

## Reproduction environment

Run commands from the repository root. The reference run uses CPython 3.12 on macOS arm64. The project requires a C compiler only if a wheel for a scientific dependency is unavailable on the target platform. The original production inputs are available by anonymous public download. Iteration 2 also checks Copernicus Urban Atlas heights, available through a free Copernicus Data Space sign-in.

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements.lock
mkdir -p data/raw/weather data/processed logs
curl --fail --remove-on-error --silent --show-error --location \
  --max-time 180 --retry 2 --retry-max-time 300 --config config/weather-downloads.curl
.venv/bin/python scripts/weather.py
```

The weather download specification contains the exact requests. Before adopting a redownloaded series, compare its checksum with the [weather manifest](data-manifest/weather.json). The parser checks the returned product, units, horizon setting and all 166,536 expected hours. The repository includes summary tables, maps and verification receipts. Raw downloads and intermediate spatial caches are generated locally. The building-level exports are available in the study output archive and can be rebuilt with the pinned inputs and stage commands. [Weather analysis](docs/weather.md)

The [ancillary source notes](docs/sources.md) document tile selection, recovered acquisition history, imagery dates, validity masks and comparison evidence. Keep the [redistribution notice](data-manifest/ATTRIBUTION.md) with shared local data products.

### Inventory and baseline

```sh
sh scripts/fetch_building_inputs.sh
.venv/bin/python scripts/extract_osm.py
.venv/bin/python scripts/fetch_ancillary_inputs.py
.venv/bin/python scripts/prepare_globfp.py
.venv/bin/python scripts/prepare_canopy.py
```

Prepare the 2020 GloBFP extract before building the final inventory. The matched height comparison automatically determines whether floor counts or model heights take precedence for apartments and other buildings.

```sh
.venv/bin/python scripts/build_inventory.py --globfp data/processed/inventory/globfp.parquet
.venv/bin/python scripts/plot_inventory.py
.venv/bin/python scripts/weather_crosscheck.py
.venv/bin/python scripts/solar.py self-test
.venv/bin/python scripts/solar.py baseline
```

The auditable inventory includes disposition tables for rejected or ambiguous features, original source IDs, linked parts, projected geometries, duplicate cases, height comparisons and separate count and area summaries. [Inventory methods and fallbacks](docs/inventory.md) · [Input identifiers, attribution and checksums](data-manifest/inventory.json)

### Pilot, holdout and resumable city run

```sh
.venv/bin/python scripts/prepare_terrain.py \
  --dem data/raw/copernicus-dem/Copernicus_DSM_COG_10_N44_00_E025_00_DEM.tif \
  --dem data/raw/copernicus-dem/Copernicus_DSM_COG_10_N44_00_E026_00_DEM.tif
.venv/bin/python scripts/solar.py pilot --canopy data/processed/canopy/canopy_height_3m.tif
.venv/bin/python scripts/solar.py holdout
.venv/bin/python scripts/solar.py terrain --terrain data/processed/terrain/terrain_sensitivity_30m.tif
.venv/bin/python scripts/solar.py city --canopy data/processed/canopy/canopy_height_3m.tif --max-tiles 6
.venv/bin/python scripts/solar.py city --canopy data/processed/canopy/canopy_height_3m.tif
.venv/bin/python scripts/solar.py boundary
.venv/bin/python scripts/solar_ray_qa.py
.venv/bin/python scripts/assess_solar_experiments.py all
.venv/bin/python scripts/canopy_proximity.py
.venv/bin/python scripts/compare_osm_trees_canopy.py
.venv/bin/python scripts/verify_solar_outputs.py
MPLBACKEND=Agg .venv/bin/python scripts/plot_solar_results.py all
cp data-manifest/ATTRIBUTION.md outputs/ATTRIBUTION.md
```

The limited city command demonstrates the checkpoint. Starting directly with the unrestricted command also works. Rerun it with the same inputs and settings after interruption. Completed numerical tiles have a GeoParquet and a metadata receipt in the corresponding `outputs/tiles/` subdirectory. The final publication step screens material roof overlap and keeps the candidate values in the released file. Use `--output` on the pilot, holdout and city stages to keep another experiment's selections and products separate. [Experiment design](config/solar_experiments.json) · [Validation commands and field checks](docs/verification.md)
