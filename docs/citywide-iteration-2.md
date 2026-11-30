# Citywide research plan for Bucharest rooftop irradiation

The first release calculated building shadows on all 206 tiles in the Municipality of Bucharest. It could publish a shaded estimate for 81,841 of 174,295 mapped buildings, covering 70.3% of projected roof area. **Iteration 2 should measure where better heights, tree cover and roof geometry make annual and seasonal estimates reliable enough to use in each of the six sectors.** The primary outcomes are the net gain in supported buildings and projected area, and the stability of roof rankings in previously untested neighbourhoods. [First research report](research-report.md) · [Release checks](../outputs/verification/final_export_checks.json)

## Where to start

Of the 92,454 buildings assigned an unshaded reference, 92,448 changed too much when plausible building heights were varied. Six more had unresolved overlapping geometry. Sector 5 has the most reference-only buildings. Sector 1 has the largest reference-only roof area. Together they account for 46,143 buildings, or 49.9% of the reference-only inventory. [Release by sector and fallback reason](../outputs/verification/city_model_coverage_verified.csv)

| Sector | Reference-only buildings | Their projected area (km²) | Sector roof area with a shaded estimate | Height-sensitive roofs containing a full 10 m cell |
|---|---:|---:|---:|---:|
| 1 | 22,916 | 3.26 | 67.9% | 479 |
| 2 | 17,981 | 2.66 | 64.3% | 418 |
| 3 | 12,393 | 1.83 | 75.0% | 397 |
| 4 | 9,504 | 1.39 | 76.2% | 246 |
| 5 | 23,227 | 2.54 | 56.7% | 200 |
| 6 | 6,433 | 1.12 | 82.9% | 243 |
| **City** | **92,454** | **12.81** | **70.3%** | **1,983** |

The last column comes from a new citywide test. The native 10 m grid of the 2021 Copernicus Urban Atlas Building Block Height product spans the inventory. Only **1,983 of the 92,448 height-sensitive footprints (2.1%)** enclose a whole grid cell, even counting a cell that touches the footprint boundary. Those roofs cover 1.78 km². A more permissive rule, under which the roof occupies at least 80% of a cell, admits **14,036 (15.2%)**. Roofs with courtyards were tested with the holes intact. These are candidate counts. A qualifying pixel still needs a valid height, a plausible acquisition date and agreement with independent evidence. [Six-sector screen](../outputs/experiments/urban_atlas_grid_screen.csv) · [Bucharest catalogue item](https://stac.dataspace.copernicus.eu/v1/collections/clms_ua_building-height_europe_10m_3yearly_v1/items/CLMS_UA_BBH_S2021_R10m_RO001L1_BUCURESTI_03035_V02_R03_20260226)

## Proposed experiments and decisions

### 1. Set aside neighbourhoods across all six sectors

Use the November 2026 building IDs, the existing 1 km inventory of exterior obstructions and the 2005–2023 PVGIS weather. Compare changes on the same roofs with the same weather. Start with **two new holdout windows per sector**, drawn before tuning. Sample across footprint size, density, height provenance and tree cover so the test includes small houses, apartment blocks, industrial roofs, courtyards and municipal edges. Use measurable geometry for buildings with an unknown use. Keep the 850 m shadow buffers of the test and development windows disjoint and exclude the old pilot and Tei areas from testing. Use the draw probabilities when estimating citywide effects from the sample. Add windows where a building type has too few independent examples. Where reusable independent imagery is available, count missing or extra outlines and report them alongside the fixed-inventory results. [Inventory methods](inventory.md) · [Pilot and holdout design](../config/solar_experiments.json)

### 2. Improve heights for roofs and for buildings that shade them

Use Sector 5 tile `486_268` for development. It contains 3,031 reference-only roofs. Pair it with tile `489_273`, whose Sector 1 portion contains 1,120 such roofs. Both are deliberately difficult cases. The 12 reserved windows supply the transfer test. [Building and tile IDs](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/solar_buildings_v1.parquet)

For each target roof, update its own height and linked parts, then test an update to surrounding buildings alone, then apply both together. Start with large buildings that cast shadows onto several uncertain roofs. For the Copernicus raster, compare whole-cell and 80%-overlap matches, check invalid values, acquisition vintage and within-roof variation, and retain existing mapped or floor-derived heights as comparators. The catalogue and grid metadata were readable anonymously. The advertised product download returned HTTP 401 without a token. A public self-service download and inspection of the pixels is the next acquisition step. [Grid and access record](../data-manifest/urban_atlas_height_grid.json) · [Product manual and reuse terms](https://land.copernicus.eu/en/technical-library/product-user-manual-building-block-height-2021/@@download/file)

For small roofs, compare the existing class or area height assumptions with simple local estimates using footprint size, density and available floor counts. Mask known heights and their duplicate source records in held-out areas. Measure signed bias, mean and 90th-percentile absolute error in metres, and how often the proposed height range contains the reference height. Report by sector and roof size. Sector 2 supplied 5,317 of the 7,698 reported heights in the first study, so a random split of tagged buildings would overweight its mapping practices. Narrow a height range only where held-out evidence supports it. Shared OSM tags measure source agreement. [Height provenance and comparisons](research-report.md) · [Matched height evidence](../outputs/inventory/height_validation_metrics.csv)

### 3. Test trees and roof shape where they can change the decision

In Primăverii, adding assumed seasonal canopy retained just 55% of the sunniest fifth among 100 tree-adjacent roofs. Yet 170,022 buildings citywide have a canopy cell within 20 m. Choose test roofs using crown height relative to the roof, distance and direction towards the sun. Run building-only, seasonal-canopy and opaque-canopy cases on the same roofs, including low-shade controls. Test combined height and canopy changes on the most sensitive groups. Report winter and summer rank changes separately and carry the 2019 imagery date and assumed leaf transmission into the output. [Canopy pilot and citywide proximity evidence](research-report.md)

The first release reconstructed 103 faces on 20 buildings, with one complete roof. For a larger facet experiment, Romania’s National Center of Cartography documents a Bucharest 3D mesh from its 2023 aerial survey. Treat this as a lead until a public self-service download, reuse terms, vertical reference and sample coverage are verified. With suitable data, compare reconstructed roof planes with matched horizontal surfaces and report the share of each parent roof actually resolved. Elsewhere, test plausible pitch and ridge directions on stratified samples and publish the resulting ranges. Use sources available under the original open-data terms throughout. [Mapped facet evidence](../outputs/experiments/tag_facet_candidate_checks.csv) · [National mapping agency case study](https://eurogeographics.org/casestudies/redefining-urban-insight-with-cutting-edge-spatial-technologies-in-romania/)

### 4. Decide what transfers and publish the city comparison

| Decision | Evidence |
|---|---|
| Does the computation transfer? | On reserved windows compare production settings with finer reference runs. Reuse the existing ceilings for median and 90th-percentile differences of 3 and 12 kWh/m² annually, and 2 and 8 kWh/m² in each season. Require rank correlation of at least 0.92 and retention of at least 80% of the sunniest fifth on comparable, rankable roofs. Report support by sector and building type, with uncertainty grouped by spatial window. |
| Does the new input improve a building estimate? | Require a lower mean absolute height error on the same held-out controls. Before adopting a narrower range, specify its intended coverage and test the observed coverage by building group. Apply the existing roof sampling, overlap and scenario checks, including the 10% annual and 20% seasonal height-spread limits. Report gains and losses in both count and projected area. |
| Is a result usable for a particular season? | Of the height-sensitive fallbacks, 4,856 already pass the annual height-spread limit and fail at least one season. Add period-specific eligibility flags alongside an internally consistent monthly, seasonal and annual series. This makes those roofs candidates for annual review while preserving their winter or other seasonal uncertainty. |
| What physical accuracy can be claimed? | Compare reusable, independently measured rooftop irradiance with modelled values for the same dates, sensor plane and position. An unobstructed station can check the weather input. If suitable rooftop records are unavailable, report numerical convergence, geometry agreement and scenario sensitivity as the available evidence. |

Run supported methods through the existing resumable 206-tile pipeline. Release a versioned building GeoParquet with one row per original ID, model and source provenance, period flags, scenario ranges and fallback reasons. Rank irradiation in kWh/m² within comparable, supported roof surfaces. Identify roofs that stay in the sunniest fifth across plausible height and canopy cases. Publish a sector table and map of gains, losses and unresolved roofs by both count and projected area. Check ID reconciliation, tile seams, shadows from exterior buildings, period sums and a clean replay. Where a candidate fails the holdout, identify which missing measurement would most improve neighbourhood coverage. [Numerical thresholds](../config/solar_experiments.json) · [City runbook and verification](../README.md)

## Reproducing the planning figures

From the repository root, run `.venv/bin/python scripts/screen_urban_atlas_grid.py` against the local building export produced by release `b451702`. The script uses the pinned catalogue grid and footprint geometries to write the sector CSV. [Screening code](../scripts/screen_urban_atlas_grid.py) · [Sector CSV](../outputs/experiments/urban_atlas_grid_screen.csv) · [Building data attribution](../data-manifest/ATTRIBUTION.md)

Generated using European Union's Copernicus Land Monitoring Service information, with funding by the European Union. [Urban Atlas Building Block Height 2021](https://doi.org/10.2909/c5215520-98e9-4035-be56-d28156cd4dcd)
