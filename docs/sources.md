# Source records and reuse

This page records the inputs that are not covered in detail by the building inventory or weather pages. The machine-readable records are in [ancillary.json](../data-manifest/ancillary.json), [inventory.json](../data-manifest/inventory.json), and [weather.json](../data-manifest/weather.json). Use the standalone [redistribution notice](../data-manifest/ATTRIBUTION.md) when sharing the local GeoParquets and raster derivatives.

## Acquisition recovery and replay

An initial roughly 1.47 GB acquisition of older Romania, Portugal, and San Marino data was started, then stopped when the public 3D-GloBFP v2 record identified tile 1202 as the needed Bucharest tile. The v2 world-grid index was checked, the provider MD5 was verified against the Figshare tile, and the local extraction uses v2 fields only; no v1 fields were used. Some public downloads failed through the default sandbox because DNS resolution was unavailable; the needed downloads completed through approved HTTPS access. The original run did not retain per-object transfer logs with a complete route and timing history.

The ancillary files and their file times were recovered from the shared local cache on 2026-11-30. Source URLs and checksums were confirmed against the release metadata, official catalogs, and file hashes. The reproducible retrieval specification is [ancillary-downloads.csv](../config/ancillary-downloads.csv); [fetch_ancillary_inputs.py](../scripts/fetch_ancillary_inputs.py) downloads public HTTPS objects with resume support and checks SHA-256 before renaming them into `data/raw/`.

The preparation order avoids a boundary dependency cycle: fetch and extract OSM first, use its Bucharest relation to prepare the optional GloBFP and CHMv2 products, then build the reconciled inventory. The terrain preparation additionally requires that inventory's obstacle polygons. The full sequence and a replay check are in [ancillary-reproduction.md](ancillary-reproduction.md). A cold-cache smoke test downloaded and verified the small GloBFP grid index and one canopy date-sidecar object; it did not cold-download every large raster or archive. The verified local raw files and the replayable downloader are the recovery evidence for the full set.

```sh
sh scripts/fetch_building_inputs.sh
.venv/bin/python scripts/extract_osm.py
.venv/bin/python scripts/fetch_ancillary_inputs.py
.venv/bin/python scripts/prepare_globfp.py
.venv/bin/python scripts/build_inventory.py --globfp data/processed/inventory/globfp.parquet
.venv/bin/python scripts/prepare_canopy.py
.venv/bin/python scripts/prepare_terrain.py \
  --dem data/raw/copernicus-dem/Copernicus_DSM_COG_10_N44_00_E025_00_DEM.tif \
  --dem data/raw/copernicus-dem/Copernicus_DSM_COG_10_N44_00_E026_00_DEM.tif
```

`outputs/verification/ancillary_preparation_checks.json` records byte-identical replays for GloBFP and terrain. The canopy replay matched all 73,782,492 cells, valid-mask bits, grid metadata, and imagery dates, although the TIFF file bytes differed because of encoding. It reported zero value or mask differences. The checks use the existing verified raw cache; they are not an end-to-end clean-network acquisition test.

## 3D-GloBFP v2

3D-GloBFP estimates individual building heights for 2020. Bucharest falls in tile 1202, whose archive is downloaded from [Figshare file 54038246](https://ndownloader.figshare.com/files/54038246); the tile grid is in the [v2 Zenodo record](https://zenodo.org/records/15487037). The archive checksum is checked before it is clipped. `prepare_globfp.py` intersects source polygons with the municipality buffered by 1,000 m in EPSG:3844, keeps positive non-null source heights and valid geometries, and retains the source geometries in EPSG:4326. The local stable key includes the tile ID, original feature ID, the first 12 hex characters of SHA-256 over the raw geometry WKB, and the height rounded to six decimals. This preserves duplicate FIDs that have different heights or geometries. The local result contains 175,345 records; its hash and other input identities are in the machine manifest.

The Zenodo record is v2, dated 2025-05-22, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite: Che, Y., Li, X., Liu, X., Wang, Y., Liao, W., Zheng, X., Zhang, X., Xu, X., Shi, Q., Zhu, J., Zhang, H., Yuan, H., & Dai, Y. (2025). *3D-GloBFP: the first global three-dimensional building footprint dataset* (Version 2). Zenodo. [https://doi.org/10.5281/zenodo.15487037](https://doi.org/10.5281/zenodo.15487037). The source record says the v2 footprints supplement data from Microsoft Global ML Building Footprints, OpenStreetMap, Google–Microsoft Open Buildings, and EUBUCCO. The GloBFP heights are an optional matched input, not a replacement for locally supported OSM or Overture height fields.

## Meta and WRI canopy height

The input is [CHMv2](https://registry.opendata.aws/dataforgood-fb-forestsv2/), Meta and World Resources Institute's 2026 v2 high-resolution canopy map. The four zoom-10 tiles and their imagery-date GeoJSONs are listed with SHA-256 hashes in `ancillary.json` and the download CSV. The official AWS object layout is `.../dinov3_global_chm_v2_ml3/chm/{quadkey}.tif` with date metadata at `.../dinov3_global_chm_v2_ml3/metadata/{quadkey}.geojson`. Source TIFFs are 32,768 by 32,768 pixels in EPSG:3857 at about 1.1943 m; their values are UInt8, they have no nodata value, and validity comes from an internal dataset mask.

`prepare_canopy.py` uses the OSM municipal envelope expanded by 2 km, rounded outward to the 3 m grid in EPSG:3844. It warps through an alpha band, takes maximum canopy height on the target grid, preserves valid zero heights, and writes -9999 only where all contributing source pixels are invalid. The output is 8,209 columns by 8,988 rows. Intersecting and unioning the imagery-date polygons against the rectangular output extent gives complete date coverage: 70.807% is dated 2019-02-19 and 29.193% is dated 2019-05-03. Dates elsewhere in those four large source tiles do not intersect this crop. This imagery vintage describes the canopy input and should not be read as a current tree inventory.

The registry applies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and specifies this source imagery credit: Meta and World Resources Institute (WRI), 2026, *Version 2 High Resolution Canopy Height Maps (CHMv2)*; source imagery © 2016 Vantor. Accessed 2026-11-30. State the grid mosaic, maximum resampling, crop, CRS change, and validity handling as modifications when redistributing the processed raster.

### Isolated tree-point comparison

The comparison is reproducible with:

```sh
.venv/bin/python scripts/compare_osm_trees_canopy.py
```

It starts from 49,139 cached OSM `natural=tree` point features, excludes 339 points covered by an accepted outline or building part, and assesses 48,800 isolated points. The 3 m canopy raster supplies valid support at the point or within 5 m for 48,743 points (99.88%). Of those supported points, 36,656 have a valid height of at least 2 m at the point (75.2%) and 41,910 have at least one such pixel within 5 m (86.0%). There are 42,562 parsable OSM `height` tags with valid CHMv2 support. The local CHMv2 maximum within 5 m minus the OSM height has a median of +2.0 m, mean +1.98 m, 10th percentile -6 m, 90th percentile +11 m, and mean absolute difference 5.76 m. See [the summary](../outputs/verification/canopy_osm_tree_agreement.json) and [point-level evidence](https://github.com/getodacu/bucharest-rooftop-solar/releases/download/iteration-2/canopy_osm_tree_agreement.parquet).

This is a coverage and source-consistency check, not independent tree-height validation. The point records are map features; the canopy product estimates canopy height from 2019 imagery. Spatial coincidence does not establish that either value is a ground-truth measurement.

## Copernicus DEM GLO-30

Two public tiles are used: N44/E025 and N44/E026. They are Copernicus GLO-30 2021 Cloud-Optimized GeoTIFFs, acquired primarily by TanDEM-X during 2011–2015. Copernicus defines this product as a digital surface model that includes buildings, infrastructure, and vegetation; it is not bare earth. Use the exact two URLs and hashes in `ancillary.json`. The open [AWS registry](https://registry.opendata.aws/copernicus-dem/) documents the public S3 copy and its [readme](https://copernicus-dem-30m.s3.amazonaws.com/readme.html). Cite the [Copernicus DEM DOI](https://doi.org/10.5270/ESA-c5d3d65).

The 30 m layer is only a terrain sensitivity input. The reproducible recipe masks model outline and part polygons with a 15 m margin and CHMv2 cells with a maximum of at least 2 m, fills masked gaps from the nearest unmasked DSM cell, then applies a 60 m Gaussian smoothing. The raster metadata and sidecar label it as an approximate, smoothed DSM-derived surface, not bare-earth truth. It covers every padded pilot scene with finite data. The model subtracts each ROI median when it runs the paired comparison.

The Copernicus license requires specific notices when the WorldDEM-30 source or an adapted product is communicated or redistributed. The exact adapted-product wording and the accompanying required liability sentence are included in [ATTRIBUTION.md](../data-manifest/ATTRIBUTION.md), even though this terrain layer is a sensitivity analysis.

## Solar radiation and optional height validation

PVGIS 5.3 queried `PVGIS-SARAH3` at Bucharest for 2005–2023. Its usage conditions state that the information is free with no use restrictions and request attribution to PVGIS of the European Commission Joint Research Centre. The underlying CM SAF SARAH3 record is [CC BY 4.0 by EUMETSAT](https://wui.cmsaf.eu/safira/action/viewDoiDetails?acronym=SARAH_V003); its citation is Pfeifroth, U., Kothe, S., Drücke, J., Trentmann, J., Schröder, M., Selbach, N., & Hollmann, R. (2023), *Surface Radiation Data Set - Heliosat (SARAH) - Edition 3*, DOI [10.5676/EUM_SAF_CM/SARAH/V003](https://doi.org/10.5676/EUM_SAF_CM/SARAH/V003). The site, hourly request, monthly checks, and locally cached bytes are in [weather.json](../data-manifest/weather.json). The [PVGIS terms](https://joint-research-centre.ec.europa.eu/photovoltaic-geographical-information-system-pvgis/general-information/usage-conditions-data-protection_en) and [manual](https://joint-research-centre.ec.europa.eu/photovoltaic-geographical-information-system-pvgis/using-pvgis-5/pvgis-5-user-manual_en) are linked there as well.

NASA POWER's monthly `ALLSKY_SFC_SW_DWN` series is a separate sensitivity check, not the production weather source. The request, v2.10.1 release identity, CERES SYN1deg product, checksum, and outputs are in `weather.json`. The NASA-managed [Registry of Open Data on AWS entry for NASA POWER](https://registry.opendata.aws/nasa-power/) explicitly states that there are no restrictions on use, access, or download, requests citation, and lists [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). NASA POWER's [AWS documentation](https://power.larc.nasa.gov/docs/services/aws/) says its services, including APIs, use the common Analysis Ready Datastore and that APIs process and deliver data from that datastore. The [monthly API documentation](https://power.larc.nasa.gov/docs/services/api/temporal/monthly/) identifies NASA CERES SYN1deg as a source for solar parameters. Taken together, these product-level terms and service documents support reuse of this POWER API comparison output under CC BY 4.0; they do not independently license upstream files obtained outside POWER. Attribute NASA Langley Research Center's POWER Project and cite the service, version, product, and access date: monthly API v2.10.1, CERES SYN1deg, accessed 2026-11-30, as requested by NASA's [referencing guide](https://power.larc.nasa.gov/docs/referencing/). The [POWER data FAQ](https://power.larc.nasa.gov/docs/faqs/data/) describes the solar-data lineage.

ATL03 v7 ICESat-2 photon data were screened but not acquired for this run. Acquisition, orbit and support limitations, the local Bucharest precedent, and the resulting decision are recorded separately in [the ICESat-2 review](icesat-review.md). No file or result from ATL03 is present in the solar estimates.

## Building-data lineage

The footprint source manifest remains [inventory.json](../data-manifest/inventory.json). The OSM snapshot and Overture buildings-theme extract carry ODbL obligations and upstream attribution. Overture's buildings data retain OSM, Esri Community Maps, and Microsoft Global ML Building Footprints provenance in their source fields. For derived building GeoParquets, keep the ODbL notice and the source credits together; see [ATTRIBUTION.md](../data-manifest/ATTRIBUTION.md), [OSM's copyright page](https://www.openstreetmap.org/copyright), and [Overture's attribution and licensing page](https://docs.overturemaps.org/attribution/).
