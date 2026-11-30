# Bucharest rooftop irradiation data manifest

| Source or product | Release evidence |
|---|---|
| Municipal boundaries, building footprints, heights, roof attributes and mapped trees | [OSM and Overture release metadata, fields, attribution and checksums](inventory.json) |
| Horizontal solar weather and independent monthly check | [PVGIS and NASA POWER requests and response hashes](weather.json) · [Weather cross-check](../outputs/weather/crosscheck.json) |
| Estimated heights, canopy and terrain | [Releases, access routes, licences and acquisition recovery](ancillary.json) · [Exact tile URLs and expected SHA-256 digests](../config/ancillary-downloads.csv) · [Processing and replay](../docs/ancillary-reproduction.md) |
| Iteration 2 height and imagery sources | [Source records, local acquisition hashes, reuse terms and bounded imagery audit](iteration2_sources.json) · [Source review and limitations](../docs/iteration2-sources.md) |
| Released geospatial data | [File hashes, sizes, row counts and verification](../outputs/verification/final_export_checks.json) · [Production settings](../outputs/experiments/production_settings.json) |

The building database combines mapped footprints, height sources and calculated irradiation. The raw source attributes and the per-building height provenance permit tracing a value back to its input. When copying the local exports, include the dataset attribution and reuse notice with the files. [Redistribution notice](ATTRIBUTION.md) · [Source review](../docs/sources.md)
