# Data attribution and redistribution notice

Keep this notice with any redistributed building, roof-facet, imagery, height, canopy, weather, or terrain data from this project. The files combine independent upstream sources; retain each source's credit and license link. The local inventory GeoParquets include OpenStreetMap and Overture footprint data and are distributed under ODbL 1.0. The optional GloBFP height values and canopy raster also carry separate CC BY 4.0 attribution. See the [machine-readable source records](../data-manifest/ancillary.json), [inventory manifest](../data-manifest/inventory.json), [weather manifest](../data-manifest/weather.json), [iteration 2 source ledger](../data-manifest/iteration2_sources.json), and [source review](../docs/iteration2-sources.md) for versions, source URLs, and checksums.

## Building inventory and mapped geometry

The derived inventory contains OpenStreetMap and Overture building outlines and parts. Credit:

> © OpenStreetMap contributors, Overture Maps Foundation, Esri Community Maps contributors, and Microsoft Global ML Building Footprints.

The mapped building database is available under the [Open Database License (ODbL) 1.0](https://opendatacommons.org/licenses/odbl/1-0/). Overture's [building-theme attribution guidance](https://docs.overturemaps.org/attribution/#buildings) identifies the underlying source attribution. The OSM source is the [Geofabrik Romania extract](https://download.geofabrik.de/europe/romania.html); OSM attribution and license guidance are at [openstreetmap.org/copyright](https://www.openstreetmap.org/copyright). The retained Overture source records identify OSM, Esri Community Maps, and Microsoft Global ML Buildings lineage. Keep these credits with any redistributed derivative database.

## 3D-GloBFP v2 heights

The optional estimated heights are from Yangzi Che et al. (2025), *3D-GloBFP: the first global three-dimensional building footprint dataset*, v2, modeled for 2020, DOI [10.5281/zenodo.15487037](https://doi.org/10.5281/zenodo.15487037), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This local derivative clips tile 1202 to the Bucharest municipal boundary plus 1 km, normalizes the source height field, and adds stable local feature IDs. State those changes when reusing the extracted data. The release itself reports that footprints are supplemented from Microsoft, OpenStreetMap, Google–Microsoft Open Buildings, and EUBUCCO.

## Meta and WRI canopy height

Meta and World Resources Institute (WRI). 2026. *Version 2 High Resolution Canopy Height Maps (CHMv2).* Source imagery for CHM © 2016 Vantor. Accessed 2026-11-30. Available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The processed file is a mosaic of selected source tiles, maximum-resampled to a cropped 3 m EPSG:3844 grid. It preserves the source validity mask, retains valid zero heights, and sets invalid output cells to -9999. State these modifications when redistributing the processed raster. Source record and access route: [AWS Open Data Registry](https://registry.opendata.aws/dataforgood-fb-forestsv2/).

## Copernicus DEM GLO-30 sensitivity surface

The derived terrain layer uses the Copernicus GLO-30 2021 digital surface model. Copernicus describes this input as including buildings, infrastructure, and vegetation; the local product is a smoothed DSM-derived sensitivity surface, not a bare-earth model. The GLO-30 license requires the following adapted-product notice when the modified data are communicated or redistributed:

> produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved

The license also requires this liability sentence in any license or legal warning covering the public distribution or communication of the adapted WorldDEM-30 product:

> The organisations in charge of the Copernicus programme by law or by delegation do not incur any liability for any use of the Copernicus WorldDEM-30.

The local sensitivity layer masks model outlines and parts and canopy cells, fills masked cells from nearby DSM values, then smooths the result. It is distributed only as a terrain sensitivity derivative. Refer to the [Copernicus DEM license and citation guidance](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM), the [AWS registry](https://registry.opendata.aws/copernicus-dem/), and the [source-file readme](https://copernicus-dem-30m.s3.amazonaws.com/readme.html).

## Solar radiation

PVGIS data are free with no restrictions on use under the [PVGIS usage conditions](https://joint-research-centre.ec.europa.eu/photovoltaic-geographical-information-system-pvgis/general-information/usage-conditions-data-protection_en). Credit the Photovoltaic Geographical Information System (PVGIS) of the European Commission Joint Research Centre. The satellite-derived SARAH3 source is a separate [EUMETSAT CM SAF record under CC BY 4.0](https://wui.cmsaf.eu/safira/action/viewDoiDetails?acronym=SARAH_V003); cite Pfeifroth et al. (2023), *Surface Radiation Data Set - Heliosat (SARAH) - Edition 3*, [DOI 10.5676/EUM_SAF_CM/SARAH/V003](https://doi.org/10.5676/EUM_SAF_CM/SARAH/V003). PVGIS 5.3 and the SARAH3 data were accessed 2026-11-30.

NASA POWER is used only for the monthly weather-source sensitivity. The NASA-managed [Registry of Open Data on AWS entry for NASA POWER](https://registry.opendata.aws/nasa-power/) states that there are no restrictions on use, access, or download, requests citation of POWER, and lists the dataset under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). NASA POWER's [AWS documentation](https://power.larc.nasa.gov/docs/services/aws/) says its services, including APIs, use the common Analysis Ready Datastore and that APIs process and deliver data from that datastore. Its [monthly API documentation](https://power.larc.nasa.gov/docs/services/api/temporal/monthly/) identifies NASA CERES SYN1deg as a solar-data source. Taken together, these product-level terms and service documents support reuse of this POWER API output under CC BY 4.0; they do not independently license upstream files obtained outside POWER. Credit NASA Langley Research Center's Prediction of Worldwide Energy Resources (POWER) Project and identify the service, version, product, and access date: monthly API v2.10.1, CERES SYN1deg, accessed 2026-11-30. Follow the [NASA POWER referencing guide](https://power.larc.nasa.gov/docs/referencing/), and see the [data FAQ](https://power.larc.nasa.gov/docs/faqs/data/).

## Iteration 2 height and imagery sources

### Copernicus Urban Atlas Building Block Height 2021

The height sensitivity uses a local subset of the Copernicus Land Monitoring Service Urban Atlas Building Block Height 2021 Bucharest item. Credit the European Union's Copernicus Land Monitoring Service information, identify the product and the [Copernicus Data Space Ecosystem](https://dataspace.copernicus.eu/) access point, and state that the local subset and analysis modify the source. The source policy allows commercial use under its full, open and free data policy and requires attribution, notice of modifications, and no implication of EU endorsement. The [product item](https://land.copernicus.eu/en/products/urban-atlas/building-height-2021) and [data policy](https://land.copernicus.eu/en/data-policy) provide the authoritative terms.

Suggested notice:

> Contains modified European Union's Copernicus Land Monitoring Service information, Urban Atlas Building Block Height 2021, Bucharest item; accessed 2026-11-30 through the Copernicus Data Space Ecosystem. © European Union. This work does not imply official endorsement by the European Union.

### OpenAerialMap orthomosaic

The `Raul Doamnei-LIDL` orthomosaic was contributed by Alex and published through the Open Imagery Network. OAM makes OIN imagery available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and specifies attribution to Open Imagery Network contributors. Include the item name, contributor, acquisition dates, OAM/OIN credit, license link, and any changes when reusing imagery. Source item file: [GeoTIFF](https://oin-hotosm-temp.s3.us-east-1.amazonaws.com/6807c9a5cd738b2388b1156e/0/6807c9a5cd738b2388b1156f.tif); [OAM license terms](https://openaerialmap.org/legal/).

Suggested notice:

> Alex and Open Imagery Network contributors, *Raul Doamnei-LIDL*, acquired 2025-04-21/22, accessed 2026-11-30, CC BY 4.0. Image windows and audit annotations are project modifications.

## Separate license records

This notice is a practical redistribution aid. It does not replace the source license texts. The ODbL building database, CC BY sources, PVGIS output, and Copernicus-derived sensitivity surface retain their distinct terms and attribution requirements. ATL03 v7 / ICESat-2 was screened but no ICESat-2 file was acquired or included in this project output.
