# ICESat-2 / Bucharest roof-height validation screen

Reviewed 30 November 2026 for the optional ICESat-2 check in the research handoff. This is a source screen, not an independent reanalysis of the photon observations.

## Finding

The public Marius Comper project is useful as a **local precedent and target-finding aid**, but it does not publish a QA-ready per-building height table or a downloadable paired roof/ground photon sample on the page reviewed. Its numeric examples are public narrative claims and should not be treated as a redistributable observation table or as scored validation records.

The page says it uses the strong beams from 32 Bucharest summer passes in 2019–2026. For its illustrated pass, it identifies 9 July 2024 at 12:38 local time, a 20.1 km Bucharest crossing, and 49,546 photons. It reports that the line crosses the Palace of Parliament for 216 m and returns from two roof levels at 121 m and 147 m above sea level; nearby streets are reported at 74 m and 80 m. The same passage says the laser rarely reaches the ground along the Palace, and the building's 84 m highest point is not on this line. This is a useful plausibility example, but not a strict co-located roof/ground pair or a table of building heights.

The article's displayed sources are NASA ATL03/ATL08 v7, SlideRule Earth, OpenStreetMap, and EGM2008 via PROJ. On the reviewed page, no CSV/GeoJSON download, row-level photon/segment table, exact coordinates or building identifiers, uncertainty field, or explicit license for the article's derived measurements is exposed. Search within the page found no “CSV”, “download”, or “license” text. Its content is therefore evidence of what the author reports, not permission to copy or redistribute an unseen derived dataset. The article's line graphic and address search should not be reverse-engineered into measurement rows for scoring.

## What is reusable

NASA's underlying ATL03 observations are reusable independently of the Comper website. ATL03 v7 supplies photon latitude, longitude, time, and height above the WGS 84 ellipsoid. NSIDC states the data are shared openly without restriction and asks users to cite the product; NASA's science-data policy says data from a NASA-led mission are CC0 unless a restrictive notice or license is attached. The official NSIDC/CMR metadata states direct granule access requires a free NASA Earthdata Login. Comper identifies SlideRule as public access without an account, while NASA lists SlideRule's on-demand ICESat-2 processing API as a public tool. In a live check on 30 November 2026, the SlideRule web client's Request page displayed “Log in to choose a product” before ATL03 product selection or request submission. SlideRule's current API reference documents `sliderule.init(..., is_public=True)` as anonymous mode. I then made one bounded uncredentialed API request to test the documented endpoint (details below); it received HTTP 403 with `Invalid or missing authorization`. No photons were returned. This is the observed service result; no login, retry with credentials, or alternative route was attempted.

Public CMR discovery did find candidate ATL03 v7 granules without authentication. The collection concept ID is `C3326974349-NSIDC_CPRD`. This no-login CMR query returned 46 granule metadata hits for a roughly 0.8 km × 1.1 km box around `(26.09, 44.42)` and a 2019-05-01 through 2026-09-30 interval:

```text
https://cmr.earthdata.nasa.gov/search/granules.umm_json?collection_concept_id=C3326974349-NSIDC_CPRD&bounding_box=26.09,44.42,26.10,44.43&temporal=2019-05-01T00:00:00Z,2026-09-30T23:59:59Z&page_size=5&sort_key=-start_date
```

The first returned record was `ATL03_20260908080252_13183206_007_01.h5_dpyQXxz6`, with granule time 2026-09-08 08:02:51.832–08:11:21.796 UTC; its filename identifies RGT 1318 and cycle 32. This result proves that candidate granules exist for a small Bucharest area. CMR's granule polygons describe a buffered orbit swath rather than the individual photon coordinates, so this metadata cannot prove that a beam crossed a particular building or yielded a roof/ground pair. NSIDC's collection metadata marks these data as openly usable with citation but still requires a free Earthdata login for direct granule access. No credentials were requested or supplied.

For a same-date candidate, a narrower CMR search for 9 July 2024 returned `ATL03_20240709093405_03352402_007_01.h5`, 2024-07-09 09:34:03.936–09:42:34.162 UTC (RGT 335, cycle 24, region 02). I sent one uncredentialed SlideRule request to the documented cluster endpoint `https://sliderule.slideruleearth.io/source/atl03x`. The JSON body was a `parms` object with that single `resources` granule, a small polygon `[26.124–26.126 E, 44.419–44.421 N]` (about 160 m × 220 m), `t0=2024-07-09T09:34:03Z`, `t1=2024-07-09T09:42:34Z`, `beams=[gt1l,gt1r,gt2l,gt2r,gt3l,gt3r]`, and `cnf=-1`. SlideRule returned HTTP `403`, content type `text/html`, body `Invalid or missing authorization` (32 bytes). No photons were returned and no raw sample was cached. The API documentation describes `is_public=True` and `sliderule.source(..., path='/source')` for requests, and `atl03x` documents the needed geospatial/time filters; this uncredentialed request nevertheless denied access. Do not treat CMR discovery or the article's narrative as a substitute for the missing paired photon data.

The page says it uses OSM building outlines to avoid counting roofs as trees. OSM building geometry is ODbL: attribute OpenStreetMap and its contributors, and preserve the ODbL obligations for adapted/redistributed database content. The OSM license applies to those geometries, not to NASA ATL03 or automatically to Comper's own custom derived outputs. No license statement for those custom outputs was found on the reviewed project page.

## Candidate extraction and comparison controls

If the study elects to run its own validation, use a small pilot of buildings where the photon line crosses a broad, mapped roof and an adjacent, open ground patch. The target observation can be derived as a robust roof-photon elevation minus same-pass ground-photon elevation. Use the height difference directly in one common vertical reference; convert to EGM2008 only if comparing absolute elevations to a source in that datum. This avoids confusing ATL03 ellipsoidal elevation with above-ground building height.

For every candidate, retain the ATL03 release/granule, acquisition time, reference ground track (RGT), cycle, beam, segment/photon identifiers, and extraction/query definition. SlideRule's photon output documents `rgt`, `cycle`, `track`, `segment_id`, `segment_dist`, `time`, `latitude`, `longitude`, `height`, `atl03_cnf`, `quality_ph`, `atl08_class`, `x_atc`, `y_atc`, and `solar_elevation`; retain the classification/quality fields used for filtering. Restrict the check to the documented summer acquisition period and the building inventory/image vintage that matches each selected pass. Use the same beam and pass for roof and ground; keep roof photons well inside a footprint rather than at an OSM polygon edge; exclude trees, water, and ambiguous mixed returns around the roof and ground controls. The article itself notes an approximately 11 m illuminated footprint and position errors of a few metres, so narrow roofs and close tree/building edges are poor candidates. ATL08 ground/canopy classes are not building-roof labels; use ATL03 photon elevations plus an independently sourced footprint mask.

Report how many buildings actually have an eligible roof/ground pair and their total area. Score only those buildings, with signed and absolute differences and a clear vertical-datum statement. This is sparse along-track validation; do not extrapolate it as citywide height accuracy. Record the flight date and source imagery/building inventory dates because a pass from any year 2019–2026 may postdate or predate rooftop changes.

## Sources checked

- Marius Comper, [Bucharest seen by NASA's laser: the height of its buildings and trees, photon by photon](https://mariuscomper.uk/laser-peste-bucuresti/en/) (page states updated 25 October 2026; observed 30 November 2026).
- NSIDC, [ATL03 v7 product page](https://nsidc.org/data/atl03/versions/7), including DOI `10.5067/ATLAS/ATL03.007`, ellipsoidal height description, access requirement, and citation/subset guidance.
- NASA, [ICESat-2 Standard Data Products](https://icesat-2.gsfc.nasa.gov/science/data-products), defining ATL03 photon latitude/longitude/elevation and ATL08 land/vegetation outputs.
- SlideRule, [ICESat-2 module/API guide](https://docs.slideruleearth.io/user-guide/icesat2), documenting photon-subsetting by space/time, ATL03 v7 support, and photon output fields.
- SlideRule, [Python API reference](https://docs.slideruleearth.io/api-reference/sliderule), documenting the `is_public` anonymous-client option and `/source` endpoint.
- NSIDC, [ATL03 v7 data dictionary landing page](https://nsidc.org/data/documentation/atl03-data-dictionary-v07).
- NSIDC, [data citation guidance](https://nsidc.org/data/data-programs/nsidc-daac/citing-nsidc-daac), including open sharing and citation/subset instructions.
- NASA Science Data Portal, [science data licenses](https://science.data.nasa.gov/about/license), describing the CC0 default for NASA-led mission data unless a restrictive notice or license is attached.
- OpenStreetMap, [copyright and license](https://www.openstreetmap.org/copyright), identifying ODbL and attribution/share-alike requirements.

## Suggested ATL03 citation

Neumann, T. A., Hancock, D., Robbins, J., Gibbons, A., Lee, J., Brenner, A., Felikson, D., Harbeck, K., Saba, J., Luthcke, S. B., Rebold, T., Reese, A., & Sutterley, T. (2025). *ATLAS/ICESat-2 L2A Global Geolocated Photon Data (ATL03, Version 7).* NASA National Snow and Ice Data Center Distributed Active Archive Center. https://doi.org/10.5067/ATLAS/ATL03.007. Add the study's access date and enough track/cycle/time/space/filter details for the subset to be reproduced.
