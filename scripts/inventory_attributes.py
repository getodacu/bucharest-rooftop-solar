"""Normalize source heights, building classes and Simple 3D Buildings roof tags."""

import math
import re

import shapely


CLASS_TAGS = {
    "residential_lowrise": "house detached semidetached_house terrace bungalow residential cabin farmhouse",
    "apartments": "apartments dormitory condominium",
    "commercial": "commercial retail office supermarket hotel mall kiosk service shop",
    "industrial": "industrial warehouse manufacture factory hangar farm_auxiliary barn greenhouse",
    "civic": (
        "public civic government school kindergarten college university hospital healthcare "
        "religious church chapel cathedral temple mosque synagogue sports_hall stadium "
        "museum theatre train_station transportation parking"
    ),
    "auxiliary": "garage garages shed hut carport roof outbuilding storage_tank container toilet",
}
CLASSES = {tag: group for group, tags in CLASS_TAGS.items() for tag in tags.split()}
HEIGHT_PRIORS = {
    "residential_lowrise": (7.0, 4.0, 11.0),
    "apartments": (16.0, 8.0, 34.0),
    "commercial": (10.0, 4.0, 24.0),
    "industrial": (9.0, 4.5, 16.0),
    "civic": (10.0, 5.0, 24.0),
    "auxiliary": (3.0, 2.0, 5.0),
    "unknown": (6.0, 3.0, 12.0),
}
STORY_METRES = {
    "residential_lowrise": 2.9,
    "apartments": 3.05,
    "commercial": 3.6,
    "industrial": 3.7,
    "civic": 3.5,
    "auxiliary": 2.7,
    "unknown": 3.1,
}
CARDINAL = {
    name: index * 22.5
    for index, name in enumerate("N NNE NE ENE E ESE SE SSE S SSW SW WSW W WNW NW NNW".split())
}
ROOF_SHAPES = set(
    "flat skillion gabled half-hipped hipped pyramidal gambrel mansard dome onion "
    "round saltbox quadruple-saltbox sawtooth many cone".split()
)


def number(value, minimum, maximum):
    try:
        result = float(str(value).strip().replace(",", "."))
    except ValueError:
        return None
    return result if minimum <= result <= maximum else None


def length(value, minimum=0.0, maximum=250.0):
    if value is None:
        return None
    text = str(value).strip().lower().replace(",", ".").replace("′", "'").replace("″", '"')
    match = re.fullmatch(r"""(\d+(?:\.\d+)?)\s*(m|metres?|meters?|ft|feet|foot|')?\s*(?:(\d+(?:\.\d+)?)\s*(?:"|in))?""", text)
    if not match:
        return None
    magnitude, unit, inches = match.groups()
    if inches and unit not in ("ft", "feet", "foot", "'"):
        return None
    result = float(magnitude)
    if unit in ("ft", "feet", "foot", "'"):
        result = result * 0.3048 + float(inches or 0) * 0.0254
    return result if minimum <= result <= maximum else None


def heading(value):
    text = str(value).strip().upper().removesuffix("°")
    if text in CARDINAL:
        return CARDINAL[text]
    bearing = number(text, 0.0, 360.0)
    return bearing % 360 if bearing is not None else None


def building_class(tags, overture):
    for tag in (tags.get("building"), overture.get("class"), overture.get("subtype")):
        if isinstance(tag, str) and tag in CLASSES:
            return CLASSES[tag]
    return "unknown"


def shape(value):
    if isinstance(value, str):
        value = value.strip().lower().replace("_", "-")
        if value in ROOF_SHAPES:
            return value
    return None


def orientation(value):
    if isinstance(value, str) and value.strip().lower() in ("along", "across"):
        return value.strip().lower()
    return None


def roof_attributes(tags, overture):
    roof = {}
    fields = (
        ("roof_shape", shape(tags.get("roof:shape")), shape(overture.get("roof_shape"))),
        ("roof_height_m", length(tags.get("roof:height"), 0.05, 70), length(overture.get("roof_height"), 0.05, 70)),
        ("roof_pitch_deg", number(str(tags.get("roof:angle")).removesuffix("°"), 1, 75), None),
        ("roof_direction_deg", heading(tags.get("roof:direction")), heading(overture.get("roof_direction"))),
        ("roof_orientation", orientation(tags.get("roof:orientation")), orientation(overture.get("roof_orientation"))),
    )
    for field, osm_value, overture_value in fields:
        roof[field] = osm_value if osm_value is not None else overture_value
        roof[field.removesuffix("_deg").removesuffix("_m") + "_source"] = (
            "osm" if osm_value is not None else "overture" if overture_value is not None else None
        )
    roof["roof_levels"] = number(tags.get("roof:levels"), 0, 8)
    return roof


def tag_complete(roof):
    kind = roof["roof_shape"]
    if kind == "pyramidal":
        return roof["roof_height_m"] is not None
    if kind not in ("gabled", "hipped", "skillion"):
        return False
    if roof["roof_pitch_deg"] is None and roof["roof_height_m"] is None:
        return False
    return roof["roof_direction_deg"] is not None or (
        kind in ("gabled", "hipped") and roof["roof_orientation"] is not None
    )


def facet_support(geometry, roof, height, base_height=0.0):
    if not tag_complete(roof):
        return "insufficient_tags"
    if geometry.geom_type != "Polygon" or geometry.interiors:
        return "unsupported_outline"
    box = geometry.minimum_rotated_rectangle
    side_a, side_b = [shapely.Point(box.exterior.coords[i]).distance(
        shapely.Point(box.exterior.coords[i + 1])
    ) for i in (0, 1)]
    if box.area <= 0 or geometry.area / box.area < 0.85 or min(side_a, side_b) < 2.0:
        return "unsupported_outline"
    rise = roof["roof_height_m"]
    if rise is not None and rise > height - base_height + 0.001:
        return "inconsistent_height"
    run_max = math.hypot(side_a, side_b)
    if roof["roof_shape"] in ("gabled", "hipped", "pyramidal"):
        run_max /= 2
    if rise is not None and math.degrees(math.atan2(rise, run_max)) > 70:
        return "implausible_pitch"
    return "candidate"


def height_inputs(tags, overture):
    osm_height = length(tags.get("height"), 1, 220)
    overture_height = length(overture.get("height"), 1, 220)
    osm_floors = number(tags.get("building:levels"), 1, 65)
    overture_floors = number(overture.get("num_floors"), 1, 65)
    return {
        "osm_height_m": osm_height,
        "overture_height_m": overture_height,
        "osm_floors": osm_floors,
        "overture_floors": overture_floors,
        "height_conflict": (
            osm_height is not None and overture_height is not None
            and abs(osm_height - overture_height) > max(2, 0.15 * min(osm_height, overture_height))
        ),
    }


def floor_top(values, group, roof):
    for source in ("osm_floors", "overture_floors"):
        if values[source] is not None:
            height = values[source] * STORY_METRES[group] + (roof["roof_height_m"] or 0.5)
            delta = max(2.0, height * 0.25)
            return height, max(1.0, height - delta), height + delta, source
    return None


def estimated_top(values, group, area, roof, globfp=None, prefer_floors=False):
    for key, source in (("osm_height_m", "osm_reported"), ("overture_height_m", "overture_reported")):
        height = values[key]
        if height is not None:
            delta = max(1.0, height * 0.15)
            return height, max(1.0, height - delta), height + delta, source
    floor = floor_top(values, group, roof)
    if floor is not None and (prefer_floors or globfp is None):
        return floor
    if globfp is not None:
        delta = max(3.0, globfp * 0.35)
        return globfp, max(1.0, globfp - delta), globfp + delta, "globfp_2020"
    height, low, high = HEIGHT_PRIORS[group]
    if group == "unknown":
        if area < 25:
            height, low, high = 3.5, 2.0, 6.0
        elif area > 600:
            height, low, high = 9.0, 4.0, 19.0
    return height, low, high, "imputed"


def minimum_height(tags, overture, group):
    for value in (tags.get("min_height"), overture.get("min_height")):
        measured = length(value, 0, 210)
        if measured is not None:
            return measured
    for value in (tags.get("building:min_level"), overture.get("min_floor")):
        floors = number(value, 0, 62)
        if floors is not None:
            return floors * STORY_METRES[group]
    return 0.0


assert math.isclose(length("18' 6\""), 5.6388)
assert length("7;12") is None
assert heading("NW") == 315.0
