"use strict";
const $ = (id) => document.getElementById(id);
const meta = JSON.parse($("meta").textContent);
const number = new Intl.NumberFormat("en-GB", { maximumFractionDigits: 1 });
const fmt = (value) => number.format(value);
const names = ["Annual", "Winter", "Spring", "Summer", "Autumn"];
const modelNames = {
  seasonal_canopy: "Buildings and trees",
  block: "Buildings only",
  facet: "Mapped roof faces",
  unavailable: "Unresolved",
};
const reasons = {
  height_scenario_span_exceeds_limit: "The assumed heights change the result beyond the screening limit.",
  individual_finer_reference_limit_exceeded:
    "The finer shadow calculation differs beyond the screening limit.",
  roof_geometry_inadequate: "The mapped roof geometry fails the screening criteria.",
};
const palettes = {
  energy: ["#f8dfaa", "#f3bb69", "#e58e46", "#c36233", "#943d28"],
  support: ["#e4f0dc", "#bcdfc1", "#7bbdab", "#3a9386", "#13665f"],
  sunny: ["#eae4ee", "#cfc2de", "#ae94c3", "#8565a6", "#624086"],
};
const missing = "#a8b1b3",
  supportColors = [missing, "#177b69"],
  rankColors = [missing, "#cfc4dc", "#6c4396"];
const ROOF_ZOOM = 16;
let period = 0,
  theme = "energy",
  detail = false,
  revision = 0;
const map = L.map("map", {
  minZoom: 10.5,
  maxZoom: 21,
  zoomSnap: 0.25,
  zoomControl: false,
  attributionControl: false,
  preferCanvas: true,
  zoomAnimation: false,
  fadeAnimation: false,
  maxBoundsViscosity: 0.9,
});
L.control.zoom({ position: "topright" }).addTo(map);
L.control.scale({ position: "bottomright", imperial: false }).addTo(map);
const credit = L.control.attribution({ position: "bottomright", prefix: false }).addTo(map);
credit.addAttribution(
  '© <a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a> · Overture · <button id="credits">Data credits</button>',
);
function makePane(name, z, interactive = false) {
  const pane = map.createPane(name);
  pane.style.zIndex = z;
  if (!interactive) pane.style.pointerEvents = "none";
}
makePane("terrain", 260);
makePane("results", 400, true);
makePane("outlines", 420);
makePane("names", 440);
const contextRenderer = L.canvas({ pane: "terrain", padding: 0.2, tolerance: 0 });
const resultRenderer = L.canvas({ pane: "results", padding: 0.15, tolerance: 0 });
const outlineRenderer = L.canvas({ pane: "outlines", padding: 0.15 });
const labelGroup = L.layerGroup().addTo(map);
const loaded = new Map(),
  loading = new Map();
let cityBounds, cells, sectors, context, localRoads, sectorOptions, currentSelection;

function element(tag, text, cls) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (cls) node.className = cls;
  return node;
}
async function unpack(key) {
  const packed = Uint8Array.from(atob($(key).textContent), (c) => c.charCodeAt(0));
  const stream = new Blob([packed]).stream().pipeThrough(new DecompressionStream("gzip"));
  return new Response(stream).json();
}
function overview() {
  map.fitBounds(cityBounds, { padding: [23, 23], animate: false });
}
function centreControl() {
  const control = L.control({ position: "topright" });
  control.onAdd = () => {
    const box = element("div", undefined, "leaflet-control home");
    const button = element("button", "⌗");
    button.title = "Fit all Bucharest";
    button.setAttribute("aria-label", button.title);
    button.onclick = overview;
    box.append(button);
    L.DomEvent.disableClickPropagation(box);
    return box;
  };
  control.addTo(map);
}
function cuts() {
  if (theme === "energy") return meta.breaks[detail ? "roofs" : "cells"][period];
  return theme === "support" ? [20, 40, 60, 80] : [5, 10, 20, 40];
}
function colour(p, roof) {
  let value;
  if (theme === "energy") value = p.energy[period];
  if (theme === "support") {
    if (roof) return supportColors[Number(p.energy[period] !== null)];
    value = (100 * p.supported[period]) / p.count;
  }
  if (theme === "sunny") {
    if (roof) return rankColors[p.rank[period] === null ? 0 : p.rank[period] ? 2 : 1];
    value = p.ranked[period] ? (100 * p.sunny[period]) / p.ranked[period] : null;
  }
  if (value === null) return missing;
  const breaks = theme === "energy" ? meta.breaks[roof ? "roofs" : "cells"][period] : cuts();
  return palettes[theme][breaks.filter((cut) => value >= cut).length];
}
function style(feature, roof) {
  return {
    fillColor: colour(feature.properties, roof),
    fillOpacity: roof ? 0.93 : 0.83,
    color: roof ? "#5c615a" : "#fffaf1",
    opacity: roof ? 0.75 : 0.68,
    weight: roof ? 0.6 : 0.45,
    smoothFactor: 0.3,
  };
}
function addRow(list, label, value) {
  const row = element("div");
  row.append(element("dt", label), element("dd", value));
  list.append(row);
}
function showPopup(layer, point, roof) {
  const p = layer.feature.properties,
    panel = element("div");
  panel.append(
    element("h3", roof ? "Building · Sector " + p.sector : "400 m study cell"),
    element("div", roof ? p.building_id : fmt(p.count) + " mapped buildings", "sub"),
  );
  const rows = element("dl"),
    energy = p.energy[period];
  addRow(
    rows,
    names[period] + (roof ? " irradiation" : " median"),
    energy === null ? "Unresolved" : fmt(energy) + " kWh/m²",
  );
  if (roof) {
    addRow(rows, "Shading model", modelNames[p.model[period]]);
    addRow(rows, "Projected roof area", fmt(p.area) + " m²");
    addRow(
      rows,
      "Sunny shortlist",
      p.rank[period] === null
        ? "Outside ranked cohort"
        : p.rank[period]
          ? "Consistently top fifth"
          : "Ranked, outside shortlist",
    );
  } else {
    addRow(rows, "Supported estimates", fmt(p.supported[period]) + " / " + fmt(p.count));
    addRow(rows, "Sunny / ranked roofs", fmt(p.sunny[period]) + " / " + fmt(p.ranked[period]));
  }
  panel.append(rows);
  if (roof && energy === null)
    panel.append(
      element("p", reasons[p.reason[period]] || "The shaded estimate did not pass this period’s screen."),
    );
  if (!roof) {
    const button = element("button", "Inspect rooftops", "inspect");
    button.onclick = () => {
      map.closePopup();
      map.setView(point, ROOF_ZOOM + 1);
    };
    panel.append(button);
  }
  L.popup({ maxWidth: 310, minWidth: 217 }).setLatLng(point).setContent(panel).openOn(map);
  currentSelection = { layer, point, roof };
}
function resultsLayer(features, roof) {
  const layer = L.geoJSON(features, {
    pane: "results",
    renderer: resultRenderer,
    style: (f) => style(f, roof),
  });
  layer.on("click", (e) => showPopup(e.layer, e.latlng, roof));
  return layer;
}
function rowLegend(box, color, label) {
  const row = element("div", undefined, "leg-row"),
    chip = element("i", undefined, "chip");
  chip.style.background = color;
  row.append(chip, document.createTextNode(label));
  box.append(row);
}
function legend() {
  const box = $("legend");
  box.replaceChildren();
  const heading = {
    energy: detail ? "Rooftop irradiation" : "Median rooftop irradiation",
    support: detail ? "Shaded estimate coverage" : "Roofs with a shaded estimate",
    sunny: detail ? "Consistently sunny roofs" : "Consistently sunny share of ranked roofs",
  }[theme];
  box.append(
    element("h3", heading),
    element(
      "small",
      names[period] +
        " · " +
        (detail ? "Building footprints" : "400 m cells") +
        (theme === "energy" ? " · kWh/m²" : ""),
    ),
  );
  if (detail && theme === "support") {
    rowLegend(box, supportColors[1], "Supported");
    rowLegend(box, missing, "Unresolved");
  } else if (detail && theme === "sunny") {
    ["Outside ranked cohort", "Ranked, outside shortlist", "Consistently in sector top fifth"].forEach(
      (s, i) => rowLegend(box, rankColors[i], s),
    );
  } else {
    const ramp = element("div", undefined, "ramp"),
      ticks = element("div", undefined, "ticks");
    palettes[theme].forEach((c) => {
      const chip = element("i");
      chip.style.background = c;
      ramp.append(chip);
    });
    cuts().forEach((cut, index) => {
      const tick = element("span", fmt(cut) + (theme === "energy" ? "" : "%"));
      tick.style.left = 20 * (index + 1) + "%";
      ticks.append(tick);
    });
    box.append(ramp, ticks);
    if (theme !== "support")
      rowLegend(box, missing, theme === "energy" ? "No supported shaded estimate" : "No ranked roofs");
  }
  box.append(
    element(
      "small",
      detail ? "Select a footprint for its study results." : "Select a cell to inspect its buildings.",
      "hint",
    ),
  );
  $("roof-count").textContent = fmt(meta.summary.total);
  $("supported-count").textContent = fmt(meta.summary.supported[period]);
  $("sunny-count").textContent = fmt(meta.summary.sunny[period]);
}
function applyTheme() {
  if (!cells) return;
  if (!detail) cells.setStyle((f) => style(f, false));
  for (const layer of loaded.values()) layer.setStyle((f) => style(f, true));
  legend();
  if (currentSelection) showPopup(currentSelection.layer, currentSelection.point, currentSelection.roof);
}
function routeToPlace(value) {
  if (value === "city") overview();
  else if (value.startsWith("s"))
    map.fitBounds(sectorOptions[+value.slice(1)].getBounds(), { padding: [22, 22] });
  else if (value.startsWith("p")) {
    const [, , lat, lng] = context.places[+value.slice(1)];
    map.setView([lat, lng], ROOF_ZOOM);
  }
}
function populatePlaces() {
  const group = (label) => {
    const el = element("optgroup");
    el.label = label;
    $("place").append(el);
    return el;
  };
  const sg = group("Sectors"),
    pg = group("Neighbourhoods");
  sectorOptions = {};
  sectors.eachLayer((l) => {
    const n = l.feature.properties.sector;
    sectorOptions[n] = l;
    sg.append(new Option("Sector " + n, "s" + n));
  });
  context.places
    .map((p, i) => [p, i])
    .filter(([p]) => p[4])
    .sort(([a], [b]) => a[0].localeCompare(b[0], "ro"))
    .forEach(([p, i]) => pg.append(new Option(p[0], "p" + i)));
  $("place").onchange = (e) => {
    routeToPlace(e.target.value);
    e.target.value = "";
  };
}
function mapLabels() {
  labelGroup.clearLayers();
  const z = map.getZoom(),
    visible = map.getBounds(),
    occupied = [];
  function add(text, latlng, cls) {
    if (!visible.contains(latlng)) return;
    const { x, y } = map.latLngToContainerPoint(latlng),
      w = Math.max(28, text.length * 3.6);
    const rect = [x - w - 4, y - 9, x + w + 4, y + 9];
    if (occupied.some((r) => r[0] < rect[2] && r[2] > rect[0] && r[1] < rect[3] && r[3] > rect[1])) return;
    occupied.push(rect);
    L.marker(latlng, {
      pane: "names",
      interactive: false,
      keyboard: false,
      icon: L.divIcon({
        className: "place-label " + cls,
        iconSize: null,
        iconAnchor: [0, 0],
        html: element("span", text),
      }),
    }).addTo(labelGroup);
  }
  if ($("boundaries").checked && z < 15) {
    Object.values(sectorOptions).forEach((l) =>
      add("SECTOR " + l.feature.properties.sector, l.getCenter(), "sector"),
    );
  }
  if (!$("labels").checked) return;
  for (const [name, type, lat, lng, inside] of context.places) {
    if (z < 13.5 && inside) continue;
    if (z < 14 && !["town", "village", "suburb"].includes(type)) continue;
    add(name, [lat, lng], "");
  }
  if (detail) for (const [name, lat, lng] of context.streets) add(name, [lat, lng], "street-name");
}
async function refresh() {
  const version = ++revision,
    nextDetail = map.getZoom() >= ROOF_ZOOM;
  if (detail !== nextDetail) map.closePopup();
  detail = nextDetail;
  if (map.getZoom() >= 14) localRoads.addTo(map);
  else localRoads.remove();
  if (!detail && !map.hasLayer(cells)) cells.setStyle((f) => style(f, false)).addTo(map);
  if (detail) cells.remove();
  mapLabels();
  legend();
  const viewport = map.getBounds().pad(0.05);
  const needed = detail ? meta.chunks.filter((t) => viewport.intersects(t.box)) : [];
  const keys = new Set(needed.map((t) => t.key));
  for (const [key, layer] of loaded) {
    if (!keys.has(key)) {
      layer.remove();
      loaded.delete(key);
    }
  }
  const absent = needed.filter((t) => !loaded.has(t.key));
  $("map-state").textContent = absent.length ? "Loading footprints…" : "";
  try {
    for (const { key } of absent) {
      if (!loading.has(key))
        loading.set(
          key,
          unpack(key).finally(() => loading.delete(key)),
        );
      const features = await loading.get(key);
      if (revision !== version) return;
      const layer = resultsLayer(features, true).addTo(map);
      loaded.set(key, layer);
    }
    if (revision === version) $("map-state").textContent = "";
  } catch (err) {
    if (revision === version) $("map-state").textContent = "Could not read building data. " + err.message;
  }
}
async function init() {
  const [base, hexagons] = await Promise.all([unpack("context"), unpack("cells")]);
  context = base;
  const baseStyle = {
    park: { fillColor: "#d5dfcc", fillOpacity: 0.72, stroke: false },
    water: { fillColor: "#b5d7db", fillOpacity: 1, stroke: false },
    river: { color: "#a4cbd2", weight: 2 },
    arterial: { color: "#c0b9a7", weight: 1.6 },
    street: { color: "#cecabd", weight: 1 },
    local: { color: "#d8d6cb", weight: 0.8 },
  };
  function baseLayer(features) {
    return L.geoJSON(features, {
      pane: "terrain",
      renderer: contextRenderer,
      interactive: false,
      style: (f) => baseStyle[f.properties.kind],
    });
  }
  for (const kind of ["park", "water", "river", "street", "arterial"]) {
    baseLayer(base.paths.features.filter((f) => f.properties.kind === kind)).addTo(map);
  }
  localRoads = baseLayer(base.paths.features.filter((f) => f.properties.kind === "local"));
  sectors = L.geoJSON(base.sectors, {
    pane: "outlines",
    renderer: outlineRenderer,
    interactive: false,
    style: { fill: false, color: "#3c5856", opacity: 0.8, weight: 1.3, dashArray: "5 3" },
  });
  cityBounds = sectors.getBounds();
  map.setMaxBounds(cityBounds.pad(0.35));
  overview();
  sectors.addTo(map);
  cells = resultsLayer(hexagons, false);
  for (const t of meta.chunks) {
    const [w, s, e, n] = t.bounds;
    t.box = L.latLngBounds([s, w], [n, e]);
  }
  populatePlaces();
  centreControl();
  map.on("moveend", refresh);
  map.on("popupclose", () => {
    currentSelection = null;
  });
  $("boundaries").onchange = (e) => {
    if (e.target.checked) sectors.addTo(map);
    else sectors.remove();
    mapLabels();
  };
  $("labels").onchange = mapLabels;
  $("themes").onchange = (e) => {
    theme = e.target.value;
    applyTheme();
  };
  $("period").onchange = (e) => {
    period = e.target.selectedIndex;
    applyTheme();
  };
  $("map").addEventListener("keydown", (e) => {
    if (e.key !== "Enter" || e.target !== $("map")) return;
    const box = $("map").getBoundingClientRect(),
      surface = map.getPane("results").querySelector("canvas");
    surface?.dispatchEvent(
      new MouseEvent("click", {
        clientX: box.x + box.width / 2,
        clientY: box.y + box.height / 2,
        bubbles: true,
      }),
    );
  });
  await refresh();
}
function mobileLayers(open) {
  $("controls").classList.toggle("open", open);
  $("mobile-layers").setAttribute("aria-expanded", String(open));
  if (open) $("mobile-close").focus();
  else $("mobile-layers").focus();
}
$("mobile-layers").onclick = () => mobileLayers(!$("controls").classList.contains("open"));
$("mobile-close").onclick = () => mobileLayers(false);
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape" && !$("notes").open && $("controls").classList.contains("open")) mobileLayers(false);
});
$("notes-open").onclick = () => $("notes").showModal();
$("notes-close").onclick = () => $("notes").close();
$("credits").onclick = () => {
  $("notes").querySelector("details").open = true;
  $("notes").showModal();
  $("notes").querySelector("details").scrollIntoView();
};
init().catch((err) => {
  $("map-state").textContent =
    "Could not load the atlas. Open this file in a current browser with gzip support. " + err.message;
});
