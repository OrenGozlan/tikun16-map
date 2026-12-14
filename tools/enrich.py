"""Build neighbour + peripherality data for the Tikun 16 map.

Sources (downloaded into tools/.cache on first run):
  - Interior Ministry jurisdiction boundaries (inside the Green Line), via the
    Planning Administration ArcGIS service PlanningPublic/gvulot_retzef layer 1.
  - CBS Peripherality Index 2020, table 1 (local authorities).

Writes tools/enrich.json and injects it into index.html as `const ENRICH = …;`:
                           "OTHER": [{n, t, c, g}], "PI": {idx: [value, rank, cluster]}}

usage: tools/.venv/bin/python -I tools/enrich.py index.html
"""
import json, math, os, re, subprocess, sys
from collections import defaultdict

import openpyxl
from shapely import make_valid
from shapely.geometry import Polygon
from shapely.ops import unary_union
from shapely.strtree import STRtree

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, ".cache")
UA = {"User-Agent": "Mozilla/5.0 (Macintosh) map-builder"}
MUNI_URL = ("https://ags.iplan.gov.il/arcgisiplan/rest/services/PlanningPublic/gvulot_retzef/"
            "MapServer/1/query?where=1%3D1&outFields=Muni_Heb,Sug_Muni,CR_PNIM,CR_LAMAS,Machoz"
            "&outSR=4326&maxAllowableOffset=0.00008&geometryPrecision=5&f=geojson")
CBS_URL = "https://www.cbs.gov.il/he/mediarelease/DocLib/2022/420/24_22_420t1.xlsx"
PV_URL = ("https://services3.arcgis.com/Fqk0gVrfcnumlR5m/arcgis/rest/services/Photo_Voltaic_Structure_view/"
          "FeatureServer/531/query?where=1%3D1&outFields=stage,Area_dunam&outSR=4326&f=geojson")

# map name -> (boundary-layer name, CBS name); None = not in the Green-Line layer
ALIAS = {
    "יקנעם עלית": ("יקנעם עילית", "יקנעם עילית"), "טירת הכרמל": ("טירת כרמל", "טירת כרמל"),
    "חצור": ("חצור הגלילית", "חצור הגלילית"), "כפר קמא": ("כפר כמא", "כפר כמא"),
    "איכסל": ("אכסאל", "אכסאל"), "איעבלין": ("אעבלין", "אעבלין"), "בוקעתה": ("בוקעאתא", "בוקעאתא"),
    "ביר אל מוכסור": ("ביר אל מכסור", "ביר אל-מכסור"), "ג'יסר אל זרקא": ("ג'סר אל-זרקא", "ג'סר א-זרקא"),
    "גוש חלב": ("גוש חלב (ג'יש)", "ג'ש (גוש חלב)"), "דליית אל כרמל": ("דאלית אל כרמל", "דאלית אל-כרמל"),
    "ינוח-ג'ת": ("יאנוח - ג'ת", "יאנוח-ג'ת"), "כעביה תבש": ("כעביה - טבאש - חג'אג'רה", "כעביה-טבאש-חג'אג'רה"),
    "מג'דל אל כרום": ("מג'ד אל כרום", "מג'ד אל-כרום"), "סכנין": ("סח'נין", "סח'נין"),
    "עארבה": ("עראבה", "עראבה"), "ערערה שבנגב": ("ערערה בנגב", "ערערה-בנגב"),
    "פקיעין": ("פקיעין (בוקייעה)", "פקיעין (בוקייעה)"), "מבואות חרמון": ("מבואות החרמון", "מבואות החרמון"),
    "ערבה התיכונה": ("הערבה התיכונה", "הערבה התיכונה"), "בקעת הירדן": (None, "ערבות הירדן"),
    "מגילות": (None, "מגילות ים המלח"),
}
D = 60.0          # metres: tolerance, simplified borders don't touch exactly
MIN_SHARED = 400  # metres of shared border to count as neighbours


def fetch(url, name):
    os.makedirs(CACHE, exist_ok=True)
    p = os.path.join(CACHE, name)
    if not os.path.exists(p):
        # curl, not urllib: the iplan server only negotiates legacy TLS ciphers
        subprocess.run(["curl", "-sSf", "-m", "300", "-A", UA["User-Agent"], "-o", p, url], check=True)
    return p


def decode(s):
    pts, i, lat, lng = [], 0, 0, 0
    while i < len(s):
        for which in (0, 1):
            r = sh = 0
            while True:
                b = ord(s[i]) - 63; i += 1
                r |= (b & 0x1f) << sh; sh += 5
                if b < 0x20: break
            v = ~(r >> 1) if r & 1 else r >> 1
            if which == 0: lat += v
            else: lng += v
        pts.append((lat / 1e4, lng / 1e4))
    return pts


def encode(pts):
    out, plat, plng = [], 0, 0
    for lat, lng in pts:
        ilat, ilng = round(lat * 1e4), round(lng * 1e4)
        for v in (ilat - plat, ilng - plng):
            v = ~(v << 1) if v < 0 else v << 1
            while v >= 0x20:
                out.append(chr((0x20 | (v & 0x1f)) + 63)); v >>= 5
            out.append(chr(v + 63))
        plat, plng = ilat, ilng
    return "".join(out)


K = math.cos(math.radians(31.5))   # local metric projection, fine for adjacency
def to_m(lng, lat): return (lng * 111320 * K, lat * 110574)
def from_m(x, y): return (x / (111320 * K), y / 110574)


def norm(n):
    n = n.replace("״", '"').replace("׳", "'").replace("`", "'")
    n = re.sub(r"[\"'\-–־\s]+", "", n)
    return n.replace("קריית", "קרית").replace("יי", "י")


def rings_to_geom(rings):
    """ArcGIS ring soup -> polygon: bigger rings add, rings nested inside cut holes."""
    rps = []
    for r in rings:
        pts = [to_m(c[0], c[1]) for c in r if c and c[0] is not None and c[1] is not None]
        if len(pts) >= 4:
            rp = make_valid(Polygon(pts)).buffer(0)
            if rp.area > 0: rps.append(rp)
    g = Polygon()
    for rp in sorted(rps, key=lambda p: -p.area):
        g = g.difference(rp) if g.contains(rp) else g.union(rp)
    return g


def main(html_p):
    html = open(html_p, encoding="utf-8").read()
    def js_array(prefix):
        line = next(l for l in html.split("\n") if l.startswith(prefix))
        return json.loads(line[len(prefix):].rstrip().rstrip(";"))
    DATA, GEO = js_array("const DATA = "), js_array("const GEO = ")

    ours = []
    for a in DATA:
        if a.get("pt"): ours.append(None); continue
        parts = []
        for rings in GEO[a["gi"]]:
            rs = [[to_m(lng, lat) for lat, lng in decode(s)] for s in rings]
            parts.append(make_valid(Polygon(rs[0], [r for r in rs[1:] if len(r) >= 4])))
        ours.append(unary_union(parts).buffer(0))

    gj = json.load(open(fetch(MUNI_URL, "muni.geojson"), encoding="utf-8"))
    groups, meta = defaultdict(list), {}
    for f in gj["features"]:
        p, geom = f["properties"], f["geometry"]
        if p["Sug_Muni"] == "ללא שיפוט" or not geom: continue
        key = p["CR_PNIM"].strip() or p["Muni_Heb"].strip()
        rings = geom["coordinates"] if geom["type"] == "Polygon" else [r for q in geom["coordinates"] for r in q]
        g = rings_to_geom(rings)
        if g.is_empty: continue
        groups[key].append(g)
        meta[key] = {"n": p["Muni_Heb"].strip(), "t": p["Sug_Muni"].strip(), "lamas": p["CR_LAMAS"].strip()}
    full = {k: unary_union(v).buffer(0) for k, v in groups.items()}

    by_norm = defaultdict(list)
    for k, m in meta.items(): by_norm[norm(m["n"])].append(k)
    match, unmatched = {}, []
    for i, a in enumerate(DATA):
        layer_name = ALIAS[a["n"]][0] if a["n"] in ALIAS else a["n"]
        ks = by_norm.get(norm(layer_name), []) if layer_name else []
        if len(ks) == 1: match[i] = ks[0]
        elif a["w"] != "כן" and layer_name: unmatched.append(a["n"])
    if unmatched: print("unmatched (inside green line):", unmatched, file=sys.stderr)

    # neighbour universe: our geometry for the 145, full layer for everyone else
    ukeys, ugeom, matched = [], [], set(match.values())
    for i, g in enumerate(ours):
        if g is not None: ukeys.append(("i", i)); ugeom.append(g)
    for k, g in full.items():
        if k not in matched: ukeys.append(("o", k)); ugeom.append(g)
    buf = [g.buffer(D) for g in ugeom]
    tree = STRtree(buf)
    nb = defaultdict(list)
    for a_i, (kind, idx) in enumerate(ukeys):
        if kind != "i": continue
        for b_i in tree.query(buf[a_i]):
            if b_i == a_i: continue
            shared = buf[a_i].intersection(buf[b_i]).area / (2 * D)
            if shared >= MIN_SHARED: nb[idx].append((int(b_i), round(shared)))

    other_keys = sorted({ukeys[b][1] for lst in nb.values() for b, _ in lst if ukeys[b][0] == "o"},
                        key=lambda k: meta[k]["n"])
    other_idx = {k: j for j, k in enumerate(other_keys)}
    OTHER = []
    for k in other_keys:
        g = full[k].simplify(35, preserve_topology=True)
        enc = []
        for p in (g.geoms if hasattr(g, "geoms") else [g]):
            if p.geom_type != "Polygon" or p.area < 20000: continue
            enc.append([encode([from_m(x, y)[::-1] for x, y in r.coords]) for r in [p.exterior, *p.interiors]])
        c = g.representative_point(); lng, lat = from_m(c.x, c.y)
        OTHER.append({"n": meta[k]["n"], "t": meta[k]["t"], "c": [round(lat, 4), round(lng, 4)], "g": enc})

    NB = {idx: [["i", ukeys[b][1]] if ukeys[b][0] == "i" else ["o", other_idx[ukeys[b][1]]]
                for b, _ in sorted(lst, key=lambda x: -x[1])] for idx, lst in nb.items()}

    ws = openpyxl.load_workbook(fetch(CBS_URL, "cbs_periph_2020_t1.xlsx"), read_only=True, data_only=True).worksheets[0]
    per_code, per_name = {}, {}
    for row in ws.iter_rows(values_only=True):
        if not row or len(row) < 12 or not isinstance(row[9], (int, float)) or not isinstance(row[2], str): continue
        rec = [round(row[9], 3), int(row[10]), int(row[11])]
        if isinstance(row[1], (int, float)): per_code[str(int(row[1]))] = rec
        per_name[norm(row[2])] = rec
    PI, miss = {}, []
    for i, a in enumerate(DATA):
        k, rec = match.get(i), None
        if k and meta[k]["lamas"]: rec = per_code.get(meta[k]["lamas"].lstrip("0"))
        if rec is None: rec = per_name.get(norm(ALIAS[a["n"]][1] if a["n"] in ALIAS else a["n"]))
        (PI.__setitem__(i, rec) if rec else miss.append(a["n"]))
    if miss: print("peripherality missing:", miss, file=sys.stderr)

    PI_N = max(r for r in (row[10] for row in ws.iter_rows(values_only=True)
                                if row and len(row) > 10 and isinstance(row[10], (int, float))))

    # solar plans (Ministry of Agriculture layer) summarised per authority:
    # [built n, built dunam, approved n, approved dunam, in-process n, in-process dunam]
    pv = json.load(open(fetch(PV_URL, "pv.geojson"), encoding="utf-8"))
    tree145 = [(i, g) for i, g in enumerate(ours) if g is not None]
    SOL = {}
    slot = {"בנוי בהיתר": 0, "בנוי בתכנית": 0, "תכנית מאושרת": 1, "תכנית בתהליך": 2}
    for f in pv["features"]:
        p, geom = f["properties"], f["geometry"]
        if not geom or p.get("stage") not in slot: continue
        rings = geom["coordinates"] if geom["type"] == "Polygon" else [r for q in geom["coordinates"] for r in q]
        pt = rings_to_geom(rings).representative_point()
        for i, g in tree145:
            if g.contains(pt):
                s = SOL.setdefault(i, [0, 0, 0, 0, 0, 0]); k = slot[p["stage"]] * 2
                s[k] += 1; s[k + 1] += round(p.get("Area_dunam") or 0)
                break

    enrich = {"NB": NB, "OTHER": OTHER, "PI": PI, "PI_N": PI_N, "SOL": SOL}
    out = os.path.join(HERE, "enrich.json")
    json.dump(enrich, open(out, "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))

    # inject into the page as a single `const ENRICH = …;` line right after GEO (idempotent)
    line = "const ENRICH = " + json.dumps(enrich, ensure_ascii=False, separators=(",", ":")) + ";"
    lines = html.split("\n")
    lines = [l for l in lines if not l.startswith("const ENRICH = ")]
    gi = next(n for n, l in enumerate(lines) if l.startswith("const GEO = "))
    lines.insert(gi + 1, line)
    open(html_p, "w", encoding="utf-8").write("\n".join(lines))

    print(f"neighbours {len(NB)}/{len(DATA)}, other {len(OTHER)}, PI {len(PI)}/{len(DATA)} (of {PI_N}), "
          f"solar in {len(SOL)} authorities, {len(line)//1024}KB injected", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1])
