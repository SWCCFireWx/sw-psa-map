#!/usr/bin/env python3
"""
psa_pipeline.py - Southwest GACC 7-Day Significant Fire Potential pipeline.

Subcommands (run in this order by .github/workflows/forecast.yml):

  fetch-psa   Download SW PSA polygons from the NIFC National_PSA_Current
              feature service -> docs/psa.geojson
  model       Run one Herbie model and reduce it to PSA-day values
              -> partials/<MODEL>.csv
  blend       Median-blend all partials, merge data/fuels.csv, classify each
              PSA-day with config/thresholds.json, apply data/overrides.csv,
              write docs/forecast.json (inputs + spread) and docs/outlook.json
              (categories, triggers, reasons, discussion).

Per PSA-day weather (local MST day; afternoon = 11 am - 6 pm):
  wind  sustained 10 m wind mph (90th pct of PSA grid, afternoon max)
  gust  gust mph (90th pct, afternoon max)
  minrh 2 m RH % (10th pct, afternoon min)
  tmax  2 m temp F (90th pct, daily max)
  qpf   precip in (PSA median, daily total)
  thunder % of PSA with CAPE >= 250 J/kg and measurable precip, afternoon max
  lapse 700-500 mb lapse rate C/km (PSA mean, afternoon max)
  hdwi  Hot-Dry-Windy proxy: VPD(hPa) x wind(m/s), near surface only
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys
import urllib.parse
import urllib.request
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

MST = timezone(timedelta(hours=-7))
AFTERNOON = range(11, 19)
SW_BBOX = (-115.5, -102.5, 30.5, 37.8)
SW_PSAS = ["SW01", "SW02", "SW03", "SW04", "SW05", "SW06N", "SW06S", "SW07",
           "SW08", "SW09", "SW10", "SW11", "SW12", "SW13", "SW14N"]   # current (2025) Southwest PSAs
FIELDS = ["wind", "gust", "minrh", "tmax", "qpf", "thunder", "lapse", "hdwi",
          "pwat", "cbase", "dcape", "motion", "dlp_mod", "dlp_high", "dpd", "dpd700", "mucape", "td", "qpf90",
          "vpd", "st_wind", "st_gust", "st_minrh", "st_tmax", "st_td", "st_qpf"]
# variable: (model station-point column, observed column, unit, blend fields it corrects)
VERIFY_VARS = {"tmax": ("st_tmax", "tmax", "°F", ["tmax", "st_tmax"]),
               "minrh": ("st_minrh", "minrh", "%", ["minrh", "st_minrh"]),
               "wind": ("st_wind", "wind", "mph", ["wind", "st_wind"]),
               "gust": ("st_gust", "gust", "mph", ["gust", "st_gust"]),
               "td": ("st_td", "td", "°F", ["td", "st_td"]),
               "qpf": ("st_qpf", "precip", "in", [])}
VERIFY_CAPS = {"tmax": 8, "minrh": 10, "wind": 10, "gust": 12, "td": 8}
VAR_NAME = {"tmax": "high temperatures", "minrh": "minimum humidity", "wind": "sustained winds", "gust": "gusts",
            "td": "dewpoints", "qpf": "rainfall"}

GRIB = {
    "t2": r":TMP:2 m above ground", "rh2": r":RH:2 m above ground", "d2": r":DPT:2 m above ground",
    "u10": r":UGRD:10 m above ground", "v10": r":VGRD:10 m above ground", "gust": r":GUST:surface",
    "cape": r":CAPE:surface", "mucape": r":CAPE:255-0 mb above ground",
    "t700": r":TMP:700 mb", "t500": r":TMP:500 mb",
    "z700": r":HGT:700 mb", "z500": r":HGT:500 mb", "apcp": r":APCP:surface:",
}
ECMWF = {
    "t2": ":2t:", "d2": ":2d:", "u10": ":10u:", "v10": ":10v:", "gust": ":10fg",
    "cape": ":mucape:", "t700": ":t:700:", "t500": ":t:500:",
    "z700": ":gh:700:", "z500": ":gh:500:", "apcp": ":tp:",
}
NBM = {
    "t2": r":TMP:2 m above ground:\d+ hour fcst:$", "rh2": r":RH:2 m above ground:\d+ hour fcst:$",
    "d2": r":DPT:2 m above ground:\d+ hour fcst:$",
    "wspd": r":WIND:10 m above ground:\d+ hour fcst:$", "gust": r":GUST:10 m above ground:\d+ hour fcst:$",
    "apcp": r":APCP:surface:\d+-\d+ hour acc fcst:$",
}
H3 = list(range(0, 61, 3))
# (product, pattern) pulls a field from a second product of the same run
AI_NOAA = {"t2": r":TMP:2 m above ground", "u10": r":UGRD:10 m above ground", "v10": r":VGRD:10 m above ground",
           "apcp": r":APCP:surface:", "t700": ("pres", r":TMP:700 mb"), "t500": ("pres", r":TMP:500 mb"),
           "z700": ("pres", r":HGT:700 mb"), "z500": ("pres", r":HGT:500 mb")}
MODELS = {
    "HRRR":    (dict(model="hrrr", product="sfc"), list(range(0, 49)), GRIB, 1),
    "RAP":     (dict(model="rap", product="awp130pgrb"), list(range(0, 52, 3)), GRIB, 1),
    # RRFS replaced the NAM (and NAM nest) on Nov 3, 2026: 3 km, 84 h at 00/06/12/18Z. Read directly from NCEP.
    "RRFS":    (dict(model="rrfs"), list(range(0, 37)) + list(range(39, 85, 3)), GRIB, 6),
    "NBM":     (dict(model="nbm", product="co"), list(range(1, 37)) + list(range(39, 169, 3)), NBM, 1),
    "GFS":     (dict(model="gfs", product="pgrb2.0p25"), list(range(0, 121, 3)) + list(range(126, 181, 6)), GRIB, 6),
    "GEFS":    (dict(model="gefs", product="atmos.5", member="mean"), list(range(0, 181, 6)), GRIB, 6),
    "IFS":     (dict(model="ifs", product="oper"), list(range(0, 145, 3)) + list(range(150, 181, 6)), ECMWF, 6),
    "AIFS":    (dict(model="aifs", product="oper"), list(range(0, 181, 6)), ECMWF, 6),
    # NOAA's AI global models (Dec 2025). Temperature, wind and the 700-500 mb lapse rate only: no humidity or gusts.
    "AIGFS":   (dict(model="aigfs", product="sfc"), list(range(0, 181, 6)), AI_NOAA, 6),
    "AIGEFS":  (dict(model="aigefs", product="sfc", member="avg"), list(range(0, 181, 6)), AI_NOAA, 6),
}
MS_TO_MPH, MM_TO_IN = 2.23694, 1 / 25.4
GRID_MODELS = ("NBM", "GFS")      # these also save daily gridded fields for the discussion maps


# ------------------------------------------------------------------ PSAs
NWCG_PSP = "https://fsapps.nwcg.gov/psp/arcgis/rest/services/npsg/PSA_GACC_KeyRAWS/MapServer"
NWCG_NPSG = "https://fsapps.nwcg.gov/psp/arcgis/rest/services/npsg"
PSA_SOURCES = [
    # Current PSAs as drawn on the official NWCG 7-Day Significant Fire Potential map (Day 1 layer)
    ("query", NWCG_NPSG + "/outlooks_forecast/MapServer/0/query"),
    # Current PSAs from the NWCG monthly/extended outlook service
    ("query", NWCG_NPSG + "/Outlooks_Monthly_Extended/FeatureServer/0/query"),
    ("query", NWCG_NPSG + "/Outlooks_Monthly_Extended/MapServer/0/query"),
    # Older PSA layer (pre-2025 boundaries) - last resort only
    ("query", NWCG_PSP + "/1/query"),
    # NIFC feature service (may require a token) and Open Data downloads as fallbacks
    ("query", "https://services3.arcgis.com/T4QMspbfLg3qTGWY/arcgis/rest/services/National_PSA_Current/FeatureServer/0/query"),
    # NIFC Open Data direct downloads (whole country; filtered below)
    ("file", "https://opendata.arcgis.com/api/v3/datasets/national-predictive-service-areas-psa-boundaries/downloads/data?format=geojson&spatialRefId=4326"),
    ("file", "https://data-nifc.opendata.arcgis.com/datasets/nifc::national-predictive-service-areas-psa-boundaries.geojson"),
]


def _psa_code(props):
    """Find an SW PSA id in any attribute, e.g. 'SW06N', 'SW 6N', 'sw06n'."""
    for v in props.values():
        m = re.fullmatch(r"SW[\s_-]*0?(\d{1,2})([NS]?)", str(v).strip().upper())
        if m:
            return f"SW{int(m.group(1)):02d}{m.group(2)}"
    return None


def _psa_name(props):
    for k, v in props.items():
        if "name" in k.lower() and v and not _psa_code({k: v}):
            return str(v)
    return None


def cmd_fetch_psa(a):
    import shapely.geometry as sg
    from shapely.ops import unary_union
    lon0, lon1, lat0, lat1 = SW_BBOX
    tried = []
    gj = None
    for kind, url in PSA_SOURCES:
        if kind == "query":
            q = urllib.parse.urlencode({"where": "1=1", "outFields": "*", "outSR": 4326, "f": "geojson",
                                        "geometry": f"{lon0},{lat0},{lon1},{lat1}", "geometryType": "esriGeometryEnvelope",
                                        "inSR": 4326, "spatialRel": "esriSpatialRelIntersects"})
            url = f"{url}?{q}"
        try:
            txt = _http(url, timeout=300)
            js = json.loads(txt)
            feats = js.get("features")
            if not feats:
                tried.append(f"{url[:100]} -> {txt[:300]}")
                continue
            codes = {_psa_code(f.get("properties") or {}) for f in feats} - {None}
            if len(codes) >= 10:
                gj = js
                print(f"PSA boundaries from {url[:100]}")
                break
            tried.append(f"{url[:100]} -> no SW PSA codes in fields {list((feats[0].get('properties') or {}).keys())}")
        except Exception as e:
            tried.append(f"{url[:100]} -> {e}")
    if gj is None:
        print("Could not get PSA boundaries. Responses:")
        for t in tried:
            print("  " + t)
        sys.exit(1)

    parts, names = {}, {}
    for f in gj["features"]:
        pr = f.get("properties") or {}
        code = _psa_code(pr)
        if not code or not f.get("geometry"):
            continue
        parts.setdefault(code, []).append(sg.shape(f["geometry"]).buffer(0))
        names.setdefault(code, _psa_name(pr))
    feats = []
    for code in sorted(parts):
        geom = unary_union(parts[code]).simplify(0.005, preserve_topology=True)
        pt = geom.representative_point()
        feats.append({"type": "Feature", "geometry": sg.mapping(geom),
                      "properties": {"psa": code, "name": names[code], "lx": round(pt.x, 3), "ly": round(pt.y, 3)}})
    missing = [p for p in SW_PSAS if p not in parts]
    if missing:
        print(f"Warning: no boundary found for {', '.join(missing)}")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        json.dump({"type": "FeatureCollection", "features": feats}, fh)
    print(f"Wrote {len(feats)} PSAs to {a.out}")


def load_psas(path):
    import shapely.geometry as sg
    gj = json.load(open(path))
    return {f["properties"]["psa"]: sg.shape(f["geometry"]) for f in gj["features"]}


# ------------------------------------------------------------------ models
def crop(da):
    lon0, lon1, lat0, lat1 = SW_BBOX
    if "latitude" in da.dims and "longitude" in da.dims:
        if float(da.longitude.max()) > 180:
            lon0, lon1 = lon0 + 360, lon1 + 360
        lat_slice = slice(lat1, lat0) if da.latitude[0] > da.latitude[-1] else slice(lat0, lat1)
        da = da.sel(latitude=lat_slice, longitude=slice(lon0, lon1))
    return da


def fetch_field(H, pattern):
    try:
        ds = H.xarray(pattern, remove_grib=True)
    except Exception:
        return None
    if isinstance(ds, list):
        ds = ds[0]
    da = ds[list(ds.data_vars)[0]].squeeze()
    # a pattern that matched several levels comes back with an extra dimension: keep the largest value (e.g. CAPE layers)
    extra = [d for d in da.dims if d not in ("latitude", "longitude", "x", "y", "values")]
    if extra and da.ndim > 2:
        da = da.max(dim=extra)
    return crop(da)


def rh_from_t_td(t_k, td_k):
    t, td = t_k - 273.15, td_k - 273.15
    return np.clip(100 * np.exp(17.67 * td / (td + 243.5)) / np.exp(17.67 * t / (t + 243.5)), 1, 100)


def vpd_hpa(t_k, rh):
    t = t_k - 273.15
    return 6.112 * np.exp(17.67 * t / (t + 243.5)) * (1 - rh / 100)


# Which cycles to use: (every N hours, first cycle hour, hours after cycle before it is usually posted).
# HRRR 00/06/12/18Z and RAP 03/09/15/21Z run long (48-51 h); NBM 01/07/13/19Z are the full runs;
# ECMWF open data 06/18Z stop at day 4, so IFS/AIFS use 00/12Z.
CYCLES = {"HRRR": (6, 0, 2), "RAP": (6, 3, 2), "NBM": (6, 1, 2), "RRFS": (6, 0, 3), "AIGFS": (6, 0, 6), "AIGEFS": (6, 0, 7),
          "GFS": (6, 0, 5), "GEFS": (6, 0, 6), "IFS": (12, 0, 6), "AIFS": (12, 0, 6)}


def latest_init(name, now):
    step, off, lag = CYCLES[name]
    t = (now - timedelta(hours=lag)).replace(minute=0, second=0, microsecond=0)
    return t - timedelta(hours=(t.hour - off) % step)


class DirectGrib:
    """Minimal stand-in for a Herbie object for models Herbie can't find yet (RRFS v1 operational).
    Reads the wgrib2 .idx, downloads only the wanted messages (byte ranges, adjacent ones merged) and opens them with cfgrib."""
    SOURCES = {"RRFS": ["https://noaa-rrfs-pds.s3.amazonaws.com/rrfs.{d}/{c}/rrfs.t{c}z.prslev.3km.f{f:03d}.conus.grib2",
                        "https://nomads.ncep.noaa.gov/pub/data/nccf/com/rrfs/prod/rrfs.{d}/{c}/rrfs.t{c}z.prslev.3km.f{f:03d}.conus.grib2"]}
    _src_ok = {}

    def __init__(self, name, init, fxx):
        self.name, self.grib, self.idx, self.msgs, self.cache = name, None, None, [], {}
        d, c = init.strftime("%Y%m%d"), init.strftime("%H")
        order = sorted(self.SOURCES[name], key=lambda u: 0 if DirectGrib._src_ok.get(name) == u else 1)
        for tpl in order:
            url = tpl.format(d=d, c=c, f=fxx)
            try:
                txt = _http(url + ".idx", timeout=60, tries=2)
            except Exception:
                continue
            lines = [l for l in txt.splitlines() if l.count(":") >= 6]
            if not lines:
                continue
            self.grib, DirectGrib._src_ok[name] = url, tpl
            for i, l in enumerate(lines):
                parts = l.split(":")
                start = int(parts[1])
                end = int(lines[i + 1].split(":")[1]) - 1 if i + 1 < len(lines) else None
                self.msgs.append((":" + ":".join(parts[3:]), start, end))
            break

    def prefetch(self, patterns):
        """Download every message any pattern needs, merging neighbors into one request."""
        import time
        want = sorted({k for p in patterns for k in self._match(p)})
        runs, cur = [], []
        for k in want:
            if cur and k == cur[-1] + 1:
                cur.append(k)
            else:
                if cur:
                    runs.append(cur)
                cur = [k]
        if cur:
            runs.append(cur)
        for run in runs:
            a, b = self.msgs[run[0]][1], self.msgs[run[-1]][2]
            for t in range(3):
                try:
                    req = urllib.request.Request(self.grib, headers={"Range": f"bytes={a}-{'' if b is None else b}",
                                                                     "User-Agent": "sw-psa-map"})
                    with urllib.request.urlopen(req, timeout=180) as r:
                        blob = r.read()
                    break
                except Exception as e:
                    if t == 2:
                        print(f"[{self.name}] download failed: {e}", flush=True)
                        blob = None
                    time.sleep(3 * (t + 1))
            if blob is None:
                continue
            for k in run:
                s0, s1 = self.msgs[k][1] - a, (None if self.msgs[k][2] is None else self.msgs[k][2] - a + 1)
                self.cache[k] = blob[s0:s1]
            if "nomads" in self.grib:
                time.sleep(0.6)            # NOMADS limits how fast one address may ask

    def _match(self, pattern):
        hits = [i for i, (txt, _, _) in enumerate(self.msgs) if re.search(pattern, txt)]
        acc = [i for i in hits if ":0-" in self.msgs[i][0]]      # accumulations: the run total
        return (acc or hits)[:1]

    def xarray(self, pattern, remove_grib=True):
        import tempfile
        import cfgrib
        ks = self._match(pattern)
        if not ks:
            raise ValueError(f"no GRIB message matches {pattern}")
        if any(k not in self.cache for k in ks):
            self.prefetch([pattern])
        with tempfile.NamedTemporaryFile(suffix=".grib2", delete=False) as fh:
            for k in ks:
                fh.write(self.cache.get(k, b""))
            path = fh.name
        try:
            dss = cfgrib.open_datasets(path, backend_kwargs={"indexpath": ""})
            out = [d.load() for d in dss]
        finally:
            os.remove(path)
        return out[0] if len(out) == 1 else out


def make_herbie(name, init, fxx, kw):
    """Herbie for most models; the direct reader where Herbie has no current template."""
    if name in DirectGrib.SOURCES:
        return DirectGrib(name, init.replace(tzinfo=None) if init.tzinfo else init, fxx)
    from herbie import Herbie
    return Herbie(init.replace(tzinfo=None), fxx=fxx, verbose=False, **kw)


def pick_init(name, kw, hours, days, first):
    """Use the newest cycle whose last needed forecast hour is posted; else step back up to 2 cycles."""
    from herbie import Herbie
    step = CYCLES[name][0]
    for k in range(3):
        init = first - timedelta(hours=step * k)
        need = [f for f in hours if (init + timedelta(hours=f)).astimezone(MST).date() <= days[-1]]
        try:
            if need and make_herbie(name, init, need[-1], kw).grib is not None:
                return init
        except Exception:
            pass
        print(f"[{name}] {init:%d %HZ} not complete yet, trying the cycle before", flush=True)
    return first


# ------------------------------------------------------------------ dry lightning potential
# Extra fields pulled for afternoon steps only.
DLP_GRIB = {
    "pwat": r":PWAT:entire atmosphere", "psfc": r":PRES:surface:",
    "t850": r":TMP:850 mb", "t600": r":TMP:600 mb",
    "rh850": r":RH:850 mb", "rh700": r":RH:700 mb", "rh600": r":RH:600 mb", "rh500": r":RH:500 mb",
    "td850": r":DPT:850 mb", "td700": r":DPT:700 mb", "td600": r":DPT:600 mb", "td500": r":DPT:500 mb",
    "u700": r":UGRD:700 mb", "v700": r":VGRD:700 mb", "u500": r":UGRD:500 mb", "v500": r":VGRD:500 mb",
    "u300": r":UGRD:300 mb", "v300": r":VGRD:300 mb", "u250": r":UGRD:250 mb", "v250": r":VGRD:250 mb",
}
DLP_ECMWF = {
    "pwat": ":tcwv:", "psfc": ":sp:", "t850": ":t:850:", "t600": ":t:600:",
    "rh850": ":r:850:", "rh700": ":r:700:", "rh600": ":r:600:", "rh500": ":r:500:",
    "q850": ":q:850:", "q700": ":q:700:", "q600": ":q:600:", "q500": ":q:500:",
    "u700": ":u:700:", "v700": ":v:700:", "u500": ":u:500:", "v500": ":v:500:", "u300": ":u:300:", "v300": ":v:300:",
}
DLP_MODELS = {"HRRR": DLP_GRIB, "RAP": DLP_GRIB, "RRFS": DLP_GRIB, "GFS": DLP_GRIB, "IFS": DLP_ECMWF, "AIFS": DLP_ECMWF}
DLP_DEFAULTS = {"dlp_cape": 150,                                     # MUCAPE (or surface CAPE) for storms
                "dlp_pwat_dry_in": 0.60, "dlp_pwat_in": 0.80,
                "dlp_td_low_f": 35, "dlp_td_high_f": 50,              # surface dewpoints in the 35-50 F range...
                "dlp_dpd_high_f": 40, "dlp_dpd_f": 30,                # ...with a 40-50 F dewpoint depression
                "dlp_dpd700_high_c": 15, "dlp_dpd700_c": 10,          # 700 mb dewpoint depression
                "dlp_lapse_high": 8.0, "dlp_lapse": 7.5,              # 700-500 mb lapse rate, C/km
                "dlp_dcape_high": 1200, "dlp_dcape": 800,
                "dlp_motion_fast_kt": 20, "dlp_motion_kt": 15,
                "dlp_score_mod": 4, "dlp_score_high": 6,              # out of 10
                "dlp_area_pct": 15, "dlp_low_area_pct": 5,
                "dlp_storm_cov_pct": 15, "dlp_storm_qpf_in": 0.10,    # storms over 15%+ with under 0.10 in of rain
                "dlp_hot_dry_days": 2, "dlp_hot_dry_rh": 15,          # after hot/dry days
                "dlp_monsoon_td_f": 52, "dlp_monsoon_days": 3,        # dewpoints 50-55 F+ for several days = monsoon
                "dlp_onset_rise_f": 2.0}                              # F per day rise that marks onset/transition
RD, CPD, LV, EPS = 287.04, 1004.0, 2.5e6, 0.622


def _es(tc):
    return 6.112 * np.exp(17.67 * tc / (tc + 243.5))


def _td_from_rh(tk, rh):
    e = _es(tk - 273.15) * np.clip(rh, 1, 100) / 100
    ln = np.log(e / 6.112)
    return 243.5 * ln / (17.67 - ln) + 273.15


def _td_from_q(q, p):
    e = np.clip(q, 1e-6, None) * p / (EPS + q * (1 - EPS))
    ln = np.log(e / 6.112)
    return 243.5 * ln / (17.67 - ln) + 273.15


def _moist_dtdp(t, p):
    """Pseudo-adiabatic dT/dp (K per hPa)."""
    es = _es(t - 273.15)
    rs = EPS * es / np.clip(p - es, 1, None)
    return (RD * t + LV * rs) / (p * (CPD + LV * LV * rs * EPS / (RD * t * t)))


def _moist_descend(t, p0, p1, n):
    """Follow a saturated parcel from p0 down to p1 (p1 > p0) in n RK2 steps."""
    dp = (p1 - p0) / n
    p = p0.copy()
    for _ in range(n):
        k1 = _moist_dtdp(t, p)
        k2 = _moist_dtdp(t + k1 * dp, p + dp)
        t = t + 0.5 * (k1 + k2) * dp
        p = p + dp
    return t


def dcape(levels, psfc, t2, td2):
    """Downdraft CAPE (J/kg). levels: {p_hPa: (T_K, Td_K)} for isobaric levels; vectorized over the grid.
    Source = level of minimum theta-e between 700 and 500 mb; parcel cooled to its wet-bulb temperature,
    then descends moist-adiabatically to the surface."""
    plist = sorted(levels)
    src = [pp for pp in plist if 500 <= pp <= 700]
    if not src:
        return None
    best_te, sp, st, std = None, None, None, None
    for pp in src:
        t, td = levels[pp]
        r = EPS * _es(td - 273.15) / (pp - _es(td - 273.15))
        te = t * (1000.0 / pp) ** 0.2857 * np.exp(LV * r / (CPD * t))
        if best_te is None:
            best_te, sp, st, std = te, np.full_like(t, pp), t, td
        else:
            m = te < best_te
            best_te = np.where(m, te, best_te)
            sp = np.where(m, pp, sp); st = np.where(m, t, st); std = np.where(m, td, std)
    tl = 1.0 / (1.0 / (std - 56.0) + np.log(st / std) / 800.0) + 56.0          # Bolton LCL temperature
    pl = sp * (tl / st) ** (CPD / RD)
    tw = _moist_descend(tl, pl, sp, 8)                                          # wet-bulb at source level
    # environment profile: isobaric levels above ground + surface
    ps = [pp for pp in plist]
    def env_t(p):
        out = np.full_like(p, np.nan)
        lo_p = np.full_like(p, np.nan); lo_t = np.full_like(p, np.nan)
        hi_p = np.full_like(p, np.nan); hi_t = np.full_like(p, np.nan)
        pts = [(np.full_like(p, pp), levels[pp][0]) for pp in ps] + [(psfc, t2)]
        for pk, tk in pts:
            valid = pk <= psfc + 0.5
            m1 = valid & (pk <= p) & (np.isnan(lo_p) | (pk > lo_p))
            lo_p = np.where(m1, pk, lo_p); lo_t = np.where(m1, tk, lo_t)
            m2 = valid & (pk >= p) & (np.isnan(hi_p) | (pk < hi_p))
            hi_p = np.where(m2, pk, hi_p); hi_t = np.where(m2, tk, hi_t)
        w = np.where(hi_p > lo_p, np.log(p / lo_p) / np.log(hi_p / lo_p), 0.0)
        out = lo_t + w * (hi_t - lo_t)
        return np.where(np.isnan(out), np.where(np.isnan(lo_t), hi_t, lo_t), out)
    n = 30
    dp = (psfc - sp) / n
    t, p, total = tw.copy(), sp.copy(), np.zeros_like(tw)
    for _ in range(n):
        k1 = _moist_dtdp(t, p)
        k2 = _moist_dtdp(t + k1 * dp, p + dp)
        tn, pn = t + 0.5 * (k1 + k2) * dp, p + dp
        te = env_t(0.5 * (p + pn))
        total += RD * np.clip(te - 0.5 * (t + tn), 0, None) * np.log(pn / p)
        t, p = tn, pn
    return np.where(psfc > sp + 20, total, 0.0)


def dry_lightning(g, cfg, ecmwf=False):
    """Per-gridpoint dry lightning ingredients and a 0-10 score from one afternoon model step.
    Storms need MUCAPE (or surface CAPE) >= dlp_cape. Points:
      PWAT <= 0.60 in: 2, <= 0.80: 1
      surface Td 35-50 F with T-Td >= 40 F: 2; T-Td >= 30 F: 1      (high-based storms)
      700 mb T-Td >= 15 C: 2, >= 10 C: 1
      700-500 mb lapse rate >= 8.0 C/km: 1, >= 7.5: 0.5
      DCAPE >= 1200 J/kg: 2, >= 800: 1
      storm motion >= 20 kt: 1, >= 15 kt: 0.5"""
    c = {**DLP_DEFAULTS, **{k: v for k, v in (cfg or {}).items() if k.startswith("dlp_")}}
    t2 = g.get("t2")
    cape = g.get("cape")
    if g.get("mucape") is not None:
        cape = g["mucape"] if cape is None else np.fmax(cape, g["mucape"])
    if t2 is None or cape is None:
        return None
    td2 = g.get("d2")
    if td2 is None and g.get("rh2") is not None:
        td2 = _td_from_rh(t2, g["rh2"])
    if td2 is None:
        return None
    td2 = np.minimum(td2, t2)
    out = {"mucape": cape}
    out["cbase"] = np.clip(125.0 * (t2 - td2), 0, None) * 3.281                 # LCL height AGL, ft
    tdf = (td2 - 273.15) * 9 / 5 + 32
    out["td"] = tdf
    out["dpd"] = (t2 - td2) * 9 / 5                                            # F
    if g.get("pwat") is not None:
        out["pwat"] = g["pwat"] / 25.4                                            # kg/m2 = mm -> in
    levels = {}
    for pp in (850, 700, 600, 500):
        t = g.get(f"t{pp}")
        if t is None:
            continue
        td = g.get(f"td{pp}")
        if td is None and g.get(f"rh{pp}") is not None:
            td = _td_from_rh(t, g[f"rh{pp}"])
        if td is None and g.get(f"q{pp}") is not None:
            td = _td_from_q(g[f"q{pp}"], pp)
        if td is not None:
            levels[pp] = (t, np.minimum(td, t))
    if 700 in levels:
        out["dpd700"] = levels[700][0] - levels[700][1]
    if g.get("t700") is not None and g.get("t500") is not None:
        dz = (g["z500"] - g["z700"]) / 1000.0 if g.get("z700") is not None and g.get("z500") is not None else 2.7
        out["lapse"] = (g["t700"] - g["t500"]) / dz
    psfc = g.get("psfc")
    if psfc is not None and 700 in levels and 500 in levels:
        out["dcape"] = dcape(levels, psfc / 100.0, t2, td2)
    us = [(g.get(f"u{pp}"), g.get(f"v{pp}")) for pp in (700, 500, 300 if g.get("u300") is not None else 250)]
    us = [(u, v) for u, v in us if u is not None and v is not None]
    if len(us) >= 2:
        out["motion"] = np.hypot(np.mean([u for u, _ in us], axis=0), np.mean([v for _, v in us], axis=0)) * 1.944
    pts = lambda x, hi, lo, ph=2, pl=1: np.where(x >= hi, ph, np.where(x >= lo, pl, 0))
    score = np.zeros_like(t2)
    if "pwat" in out:
        score += np.where(out["pwat"] <= c["dlp_pwat_dry_in"], 2, np.where(out["pwat"] <= c["dlp_pwat_in"], 1, 0))
    band = (tdf >= c["dlp_td_low_f"]) & (tdf <= c["dlp_td_high_f"])
    score += np.where(band & (out["dpd"] >= c["dlp_dpd_high_f"]), 2, np.where(out["dpd"] >= c["dlp_dpd_f"], 1, 0))
    if "dpd700" in out:
        score += pts(out["dpd700"], c["dlp_dpd700_high_c"], c["dlp_dpd700_c"])
    if "lapse" in out:
        score += pts(out["lapse"], c["dlp_lapse_high"], c["dlp_lapse"], 1, 0.5)
    if "dcape" in out:
        score += pts(out["dcape"], c["dlp_dcape_high"], c["dlp_dcape"])
    if "motion" in out:
        score += pts(out["motion"], c["dlp_motion_fast_kt"], c["dlp_motion_kt"], 1, 0.5)
    out["score"] = np.where(cape >= c["dlp_cape"], score, np.nan)
    return out


DLP_LEVELS = {0: "none", 1: "low", 2: "moderate", 3: "high"}


def dlp_level(mod_pct, high_pct, cfg=None):
    c = {**DLP_DEFAULTS, **{k: v for k, v in (cfg or {}).items() if k.startswith("dlp_")}}
    if high_pct is not None and high_pct >= c["dlp_area_pct"]:
        return 3
    if mod_pct is not None and mod_pct >= c["dlp_area_pct"]:
        return 2
    if mod_pct is not None and mod_pct >= c["dlp_low_area_pct"]:
        return 1
    return 0


def dlp_psa_levels(rec, cfg, hist, days, hot_day=90):
    """Dry lightning level per day for one PSA, adding three rules to the gridded score:
      - storms over dlp_storm_cov_pct of the PSA with under dlp_storm_qpf_in of rain (90th pct) after
        dlp_hot_dry_days hot/dry days -> at least Moderate (High if the gridded score is already Moderate)
      - monsoon onset/transition: dewpoints climbing dlp_onset_rise_f per day through the 40s into the 50s -> up one level
      - monsoon established: dewpoints at or above dlp_monsoon_td_f for dlp_monsoon_days days -> down one level"""
    c = {**DLP_DEFAULTS, **{k: v for k, v in (cfg or {}).items() if k.startswith("dlp_")}}
    g = lambda f, i: (rec.get(f) or [None] * 7)[i]
    past = sorted(d for d in hist if d < days[0])[-5:]
    # dewpoint, max temp and min RH series: observed past days, then the forecast at the stations
    td = [hist[d].get("obs_td") for d in past] + [g("st_td", i) if g("st_td", i) is not None else g("td", i) for i in range(7)]
    tx = [hist[d].get("obs_tmax") for d in past] + [g("st_tmax", i) for i in range(7)]
    rh = [hist[d].get("obs_minrh") for d in past] + [g("st_minrh", i) for i in range(7)]
    n0 = len(past)
    levels, mons, whys = [], [], []
    for i in range(7):
        k = n0 + i
        why = []
        mod, high = g("dlp_mod", i), g("dlp_high", i)
        lv = dlp_level(mod, high, cfg) if (mod is not None or high is not None) else None
        th, q90 = g("thunder", i), g("qpf90", i)
        hd = sum(1 for j in range(max(0, k - 3), k)
                 if (tx[j] is not None and tx[j] >= hot_day) or (rh[j] is not None and rh[j] <= c["dlp_hot_dry_rh"]))
        if th is not None and th >= c["dlp_storm_cov_pct"] and q90 is not None and q90 < c["dlp_storm_qpf_in"] \
                and hd >= c["dlp_hot_dry_days"]:
            new = 3 if (lv or 0) >= 2 else 2
            if (lv or 0) < new:
                why.append("storms with little rain after hot, dry days")
                lv = new
        mon = None
        win = [t for t in td[max(0, k - c["dlp_monsoon_days"] + 1):k + 1] if t is not None]
        if len(win) >= c["dlp_monsoon_days"] and min(win) >= c["dlp_monsoon_td_f"]:
            mon = "established"
        else:
            pts = [(j, td[j]) for j in range(max(0, k - 3), k + 1) if td[j] is not None]
            if len(pts) >= 3 and td[k] is not None and 40 <= td[k] <= 56:
                slope = np.polyfit([x for x, _ in pts], [y for _, y in pts], 1)[0]
                if slope >= c["dlp_onset_rise_f"]:
                    mon = "onset"
        if lv is not None:
            if mon == "onset" and lv >= 1 and lv < 3:
                lv += 1
                why.append("dewpoints climbing toward monsoon levels")
            elif mon == "established" and lv >= 1:
                lv -= 1
                why.append("monsoon moisture in place, storms wetter")
        levels.append(lv)
        mons.append(mon)
        whys.append(why)
    rec["dlp"], rec["monsoon"], rec["dlp_why"] = levels, mons, whys
    rec["td_trend"] = td[n0 - min(n0, 5):]


def _dlp_psa(dl, mk, cfg=None):
    """PSA summary of one step's dry lightning fields."""
    if dl is None or mk is None or not mk.any():
        return {}
    c = {**DLP_DEFAULTS, **{k: v for k, v in (cfg or {}).items() if k.startswith("dlp_")}}
    sc = np.nan_to_num(dl["score"][mk], nan=0)
    q = lambda k, f: None if k not in dl else float(f(dl[k][mk]))
    p90 = lambda x: np.nanpercentile(x, 90)
    return {"pwat": q("pwat", np.nanmedian), "cbase": q("cbase", np.nanmedian), "dcape": q("dcape", p90),
            "motion": q("motion", np.nanmedian), "mucape": q("mucape", p90), "dpd": q("dpd", np.nanmedian),
            "dpd700": q("dpd700", np.nanmedian),
            "dlp_mod": float(np.mean(sc >= c["dlp_score_mod"]) * 100),
            "dlp_high": float(np.mean(sc >= c["dlp_score_high"]) * 100)}


def cmd_model(a):
    from herbie import Herbie
    import shapely

    name = a.model.upper()
    kw, hours, search, _ = MODELS[name]
    now = datetime.now(timezone.utc)
    days = [now.astimezone(MST).date() + timedelta(days=i) for i in range(7)]
    init = (datetime.strptime(a.init, "%Y-%m-%dT%H").replace(tzinfo=timezone.utc) if a.init
            else pick_init(name, kw, hours, days, latest_init(name, now)))
    psas = load_psas(a.psa)
    cfg = json.load(open(a.config)) if os.path.exists(a.config) else {}
    dlp_search = DLP_MODELS.get(name)
    print(f"[{name}] init {init:%Y-%m-%d %HZ}" + (" (with dry lightning fields)" if dlp_search else ""), flush=True)

    masks, recs, cum, last_total = None, [], {}, None
    save_grids = name in GRID_MODELS
    grid = {"box": None, "rh": {}, "gust": {}, "qpf": {}, "dlp": {}}
    sub = None                                     # Southwest crop of the model grid
    stpts = {}                                     # PSA -> grid indices of its SIG stations
    acc = {}                                       # date -> accumulated precip on the crop (in)
    stations = json.load(open(a.stations_file)) if os.path.exists(a.stations_file) else {}
    for f in hours:
        valid = init + timedelta(hours=f)
        local = valid.astimezone(MST)
        if local.date() > days[-1]:
            break
        try:
            H = make_herbie(name, init, f, kw)
            if H.grib is None:
                continue
        except Exception:
            continue
        want = dict(search)
        if dlp_search and local.hour in AFTERNOON:
            want.update(dlp_search)
        if hasattr(H, "prefetch"):
            H.prefetch([p for p in want.values() if not isinstance(p, tuple)])
        alt, fld = {}, {}
        for k, p in want.items():
            if isinstance(p, tuple):            # field from another product of the same run
                prod, pat = p
                if prod not in alt:
                    try:
                        alt[prod] = make_herbie(name, init, f, {**kw, "product": prod})
                    except Exception:
                        alt[prod] = None
                Hp = alt[prod]
                fld[k] = fetch_field(Hp, pat) if Hp is not None and Hp.grib is not None else None
            else:
                fld[k] = fetch_field(H, p)
        base = next((v for v in fld.values() if v is not None), None)
        if base is None:
            continue
        if masks is None:
            lat, lon = base.latitude.values, base.longitude.values
            if lat.ndim == 1:
                lon, lat = np.meshgrid(lon, lat)
            lon = np.where(lon > 180, lon - 360, lon)
            masks = {k: shapely.contains_xy(g, lon, lat) for k, g in psas.items()}
            coslat = np.cos(np.radians(34.0))
            for p in SW_PSAS:
                ix = []
                for x in stations.get(p, []):
                    if "lat" in x:
                        d2 = (lat - x["lat"]) ** 2 + ((lon - x["lon"]) * coslat) ** 2
                        ix.append(np.unravel_index(np.nanargmin(d2), lat.shape))
                if ix:
                    stpts[p] = tuple(np.array(v) for v in zip(*ix))
            lo0, lo1, la0, la1 = SW_BBOX
            inb = (lon >= lo0) & (lon <= lo1) & (lat >= la0) & (lat <= la1)
            rr, cc = np.where(inb)
            sub = (slice(rr.min(), rr.max() + 1), slice(cc.min(), cc.max() + 1))
            step_px = max(1, int(round(max(np.ptp(rr), np.ptp(cc)) / 700)))         # keep maps under ~700 px across
            if save_grids:
                sl = (slice(rr.min(), rr.max() + 1, step_px), slice(cc.min(), cc.max() + 1, step_px))
                grid.update(box=sl, sub_step=step_px, lat=lat[sl].astype("float32"), lon=lon[sl].astype("float32"))
        g = {k: (None if v is None else np.asarray(v.values, dtype=float)) for k, v in fld.items()}
        shp = np.shape(np.asarray(base.values))
        for k, v in list(g.items()):          # a field on a different grid or with extra levels is skipped, not fatal
            if v is not None and np.shape(v) != shp:
                print(f"[{name}] f{f:03d}: skipped {k} (shape {np.shape(v)} vs {shp})", flush=True)
                g[k] = None

        wspd = np.hypot(g["u10"], g["v10"]) if g.get("u10") is not None and g.get("v10") is not None else g.get("wspd")
        rh = g.get("rh2")
        if rh is None and g.get("t2") is not None and g.get("d2") is not None:
            rh = rh_from_t_td(g["t2"], g["d2"])
        lapse = None
        if g.get("t700") is not None and g.get("t500") is not None:
            dz = (g["z500"] - g["z700"]) / 1000.0 if g.get("z700") is not None and g.get("z500") is not None else 2.7
            lapse = (g["t700"] - g["t500"]) / dz
        hdwi = vpd_hpa(g["t2"], rh) * wspd if g.get("t2") is not None and rh is not None and wspd is not None else None
        td2 = g.get("d2")
        if td2 is None and g.get("t2") is not None and rh is not None:
            td2 = _td_from_rh(g["t2"], rh)
        tdf = None if td2 is None else (np.minimum(td2, g["t2"]) - 273.15) * 9 / 5 + 32
        cape = g.get("cape")
        if g.get("mucape") is not None:
            cape = g["mucape"] if cape is None else np.fmax(cape, g["mucape"])

        dl = None
        if dlp_search and local.hour in AFTERNOON and sub is not None:
            try:
                gs = {k: (None if v is None or np.ndim(v) != 2 else v[sub]) for k, v in g.items()}
                dl = dry_lightning(gs, cfg, ecmwf=name in ("IFS", "AIFS"))
            except Exception as e:
                print(f"[{name}] dry lightning skipped at f{f:03d}: {e}", flush=True)

        step_precip = None
        if fld.get("apcp") is not None:
            val = g["apcp"] * (1000.0 if name in ("IFS", "AIFS") else 1.0)
            m = re.match(r"(\d+)-(\d+)", str(fld["apcp"].attrs.get("GRIB_stepRange", f"0-{f}")))
            s0, s1 = (int(m.group(1)), int(m.group(2))) if m else (0, f)
            total = val if s0 == 0 else (cum[s0] + val if s0 in cum else None)
            if total is not None:
                cum[s1] = total
                step_precip = (total - (last_total if last_total is not None else 0)) * MM_TO_IN
                last_total = total

        if step_precip is not None and sub is not None:
            dk0 = local.date().isoformat()
            acc[dk0] = acc.get(dk0, 0) + np.clip(step_precip[sub], 0, None)

        if save_grids:
            sl, dk = grid["box"], local.date().isoformat()
            if local.hour in AFTERNOON:
                if rh is not None:
                    grid["rh"][dk] = np.fmin(grid["rh"].get(dk, np.inf), rh[sl])
                gg = g.get("gust") if g.get("gust") is not None else wspd
                if gg is not None:
                    grid["gust"][dk] = np.fmax(grid["gust"].get(dk, -np.inf), gg[sl] * MS_TO_MPH)
            if step_precip is not None:
                grid["qpf"][dk] = grid["qpf"].get(dk, 0) + np.clip(step_precip[sl], 0, None)
            if dl is not None:
                k = grid["sub_step"]
                sc = np.nan_to_num(dl["score"][::k, ::k], nan=0.0)
                grid["dlp"][dk] = np.fmax(grid["dlp"].get(dk, 0), sc)

        for psa, mk in masks.items():
            if not mk.any():
                continue
            q = lambda arr, p: None if arr is None else float(np.nanpercentile(arr[mk], p))
            thunder = None
            if cape is not None:
                wet = (step_precip[mk] > 0.005) if step_precip is not None else True
                thunder = float(np.mean((cape[mk] >= 250) & wet) * 100)
            st = {}
            if psa in stpts:
                ii = stpts[psa]
                sv = lambda arr, f=lambda x: x: None if arr is None else float(np.nanmean(f(arr[ii])))
                st = dict(st_wind=sv(wspd, lambda x: x * MS_TO_MPH),
                          st_gust=sv(g.get("gust"), lambda x: x * MS_TO_MPH),
                          st_minrh=sv(rh), st_tmax=sv(g.get("t2"), lambda x: (x - 273.15) * 9 / 5 + 32),
                          st_td=sv(tdf), st_qpf=sv(step_precip))
            recs.append(dict(**st, td=None if tdf is None else float(np.nanmedian(tdf[mk])),
                             mucape=None if cape is None else float(np.nanpercentile(cape[mk], 90)),
                psa=psa, date=local.date(), hour=local.hour,
                wind=None if wspd is None else q(wspd, 90) * MS_TO_MPH,
                gust=None if g.get("gust") is None else q(g["gust"], 90) * MS_TO_MPH,
                minrh=q(rh, 10),
                tmax=None if g.get("t2") is None else (q(g["t2"], 90) - 273.15) * 9 / 5 + 32,
                qpf=None if step_precip is None else float(np.nanmedian(step_precip[mk])),
                thunder=thunder, lapse=None if lapse is None else float(np.nanmean(lapse[mk])),
                hdwi=q(hdwi, 90), **{k: v for k, v in _dlp_psa(dl, mk[sub] if dl is not None else None, cfg).items()
                                     if k != "mucape"}))
    if not recs:
        sys.exit(f"[{name}] no data retrieved")
    df = pd.DataFrame(recs)
    for c in ("pwat", "cbase", "dcape", "motion", "dlp_mod", "dlp_high", "dpd", "dpd700", "mucape", "td",
              "st_wind", "st_gust", "st_minrh", "st_tmax", "st_td", "st_qpf"):
        if c not in df:
            df[c] = np.nan
        df[c] = pd.to_numeric(df[c], errors="coerce")
    aft = df[df.hour.isin(AFTERNOON)]
    out = pd.concat([
        aft.groupby(["psa", "date"]).agg(wind=("wind", "max"), gust=("gust", "max"), minrh=("minrh", "min"),
                                         thunder=("thunder", "max"), lapse=("lapse", "max"), hdwi=("hdwi", "max"),
                                         pwat=("pwat", "min"), cbase=("cbase", "max"), dcape=("dcape", "max"),
                                         motion=("motion", "mean"), dlp_mod=("dlp_mod", "max"), dlp_high=("dlp_high", "max"),
                                         dpd=("dpd", "max"), dpd700=("dpd700", "mean"), mucape=("mucape", "max"),
                                         td=("td", "mean"), st_wind=("st_wind", "max"), st_gust=("st_gust", "max"),
                                         st_minrh=("st_minrh", "min"), st_td=("st_td", "mean")),
        df.groupby(["psa", "date"]).agg(tmax=("tmax", "max"), qpf=("qpf", "sum"),
                                        st_tmax=("st_tmax", "max"), st_qpf=("st_qpf", "sum", )),
    ], axis=1).reset_index()
    out["vpd"] = vpd_kpa(out["st_tmax"], out["st_minrh"])           # same definition as the FEMS station VPD
    # 90th percentile of each day's rain total across the PSA (for the light-rain storm test)
    if acc and masks is not None:
        q90 = {}
        for dk, arr in acc.items():
            for p, mk in masks.items():
                m = mk[sub]
                if m.any():
                    q90[(p, dk)] = float(np.nanpercentile(arr[m], 90))
        out["qpf90"] = [q90.get((p, str(d))) for p, d in zip(out.psa, out.date)]
    out["model"], out["init"] = name, init.strftime("%Y-%m-%dT%HZ")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    out.to_csv(a.out, index=False)
    if save_grids and grid["box"] is not None:
        dkeys = [d.isoformat() for d in days]
        stack = lambda f: np.stack([grid[f].get(k, np.full(grid["lat"].shape, np.nan)) for k in dkeys]).astype("float16")
        np.savez_compressed(a.out.replace(".csv", "_grids.npz"), lat=grid["lat"], lon=grid["lon"], days=np.array(dkeys),
                            rh=stack("rh"), gust=stack("gust"), qpf=stack("qpf"), dlp=stack("dlp"),
                            init=init.strftime("%Y-%m-%dT%HZ"))
        print(f"[{name}] saved daily grids for maps", flush=True)
    print(f"[{name}] wrote {a.out}: {len(out)} PSA-days", flush=True)


# ------------------------------------------------------------------ classify
NAMES = {0: "nodata", 1: "green", 2: "yellow", 3: "brown"}


def bp_pct(pcts, bp, val):
    """Percentile of val from a breakpoint table (linear between breakpoints)."""
    if val is None or not bp or (isinstance(val, float) and np.isnan(val)):
        return None
    pts = [(p, v) for p, v in zip(pcts, bp) if v is not None]
    if not pts:
        return None
    if val < pts[0][1]:
        return max(0, round(pts[0][0] * val / pts[0][1])) if pts[0][1] > 0 else 0
    for (p0, v0), (p1, v1) in zip(pts, pts[1:]):
        if val < v1:
            return round(p0 + (p1 - p0) * (val - v0) / (v1 - v0)) if v1 > v0 else p1
    return min(100, round(pts[-1][0] + (val - pts[-1][1]) * 0.5))


def erc_pct(cfg, psa, erc):
    return bp_pct(cfg["erc_percentiles"], cfg["psas"].get(psa, {}).get("erc"), erc)


def bi_pct_cfg(cfg, psa, bi):
    return bp_pct(cfg.get("bi_percentiles", cfg["erc_percentiles"]), cfg["psas"].get(psa, {}).get("bi"), bi)


# Calibration from the review of issued forecasts against significant fires (Dec 2026):
#  - Moderate and High Risk were issued too often on days with unremarkable fuels; a fire was rare below the
#    80th ERC percentile, and Moderate below the 50th had fewer fires than an average day.
#  - Wind triggers forecast the wind well, but fires followed only over dry fuels (7.5% below the 80th ERC
#    percentile, 18.6% at or above), and spring and fall wind days missed the 20% High Risk benchmark.
#  - Lightning was under-forecast: unflagged lightning days still had a fire 24% of the time.
#  - October Moderate days had a fire only 3% of the time; in SW05 and SW14N Moderate was no better than any day.
CAL_DEFAULTS = {
    "season_months": {"winter": [12, 1, 2], "spring": [3, 4, 5], "summer": [6, 7, 8], "fall": [9, 10, 11]},
    "erc_mod_pct_season": {"fall": 95, "winter": 97},     # Moderate needs a higher ERC percentile out of season
    "raise_to_mod_min_pct": 80,                            # BI/HDWI/fires/resources can only make Moderate at 80th+
    "wind_trigger_erc_pct": {"spring": 80, "fall": 80, "winter": 80, "summer": 60},
    "lightning_dry_erc_pct": 80,                           # moderate dry lightning over fuels this dry -> L
    "lightning_dry_coverage_pct": 15,                      # or storms this widespread with little rain over dry fuels
}


def _cal(cfg):
    return {**CAL_DEFAULTS, **{k: cfg[k] for k in CAL_DEFAULTS if k in cfg}}


def _season(cfg, date):
    if not date:
        return "summer"
    m = int(str(date)[5:7])
    return next((s for s, ms in _cal(cfg)["season_months"].items() if m in ms), "summer")


def classify(cfg, psa, rec, d):
    gv = lambda f, i: (rec.get(f) or [None] * 7)[i] if 0 <= i < 7 else None
    why = []
    erc = gv("erc", d)
    if erc is None:
        return {"category": "nodata", "trigger": None, "why": ["No ERC for this PSA-day."]}
    p = erc_pct(cfg, psa, erc)
    cal = _cal(cfg)
    season = _season(cfg, (rec.get("dates") or [None] * 7)[d])
    # Moderate threshold: the usual 90th, higher in fall/winter and in PSAs where Moderate hasn't verified
    mod_pct = max(cfg["erc_mod_pct"], cal["erc_mod_pct_season"].get(season, 0),
                  cfg["psas"].get(psa, {}).get("erc_mod_pct") or 0)
    lvl = 1 if p < cfg["erc_low_pct"] else 2 if p < mod_pct else 3
    sfx = "th" if 10 <= p % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(p % 10, "th")
    src = gv("source", d)
    why.append(f"ERC {erc:g}{' (' + src + ')' if src else ''} is about the {p}{sfx} percentile -> {NAMES[lvl]}"
               + (f" (Moderate needs the {mod_pct}th here in {season})" if mod_pct != cfg["erc_mod_pct"] and lvl == 2 else "") + ".")
    f100, f1000, kb = gv("fm100", d), gv("fm1000", d), gv("kbdi", d)
    if f100 is not None or f1000 is not None:
        why.append(f"Fuel moisture: 100-hr {f100}%, 1000-hr {f1000}%; KBDI {kb}.")
    bi, hd, fi = gv("bi_pct", d), gv("hdwi", d), gv("fires", d)
    fd = gv("fire_demand", d)
    fire_up = fd is not None and fd >= cfg.get("fires_raise_level", 2)
    rs = gv("res_stress", d)
    res_up = rs is not None and rs >= cfg.get("res_raise_level", 2) and gv("res_active", d)
    can_mod = p >= cal["raise_to_mod_min_pct"]
    if (lvl == 1 or (lvl == 2 and can_mod)) and ((bi is not None and bi >= cfg["bi_raise_pct"]) or (hd is not None and hd >= cfg["hdwi_raise"])):
        lvl += 1
        r = []
        if bi is not None and bi >= cfg["bi_raise_pct"]:
            r.append(f"BI near the {bi}th percentile")
        if hd is not None and hd >= cfg["hdwi_raise"]:
            r.append(f"HDWI {hd}")
        why.append("Raised one level: " + ", ".join(r) + ".")
    # Fire on the ground and slim resources are a supporting piece, never the driver: at most one level,
    # and only where fuels and weather already make it low risk or higher.
    if lvl == 2 and can_mod and (fire_up or res_up):
        lvl = 3
        r = ([f"{DEMAND[fd]} fire activity on the ground"] if fire_up else []) + \
            ([f"{['', 'moderate', 'slim', 'critical'][rs]} crew/team availability with fires going"] if res_up else [])
        why.append("Raised one level: " + " and ".join(r) + ".")
    else:
        if fd:
            why.append(f"Fire on the ground: {DEMAND[fd]} resource demand.")
        if rs:
            why.append(f"Resources: {['', 'moderate', 'slim', 'critical'][rs]} crew/team availability"
                       + ("" if gv("res_active", d) else " (no fire activity to compete for them)") + ".")
    q, qp = gv("qpf", d), gv("qpf", d - 1)
    if (q or 0) >= cfg["wetting_rain_in"] or (qp or 0) >= cfg["wetting_rain_in"]:
        lvl = 1
        why.append(f'Wetting rain ({q or 0}" today, {qp or 0}" yesterday) -> green.')
    elif q is not None and q >= cfg["light_rain_in"] and lvl > 1:
        lvl -= 1
        why.append(f'Light rain {q}" -> down one level.')
    trig = []
    if lvl >= 2:
        def wind_ok(i):
            w, g, rh = gv("wind", i), gv("gust", i), gv("minrh", i)
            return rh is not None and rh <= cfg["wind_rh_max"] and (
                (w or 0) >= cfg["wind_sustained_mph"] or (g or 0) >= cfg["wind_gust_mph"])
        rh, tx, th, la = gv("minrh", d), gv("tmax", d), gv("thunder", d), gv("lapse", d)
        pc = cfg["psas"].get(psa, {})
        hot = pc.get("hot_day_f") or cfg["hot_day_default_f"]
        peak = pc.get("peak_tmax_f") or cfg["much_above_peak_default_f"]
        dl = gv("dlp", d)
        extra = (rec.get("dlp_why") or [[]] * 7)[d] or []
        ing = []
        for k, lab, fmt in (("td", "dewpoint", "{:.0f}F"), ("dpd", "dewpoint depression", "{:.0f}F"),
                            ("dpd700", "700 mb depression", "{:.0f}C"), ("lapse", "700-500 lapse", "{:.1f} C/km"),
                            ("pwat", "PWAT", "{:.2f} in"), ("mucape", "MUCAPE", "{:,.0f} J/kg"), ("dcape", "DCAPE", "{:,.0f} J/kg")):
            if gv(k, d) is not None:
                ing.append(f"{lab} {fmt.format(gv(k, d))}")
        if dl is not None and dl >= 3:
            trig.append("L")
            why.append("L: high dry lightning potential (" + ", ".join(ing) + ")" +
                       (" - " + "; ".join(extra) if extra else "") + ".")
        elif dl == 2 and p >= cal["lightning_dry_erc_pct"]:
            trig.append("L")
            why.append(f"L: moderate dry lightning potential over dry fuels (ERC {p}th percentile)" +
                       (" - " + "; ".join(extra) if extra else "") + ".")
        elif dl == 2:
            why.append(f"Moderate dry lightning potential" + (" - " + "; ".join(extra) if extra else "") + ".")
        q90 = gv("qpf90", d)
        if "L" not in trig and th is not None and th >= cal["lightning_dry_coverage_pct"] and p >= cal["lightning_dry_erc_pct"] \
                and (q90 is None or q90 < cfg.get("dlp_storm_qpf_in", 0.10)) and rh is not None and rh < cfg["lightning_rh_below"] + 5:
            trig.append("L")
            why.append(f"L: storms over {th:.0f}% of the PSA with little rain over dry fuels (ERC {p}th percentile).")
        mon = (rec.get("monsoon") or [None] * 7)[d]
        if mon:
            why.append("Monsoon moisture " + ("arriving (dewpoints climbing)." if mon == "onset" else "in place."))
        if "L" not in trig and th is not None and th >= cfg["lightning_coverage_pct"] and rh is not None and rh < cfg["lightning_rh_below"]:
            hot_n = sum(1 for k in range(d - 3, d) if k >= 0 and (gv("tmax", k) or -999) >= hot)
            n = d + 1 if d < 6 else d
            after = (gv("minrh", n) is not None and gv("minrh", n) < cfg["lightning_rh_below"]) or wind_ok(n)
            if hot_n >= min(cfg["lightning_hot_days"], d) and after:
                trig.append("L")
                why.append(f"L: thunder {th:.0f}% with min RH {rh:.0f}%, {hot_n} hot day(s) before, dry or windy after.")
            else:
                why.append(f"Thunder {th:.0f}% but L not met (hot days {hot_n}).")
        w_need = cal["wind_trigger_erc_pct"].get(season, 60)
        if wind_ok(d) and p >= w_need:
            trig.append("W")
            why.append(f"W: wind {gv('wind', d)} / gust {gv('gust', d)} mph with min RH {rh}% over dry fuels.")
        elif wind_ok(d):
            why.append(f"Critical wind and RH, but no W: in {season}, wind days only verify with ERC at the "
                       f"{w_need}th percentile or higher (now {p}th).")
        if tx is not None and tx >= peak and rh is not None and rh <= cfg["burn_rh_max"] and la is not None and la >= cfg["burn_lapse_c_km"]:
            trig.append("B")
            why.append(f"B: Tmax {tx}F >= {peak}F, min RH {rh}%, lapse {la} C/km.")
    else:
        why.append("Fuels too moist for High Risk triggers.")
    return {"category": NAMES[lvl], "trigger": trig[0] if trig else None, "all_triggers": trig, "why": why, "erc_pct": p}


# ------------------------------------------------------------------ chance of a significant fire
# Each PSA-day gets an estimated chance of a significant fire (a new one, or significant growth on one).
# The colors follow it: under 1% little/no risk, 1-5% low, 5-10% moderate, 10-20% a wind or burn-environment
# High Risk day, above 20% a lightning High Risk day. The starting numbers come from the Dec 2026 review of
# issued forecasts; the History step then rescales them by season and PSA from what actually happened.
PROB_DEFAULTS = {
    "prob_bands": [1, 5, 10, 20],                  # % : green | yellow | brown | W/B | L
    # chance by ERC percentile before weather (%), linear between points
    "prob_erc_knots": [[0, 0.4], [30, 0.7], [50, 1.1], [60, 1.8], [70, 2.8], [80, 4.2], [90, 6.2], [95, 7.8], [97, 9.5], [100, 11]],
    "prob_season": {"winter": 0.35, "spring": 1.0, "summer": 1.25, "fall": 0.6},
    "prob_psa": {"SW05": 0.8, "SW14N": 0.8},       # PSAs where Moderate hasn't verified
    "prob_wind": 2.2,                              # critical wind + RH
    "prob_burn": 2.0,                              # burn environment
    "prob_dlp": {"2": 2.5, "3": 3.5},              # moderate / high dry lightning potential
    "prob_storms_dry": 2.5,                        # storms over 15%+ with little rain
    "prob_thunder": 1.8,                           # scattered storms with low RH after hot days
    "prob_bi_hdwi": 1.3,                           # BI at its 90th percentile or HDWI at threshold
    "prob_fires": 1.5,                             # significant fires growing in the PSA (growth days count)
    "prob_resources": 1.1,                         # slim crews/teams with fires going
    "prob_rain_wetting": 0.15, "prob_rain_light": 0.5,
    "prob_cap": 60,
    "smooth_week": True,                           # neighbouring days move at most one step
    "smooth_from_previous_lead": 2,                # from this lead on, at most one step from the last issuance
}
LEVEL = {"green": 1, "yellow": 2, "brown": 3}


def _prob_cfg(cfg):
    c = {k: (dict(v) if isinstance(v, dict) else v) for k, v in PROB_DEFAULTS.items()}
    for k, v in cfg.items():
        if k in PROB_DEFAULTS:
            c[k] = {**c[k], **v} if isinstance(c[k], dict) and isinstance(v, dict) else v
    return c


def _interp(knots, x):
    xs, ys = [k[0] for k in knots], [k[1] for k in knots]
    return float(np.interp(x, xs, ys))


def fire_chance(cfg, psa, rec, d, learned=None):
    """(chance %, chance before the learned correction, evidence dict, reasons) for one PSA-day."""
    pc = _prob_cfg(cfg)
    gv = lambda f, i: (rec.get(f) or [None] * 7)[i] if 0 <= i < 7 else None
    erc = gv("erc", d)
    if erc is None:
        return None, None, {}, ["No ERC for this PSA-day."]
    pct = erc_pct(cfg, psa, erc)
    season = _season(cfg, (rec.get("dates") or [None] * 7)[d])
    rh, tx, th, la, q90 = gv("minrh", d), gv("tmax", d), gv("thunder", d), gv("lapse", d), gv("qpf90", d)
    def wind_ok(i):
        w, g, r = gv("wind", i), gv("gust", i), gv("minrh", i)
        return r is not None and r <= cfg["wind_rh_max"] and ((w or 0) >= cfg["wind_sustained_mph"] or (g or 0) >= cfg["wind_gust_mph"])
    ps = cfg["psas"].get(psa, {})
    hot = ps.get("hot_day_f") or cfg["hot_day_default_f"]
    peak = ps.get("peak_tmax_f") or cfg["much_above_peak_default_f"]
    dl = gv("dlp", d) or 0
    storms_dry = th is not None and th >= cfg.get("lightning_dry_coverage_pct", 15) and \
        (q90 is None or q90 < cfg.get("dlp_storm_qpf_in", 0.10)) and rh is not None and rh < cfg["lightning_rh_below"] + 5
    thunder = False
    if th is not None and th >= cfg["lightning_coverage_pct"] and rh is not None and rh < cfg["lightning_rh_below"]:
        hot_n = sum(1 for k in range(d - 3, d) if k >= 0 and (gv("tmax", k) or -999) >= hot)
        thunder = hot_n >= min(cfg["lightning_hot_days"], d)
    ev = {"erc_pct": pct, "season": season, "wind": wind_ok(d),
          "burn": tx is not None and tx >= peak and rh is not None and rh <= cfg["burn_rh_max"] and la is not None and la >= cfg["burn_lapse_c_km"],
          "dlp": dl, "storms_dry": storms_dry, "thunder": thunder}
    ev["lightning"] = dl >= 2 or storms_dry or thunder
    ev = {k: (bool(v) if isinstance(v, (bool, np.bool_)) else v) for k, v in ev.items()}
    ev["dlp"] = int(dl)
    why = []
    p0 = _interp(pc["prob_erc_knots"], pct)
    sfx = "th" if 10 <= pct % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(pct % 10, "th")
    src = gv("source", d)
    why.append(f"ERC {erc:g}{' (' + src + ')' if src else ''} is about the {pct}{sfx} percentile: about {p0:.1f}% on fuels alone.")
    f = [("season (" + season + ")", pc["prob_season"].get(season, 1.0))]
    if pc["prob_psa"].get(psa):
        f.append(("this PSA's record", pc["prob_psa"][psa]))
    if ev["wind"]:
        f.append((f"critical wind (gust {gv('gust', d)} mph, min RH {rh}%)", pc["prob_wind"]))
    lm = max(pc["prob_dlp"].get(str(dl), 1.0), pc["prob_storms_dry"] if storms_dry else 1.0, pc["prob_thunder"] if thunder else 1.0)
    if lm > 1:
        f.append(("dry lightning (" + ", ".join(x for x, y in ((["", "", "moderate potential", "high potential"][dl], dl >= 2),
                                                              ("storms with little rain", storms_dry), ("storms after hot days", thunder)) if y) + ")", lm))
    if ev["burn"]:
        f.append((f"burn environment (Tmax {tx}F, min RH {rh}%, lapse {la})", pc["prob_burn"]))
    bi, hd = gv("bi_pct", d), gv("hdwi", d)
    if (bi is not None and bi >= cfg["bi_raise_pct"]) or (hd is not None and hd >= cfg["hdwi_raise"]):
        f.append((f"BI ~{bi}th pct / HDWI {hd}", pc["prob_bi_hdwi"]))
    fd = gv("fire_demand", d)
    if fd is not None and fd >= cfg.get("fires_raise_level", 2):
        f.append((f"{DEMAND[fd]} fire activity on the ground", pc["prob_fires"]))
    rs = gv("res_stress", d)
    if rs is not None and rs >= cfg.get("res_raise_level", 2) and gv("res_active", d):
        f.append(("slim crews/teams with fires going", pc["prob_resources"]))
    q, qp = gv("qpf", d), gv("qpf", d - 1)
    if (q or 0) >= cfg["wetting_rain_in"] or (qp or 0) >= cfg["wetting_rain_in"]:
        f.append((f'wetting rain ({q or 0}" today, {qp or 0}" yesterday)', pc["prob_rain_wetting"]))
    elif q is not None and q >= cfg["light_rain_in"]:
        f.append((f'light rain ({q}")', pc["prob_rain_light"]))
    raw = p0
    for _, m in f:
        raw *= m
    lc = 1.0
    if learned:
        lc = (learned.get("season", {}).get(season, 1.0)) * (learned.get("psa", {}).get(psa, 1.0))
        if abs(lc - 1) >= 0.05:
            f.append(("correction learned from past fires", lc))
    prob = min(pc["prob_cap"], raw * lc)
    raw = min(pc["prob_cap"], raw)
    if f:
        why.append("Then " + "; ".join(f"{t} x{m:.2g}" for t, m in f) + ".")
    why.append(f"Chance of a significant fire: about {prob:.1f}%.")
    ev["factors"] = [["fuels (ERC %dth pct)" % pct, round(p0, 2)]] + [[t, round(float(m), 3)] for t, m in f]
    return round(prob, 2), round(raw, 2), ev, why


def category_from_chance(prob, ev, cfg):
    """Color and trigger from the chance, using the trigger the weather supports."""
    b = _prob_cfg(cfg)["prob_bands"]
    if prob is None:
        return "nodata", None
    if prob < b[0]:
        return "green", None
    if prob < b[1]:
        return "yellow", None
    if prob < b[2]:
        return "brown", None
    if ev.get("lightning") and prob >= b[3]:
        return "brown", "L"
    if ev.get("wind"):
        return "brown", "W"
    if ev.get("burn"):
        return "brown", "B"
    return "brown", None              # likely enough, but no High Risk event to name


def _lvl(c):
    return 0 if c["category"] == "nodata" else 4 if c.get("trigger") else LEVEL[c["category"]]


def _set_lvl(c, lv, ev, note):
    """Move one PSA-day to level lv (1-4), keeping a trigger only where the weather supports one."""
    if lv >= 4:
        t = "L" if ev.get("lightning") else "W" if ev.get("wind") else "B" if ev.get("burn") else None
        if t is None:
            lv = 3
        else:
            c["category"], c["trigger"] = "brown", t
    if lv <= 3:
        c["category"], c["trigger"] = {1: "green", 2: "yellow", 3: "brown"}[lv], None
    c["all_triggers"] = [c["trigger"]] if c.get("trigger") else []
    c["why"].append(note)
    c["smoothed"] = True


def smooth_week(cells, cfg, prev=None, days=None):
    """No jumps: neighbouring days differ by at most one step (little/no, low, moderate, High Risk), and from
    lead smooth_from_previous_lead on a day moves at most one step from the previous issuance. A step is
    closed by raising the quieter day when its chance is at least half way to the next band; otherwise the
    busier day comes down a step."""
    pc = _prob_cfg(cfg)
    b = pc["prob_bands"]
    names = {1: "little/no risk", 2: "low risk", 3: "moderate risk", 4: "High Risk"}
    if prev and days:
        for i, c in enumerate(cells):
            pv = prev.get(days[i])
            if i < pc["smooth_from_previous_lead"] or pv is None or c["category"] == "nodata":
                continue
            lv = _lvl(c)
            if abs(lv - pv) > 1:
                to = pv + (1 if lv > pv else -1)
                _set_lvl(c, to, c.get("ev", {}), f"Kept within one step of the last issuance ({names[pv]}) -> {names[to]}.")
    if not pc["smooth_week"]:
        return cells
    for _ in range(20):
        changed = False
        for i in range(len(cells) - 1):
            a, z = cells[i], cells[i + 1]
            la, lz = _lvl(a), _lvl(z)
            if 0 in (la, lz) or abs(la - lz) < 2:
                continue
            lo, hi = (a, z) if la < lz else (z, a)
            llo, lhi = min(la, lz), max(la, lz)
            nxt = b[llo - 1]                       # the chance where the quieter day's next band starts
            if (lo.get("prob") or 0) >= 0.5 * nxt:
                _set_lvl(lo, llo + 1, lo.get("ev", {}), f"Raised to {names[llo + 1]} so the week builds gradually "
                                                        f"(a {names[lhi]} day is next to it).")
            else:
                _set_lvl(hi, lhi - 1, hi.get("ev", {}), f"Eased to {names[lhi - 1]} so the week changes gradually "
                                                        f"(next to a {names[llo]} day).")
            changed = True
        if not changed:
            break
    return cells


def classify_chance(cfg, psa, rec, d, learned=None):
    prob, raw, ev, why = fire_chance(cfg, psa, rec, d, learned)
    cat, trig = category_from_chance(prob, ev, cfg)
    if prob is not None and prob >= _prob_cfg(cfg)["prob_bands"][2] and not trig:
        why.append("Likely enough for High Risk, but no wind, lightning or burn-environment event to name: moderate.")
    if prob is not None and ev.get("lightning") and trig != "L" and prob >= _prob_cfg(cfg)["prob_bands"][2]:
        why.append(f"Lightning expected, but L needs {_prob_cfg(cfg)['prob_bands'][3]}%+.")
    mon = (rec.get("monsoon") or [None] * 7)[d]
    if mon:
        why.append("Monsoon moisture " + ("arriving (dewpoints climbing)." if mon == "onset" else "in place."))
    return {"category": cat, "trigger": trig, "all_triggers": [trig] if trig else [], "why": why,
            "erc_pct": ev.get("erc_pct"), "prob": prob, "prob_raw": raw, "ev": ev}


def _previous_issuance(issued, run):
    """{psa: {date: level}} from the last archived run before this one."""
    d = os.path.join(VERIFY_DIR, "outlook")
    if not os.path.isdir(d):
        return {}
    tag = f"{issued}_{run}"
    files = sorted(f for f in os.listdir(d) if f.endswith(".csv") and f[:-4] < tag)
    if not files:
        return {}
    x = pd.read_csv(os.path.join(d, files[-1]))
    out = {}
    for r in x.itertuples():
        lv = 4 if isinstance(r.trigger, str) and r.trigger else LEVEL.get(r.category)
        if lv:
            out.setdefault(r.psa, {})[r.date] = lv
    return out


TRIG_NAME = {"W": "Wind", "L": "Lightning", "B": "Burn environment"}
CAT_NAME = {"green": "little or no risk", "yellow": "low risk", "brown": "moderate risk", "nodata": "no data"}


def _plist(ps):
    ps = list(ps)
    return ps[0] if len(ps) == 1 else ", ".join(ps[:-1]) + " and " + ps[-1]


def _day(d):
    return f"{datetime.fromisoformat(d):%a %b %-d}"


# ---- plain-language areas instead of PSA codes
STATE_BOX = {"AZ": (-114.82, -109.05, 31.33, 37.0), "NM": (-109.05, -103.0, 31.33, 37.0)}
_REGION = {}


def load_regions(psa_path):
    """Give each PSA a description such as 'northern AZ' or 'east-central NM' from its boundary's center point."""
    _REGION.clear()
    if not psa_path or not os.path.exists(psa_path):
        return
    for f in json.load(open(psa_path))["features"]:
        pr = f["properties"]
        x, y = pr.get("lx"), pr.get("ly")
        if x is None:
            continue
        if x > -106.7 and y < 32.0:
            _REGION[pr["psa"]] = ("TX", "far west")
            continue
        st = "AZ" if x < -109.05 else "NM"
        x0, x1, y0, y1 = STATE_BOX[st]
        fx, fy = (x - x0) / (x1 - x0), (y - y0) / (y1 - y0)
        ns = "north" if fy > 0.62 else "south" if fy < 0.33 else "central"
        ew = "west" if fx < 0.33 else "east" if fx > 0.67 else "central"
        word = {("north", "west"): "northwest", ("north", "central"): "northern", ("north", "east"): "northeast",
                ("central", "west"): "west-central", ("central", "central"): "central", ("central", "east"): "east-central",
                ("south", "west"): "southwest", ("south", "central"): "southern", ("south", "east"): "southeast"}[(ns, ew)]
        _REGION[pr["psa"]] = (st, word)


def _area(psas):
    """'northern and central AZ', 'much of NM', 'across the Southwest' ..."""
    psas = [p for p in psas]
    if not psas:
        return "the area"
    if not _REGION:
        return "parts of the area"
    known = [p for p in SW_PSAS if p in _REGION]
    if len(psas) >= 0.8 * len(known):
        return "across the Southwest" if len(psas) == len(known) else "across most of the Southwest"
    out = []
    for st in ("AZ", "NM", "TX"):
        allst = [p for p in known if _REGION[p][0] == st]
        mine = [p for p in psas if _REGION.get(p, ("", ""))[0] == st]
        if not mine:
            continue
        if st == "TX":
            out.append("far west Texas")
        elif len(mine) == len(allst):
            out.append(f"all of {st}")
        elif len(mine) >= 0.7 * len(allst):
            out.append(f"much of {st}")
        else:
            words = []
            for p in mine:
                w = _REGION[p][1]
                if w not in words:
                    words.append(w)
            # fold e.g. northwest + northern + northeast into 'northern'
            for band, group in (("northern", {"northwest", "northern", "northeast"}),
                                ("southern", {"southwest", "southern", "southeast"}),
                                ("central", {"west-central", "central", "east-central"})):
                if len(group & set(words)) >= 2:
                    words = [w for w in words if w not in group]
                    words.insert(0, band)
            order = ["northwest", "northern", "northeast", "west-central", "central", "east-central",
                     "southwest", "southern", "southeast"]
            words.sort(key=order.index)
            out.append(f"{_plist(words)} {st}")
    return _plist(out)


def _in(psas):
    a = _area(psas)
    return a if a.startswith("across") else "in " + a


def _wd(days, i):
    return "Today" if i == 0 else f"{datetime.fromisoformat(days[i]):%A}"


def _days_text(days, idx):
    """'Wednesday', 'Wednesday and Thursday', or 'Wednesday through Friday'."""
    idx = sorted(set(idx))
    if len(idx) == 1:
        return _wd(days, idx[0])
    if idx == list(range(idx[0], idx[-1] + 1)):
        joiner = " and " if len(idx) == 2 else " through "
        return _wd(days, idx[0]) + joiner + _wd(days, idx[-1])
    return _plist([_wd(days, i) for i in idx])


def _paragraphs(sentences, max_words=110):
    """Join sentences into paragraphs, starting a new one when a paragraph runs long.
    A sentence tuple (text, True) marks a good place to break (start of a new day/period)."""
    paras, cur, words = [], [], 0
    for text, breakable in sentences:
        n = len(text.split())
        if cur and breakable and words + n > max_words:
            paras.append(" ".join(cur))
            cur, words = [], 0
        cur.append(text)
        words += n
    if cur:
        paras.append(" ".join(cur))
    return paras


AREA = {"SW01": "northwest Arizona", "SW02": "west-central Arizona", "SW03": "the southwest Arizona deserts",
        "SW04": "the Four Corners", "SW05": "the Mogollon Rim", "SW06N": "central Arizona", "SW06S": "southeast Arizona",
        "SW07": "the northwest New Mexico mountains", "SW08": "the White Mountains and Gila",
        "SW09": "the southern New Mexico lowlands", "SW10": "the Sangre de Cristos", "SW11": "central New Mexico",
        "SW12": "the south-central New Mexico mountains", "SW13": "the northeast New Mexico plains",
        "SW14N": "the southeast New Mexico plains"}
AZ = {"SW01", "SW02", "SW03", "SW04", "SW05", "SW06N", "SW06S"}
NM = {"SW07", "SW08", "SW09", "SW10", "SW11", "SW12", "SW13", "SW14N"}
REGIONS = [("northern Arizona", {"SW01", "SW04", "SW05"}), ("southern Arizona", {"SW03", "SW06S", "SW06N"}),
           ("western Arizona", {"SW01", "SW02", "SW03"}), ("the Rim country and White Mountains", {"SW05", "SW08", "SW06N"}),
           ("northern New Mexico", {"SW07", "SW10", "SW13"}), ("southern New Mexico", {"SW09", "SW12", "SW14N"}),
           ("the eastern New Mexico plains", {"SW13", "SW14N", "SW11"}),
           ("the central and northern mountains", {"SW07", "SW10", "SW11"})]


def where(psas):
    """Describe a set of PSAs loosely: 'across the Southwest', 'much of New Mexico', 'northern Arizona and the Gila'."""
    sel = set(psas)
    if not sel:
        return "the area"
    if len(sel) >= 12:
        return "across the Southwest"
    parts = []
    az, nm = sel & AZ, sel & NM
    left = set(sel)
    if len(az) >= 5:
        parts.append("much of Arizona"); left -= AZ
    if len(nm) >= 6:
        parts.append("much of New Mexico"); left -= NM
    for name, rs in sorted(REGIONS, key=lambda r: -len(r[1] & left)):
        if len(rs & left) >= 2:
            parts.append(name); left -= rs
    parts += [AREA[p] for p in SW_PSAS if p in left]
    if len(parts) > 3:
        st = [s for s, grp in (("Arizona", az), ("New Mexico", nm)) if grp]
        return "parts of " + " and ".join(st)
    return _plist(parts)


def _gust_words(v):
    if v < 25:
        return None
    if v < 35:
        return "breezy afternoons"
    lo = int(5 * np.floor((v - 4) / 5))
    return f"gusts of {lo} to {lo + 10} mph" if v < 58 else "gusts over 50 mph"


def _rh_words(lo, hi=None):
    def one(v):
        return ("the single digits" if v < 10 else "the low teens" if v < 13 else "the mid-teens" if v < 17
                else "the upper teens" if v < 20 else "the 20s" if v < 30 else "the 30s" if v < 40 else "the 40s or higher")
    a = one(lo)
    if hi is None or one(hi) == a:
        return a
    return f"{a} to {one(hi).replace('the ', '')}"


def _temp_words(anom):
    if anom is None:
        return None
    return ("well above normal" if anom >= 8 else "a few degrees above normal" if anom >= 3 else
            "near normal" if anom > -3 else "a few degrees below normal" if anom > -8 else "well below normal")


def auto_discussion(days, psas, out, fires=None, cfg=None, pmeta=None, climo=None):
    """A weather discussion that reads like a forecaster wrote it: day order, broad areas, ranges not exact numbers."""
    cfg = cfg or {}
    val = lambda p, f, i: (psas[p].get(f) or [None] * 7)[i]
    if not any(val(p, "gust", 0) is not None or val(p, "minrh", 0) is not None for p in SW_PSAS):
        return ["Model guidance was not available for this run, so there is no weather discussion this time."]
    wd = lambda i: "today" if i == 0 else "tomorrow" if i == 1 else f"{datetime.fromisoformat(days[i]):%A}"
    gcut = cfg.get("wind_gust_mph", 35)

    D = []
    for i in range(7):
        g = {p: val(p, "gust", i) for p in SW_PSAS if val(p, "gust", i) is not None}
        rh = {p: val(p, "minrh", i) for p in SW_PSAS if val(p, "minrh", i) is not None}
        an = []
        for p in SW_PSAS:
            n = (psas[p].get("normal") or {}).get("tmax")
            t = val(p, "st_tmax", i)
            if n and n[i] is not None and t is not None:
                an.append(t - n[i])
        D.append({
            "g": g, "rh": rh,
            "windy": {p for p, v in g.items() if v >= gcut},
            "breezy": {p for p, v in g.items() if 25 <= v < gcut},
            "dry": {p for p, v in rh.items() if v <= 15},
            "wet": {p for p in SW_PSAS if (val(p, "qpf", i) or 0) >= 0.10},
            "light": {p for p in SW_PSAS if 0.02 <= (val(p, "qpf", i) or 0) < 0.10},
            "storms": {p for p in SW_PSAS if (val(p, "thunder", i) or 0) >= 15},
            "dlm": {p for p in SW_PSAS if (val(p, "dlp", i) or 0) == 2},
            "dlh": {p for p in SW_PSAS if (val(p, "dlp", i) or 0) >= 3},
            "onset": {p for p in SW_PSAS if (psas[p].get("monsoon") or [None] * 7)[i] == "onset"},
            "monsoon": {p for p in SW_PSAS if (psas[p].get("monsoon") or [None] * 7)[i] == "established"},
            "trig": {t: {p for p in SW_PSAS if out[p][i]["trigger"] == t} for t in "WLB"},
            "anom": float(np.mean(an)) if an else None,
        })

    def sig(d):
        big = lambda st: len(st) >= 3
        return (big(d["windy"]), big(d["dry"]), big(d["wet"]) or big(d["light"]), bool(d["storms"]),
                bool(d["dlm"] or d["dlh"]), bool(d["onset"]), any(d["trig"].values()), _temp_words(d["anom"]))
    periods, cur = [], [0]
    for i in range(1, 7):
        if sig(D[i]) == sig(D[cur[-1]]) and not any(D[i]["trig"].values()) and len(cur) < 4:
            cur.append(i)
        else:
            periods.append(cur)
            cur = [i]
    periods.append(cur)

    def span(ids):
        if len(ids) == 1:
            return wd(ids[0])
        a, b = wd(ids[0]), wd(ids[-1])
        if ids[-1] >= 5 and ids[0] >= 4 and len(ids) >= 2 and datetime.fromisoformat(days[ids[-1]]).weekday() in (5, 6):
            return "the weekend" if {datetime.fromisoformat(days[k]).weekday() for k in ids} <= {5, 6} else f"{a} into the weekend"
        return f"{a} and {b}" if len(ids) == 2 else f"{a} through {b}"

    S = []
    # opening line: the overall feel of the week
    nwin = sum(1 for d in D if len(d["windy"]) >= 3)
    nwet = sum(1 for d in D if len(d["wet"]) >= 3)
    ndry = sum(1 for d in D if len(d["dry"]) >= 3)
    ndl = sum(1 for d in D if d["dlh"] or d["dlm"])
    if any(any(d["trig"].values()) for d in D):
        S.append(("There are a couple of periods of real concern in the week ahead.", False))
    elif ndl >= 2:
        S.append(("Storms are back in the picture this week, and some of them may not bring much rain.", False))
    elif nwin >= 3:
        S.append(("An active, windy pattern looks to set up over the next week.", False))
    elif nwet >= 3:
        S.append(("An unsettled pattern brings several rounds of moisture over the next week.", False))
    elif ndry >= 4:
        S.append(("A dry pattern holds through much of the week.", False))
    else:
        S.append(("A fairly quiet week is ahead across the Southwest.", False))
    # humidity that stays low all week is said once, not every day
    rh_all = [min(d["rh"].values()) for d in D if d["rh"]]
    steady_dry = sum(1 for d in D if len(d["dry"]) >= 8) >= 5
    if steady_dry:
        allp = set().union(*[d["dry"] for d in D])
        S.append((f"Afternoon humidity stays low much of the week, mostly in {_rh_words(np.median(rh_all), 15)} "
                  f"{_in_where(allp)}.", False))
    verbs1 = ["brings", "looks to bring", "should bring", "turns to"]
    verbs2 = ["bring", "look to bring", "should bring", "turn to"]
    prev = {}
    for k, ids in enumerate(periods):
        d0 = D[ids[0]]
        U = lambda key: set().union(*[D[i][key] for i in ids])
        windy, breezy, dry, wet, light = U("windy"), U("breezy"), U("dry"), U("wet"), U("light")
        dlh, dlm, onset, mons, storms = U("dlh"), U("dlm") - U("dlh"), U("onset"), U("monsoon"), U("storms")
        when = span(ids)
        When = when[0].upper() + when[1:]
        bits = []
        if windy:
            pk = max(max(D[i]["g"].get(p, 0) for p in windy) for i in ids)
            bits.append(f"{_gust_words(pk)} {_in_where(windy)}")
        elif len(breezy) >= 3:
            bits.append(f"breezy afternoons {_in_where(breezy)}")
        if dry:
            lo = min(min(D[i]["rh"].get(p, 99) for p in dry) for i in ids)
            hi = max(max(D[i]["rh"].get(p, 0) for p in dry) for i in ids)
            phrase = _rh_words(lo, min(hi, 15))
            if steady_dry and not (lo < 10 <= np.median(rh_all)):
                pass                                      # already said in the opening
            elif steady_dry:
                bits.append(f"humidity dipping into the single digits {_in_where({p for p in dry if min(D[i]['rh'].get(p, 99) for i in ids) < 10})}")
            elif prev.get("rh") == (phrase, frozenset(dry)):
                bits.append("more of the same low humidity")
            else:
                bits.append(f"afternoon humidity in {phrase} {_in_where(dry)}")
            prev["rh"] = (phrase, frozenset(dry))
        if wet:
            bits.append(f"a good chance of wetting rain {_in_where(wet)}")
        elif len(light) >= 3:
            bits.append(f"a few light showers {_in_where(light)}")
        tw = _temp_words(np.mean([D[i]["anom"] for i in ids if D[i]["anom"] is not None]) if any(D[i]["anom"] is not None for i in ids) else None)
        one = len(ids) == 1 or when.startswith("the")
        if not bits and (dlh or dlm or onset or mons or storms):
            t = f" Temperatures run {tw}." if tw else ""
            line = f"{When} {'turns' if one else 'turn'} more unsettled.{t}"
        elif not bits:
            calm = "light winds" if not breezy else "a bit of an afternoon breeze"
            t = f" Temperatures run {tw}." if tw else ""
            line = f"{When} {'looks' if one else 'look'} quiet and dry with {calm}.{t}"
        else:
            t = f" Temperatures run {tw}." if tw and k > 0 and tw != _temp_words(D[periods[k - 1][0]]["anom"]) else \
                (f" Temperatures run {tw}." if tw and k == 0 else "")
            body = bits[0] if len(bits) == 1 else ", ".join(bits[:-1]) + ("," if len(bits) > 2 else "") + " and " + bits[-1]
            v = (verbs1 if len(ids) == 1 or when.startswith("the") else verbs2)[k % 3]
            line = f"{When} {v} {body}.{t}"
        S.append((line, True))

        # storms, dry lightning and the monsoon
        if onset:
            S.append((f"Moisture starts working in {_in_where(onset).replace('in ', 'over ', 1)}, with dewpoints climbing from the 40s "
                      f"toward the 50s. That early transition is often when dry lightning is most likely.", False))
        if mons:
            S.append((f"Monsoon moisture looks to be in place {_in_where(mons)}, with dewpoints in the 50s, so storms there "
                      f"should turn wetter.", False))
        mixed = dlh & wet
        dlh = dlh - wet
        if dlh:
            S.append((f"High-based storms with little rain beneath them are the main concern {_in_where(dlh)}, and dry lightning "
                      f"and gusty outflow winds are a real threat there.", False))
        if mixed:
            S.append((f"Storms {_in_where(mixed)} look like a mix of wet and dry, so new starts are possible outside the "
                      f"heavier cores.", False))
        elif dlm:
            S.append((f"A few high-based storms {_in_where(dlm)} could put down dry lightning.", False))
        elif storms and not wet:
            S.append((f"Scattered storms develop {_in_where(storms)}.", False))

        for t in "WB":
            ps = set().union(*[D[i]["trig"][t] for i in ids])
            if ps:
                txt = ("Critical wind and very low humidity line up " if t == "W" else
                       "Unusual heat, very dry air and an unstable atmosphere come together ")
                S.append((txt + f"{_in_where(ps)}, enough for a High Risk {'wind' if t == 'W' else 'burn environment'} event.", False))

    # trend to close
    an = [d["anom"] for d in D if d["anom"] is not None]
    if len(an) >= 5:
        if an[-1] - an[0] >= 6:
            S.append(("Temperatures trend warmer late in the period.", False))
        elif an[0] - an[-1] >= 6:
            S.append(("A cooling trend takes hold late in the period.", False))
    return _paragraphs(S)


def _in_where(ps):
    w = where(ps)
    return w if w.startswith("across") else "over " + w


# ------------------------------------------------------------------ FEMS
# Public, no-login endpoints (FEMS TechNote 2025-09 and Climatology API guide).
FEMS_GQL = "https://fems.fs2c.usda.gov/api/climatology/graphql"
FEMS_DL = "https://fems.fs2c.usda.gov/api/ext-climatology/"
FEMS_NFDR_PATHS = ["download-nfdr-daily-summary/", "download-nfdr-dailysummary/"]
FEMS_STATES = ["AZ", "NM", "TX"]          # TX catches stations right along the NM border
# Output names, the header names FEMS uses (normalized), and the column position as a fallback.
FEMS_COLS = {
    "fm1": (["1hrfm"], 4), "fm10": (["10hrfm"], 6), "fm100": (["100hrfm"], 8), "fm1000": (["1000hrfm"], 10),
    "kbdi": (["kbdi"], 12), "gsi": (["gsi"], 13), "woody": (["woodylfi", "woodyfm", "woodylfm", "woody"], 14),
    "herb": (["herbaceouslfi", "herbaceousfm", "herblfi", "herbfm", "herbaceous", "herb"], 15),
    "ic": (["ic", "ignitioncomponent"], 16), "erc": (["erc", "energyreleasecomponent"], 18),
    "sc": (["sc", "spreadcomponent"], 20), "bi": (["bi", "burningindex"], 22),
}
FEMS_FIELDS = list(FEMS_COLS)


def _http(url, data=None, headers=None, timeout=120, tries=3):
    import time
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {"User-Agent": "sw-psa-map"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"  retry {url[:90]}… ({e})", flush=True)
            time.sleep(5 * (k + 1))


def fems_discover_stations(psa_path):
    """Find NFDRS stations in AZ/NM/TX through the FEMS GraphQL API and assign them to PSAs."""
    import shapely
    q = """query($s:String,$p:Int,$n:Int){stationMetaData(stateId:$s,page:$p,per_page:$n){
           _metadata{page_count total_count} data{station_id station_name latitude longitude station_status network_name last_observation}}}"""
    rows = []
    for st in FEMS_STATES:
        page = 0
        while True:
            body = json.dumps({"query": q, "variables": {"s": st, "p": page, "n": 500}}).encode()
            res = json.loads(_http(FEMS_GQL, body, {"Content-Type": "application/json", "User-Agent": "sw-psa-map"}))
            if res.get("errors"):
                raise RuntimeError(res["errors"][0].get("message"))
            blk = res["data"]["stationMetaData"]
            rows += blk["data"] or []
            page += 1
            if page >= (blk["_metadata"].get("page_count") or 1):
                break
    psas = load_psas(psa_path)
    out = {p: [] for p in SW_PSAS}
    for r in rows:
        try:
            x, y = float(r["longitude"]), float(r["latitude"])
        except (TypeError, ValueError):
            continue
        if str(r.get("station_status") or "A").upper()[:1] not in ("A", ""):   # skip inactive
            continue
        for p, g in psas.items():
            if p in out and shapely.contains_xy(g, x, y):
                out[p].append({"id": str(r["station_id"]), "name": r.get("station_name")})
                break
    return out


def fems_download(station_ids, start, end, dataset="all", fuel="Y"):
    """Daily NFDRS summary CSV for a list of stations -> DataFrame (one row per station-date-type)."""
    import io
    frames = []
    multi_year = (end - start).days > 366
    chunk = 1 if multi_year else (10 if (end - start).days > 14 else 40)
    for i in range(0, len(station_ids), chunk):
        ids = ",".join(station_ids[i:i + chunk])
        txt = _fems_get(FEMS_NFDR_PATHS, {"dataset": dataset, "startDate": start.isoformat(), "endDate": end.isoformat(),
                                          "dataFormat": "csv", "stationIds": ids, "fuelModels": fuel}, f"NFDRS {ids[:40]}")
        if not txt or not txt.strip():
            continue
        raw = pd.read_csv(io.StringIO(txt))
        if raw.empty:
            continue
        norm = {re.sub(r"[^a-z0-9]", "", c.lower()): c for c in raw.columns}
        df = pd.DataFrame()
        df["station"] = raw[norm.get("stationid", raw.columns[-1])].astype(str)
        df["date"] = pd.to_datetime(raw[norm.get("observationtime", raw.columns[1])]).dt.date
        df["type"] = raw[norm.get("nfdrtype", raw.columns[2])].astype(str).str.upper().str[0]
        for out, (names, pos) in FEMS_COLS.items():
            col = next((norm[n] for n in names if n in norm), raw.columns[pos] if pos < len(raw.columns) else None)
            df[out] = pd.to_numeric(raw[col], errors="coerce") if col is not None else np.nan
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def psa_hash(path):
    import hashlib
    return hashlib.md5(open(path, "rb").read()).hexdigest()[:12] if os.path.exists(path) else ""


def nwcg_key_raws(psa_path):
    """Key RAWS from the NWCG map service, assigned to the current PSAs by location (fallback station list)."""
    import shapely
    lon0, lon1, lat0, lat1 = SW_BBOX
    q = urllib.parse.urlencode({"where": "1=1", "outFields": "*", "f": "json", "returnGeometry": "true", "outSR": 4326,
                                "geometry": f"{lon0},{lat0},{lon1},{lat1}", "geometryType": "esriGeometryEnvelope",
                                "inSR": 4326, "spatialRel": "esriSpatialRelIntersects"})
    js = json.loads(_http(f"{NWCG_PSP}/2/query?{q}"))
    psas = load_psas(psa_path)
    out = {}
    for f in js.get("features", []):
        at, geo = f.get("attributes") or {}, f.get("geometry") or {}
        sid = next((str(v).strip().split(".")[0] for k, v in at.items()
                    if any(t in k.lower() for t in ("wims", "station_id", "stationid", "nfdrs", "raws_id", "sta_id"))
                    and re.fullmatch(r"\d{5,6}", str(v).strip().split(".")[0])), None)
        if not sid or "x" not in geo:
            continue
        psa = next((p for p, g in psas.items() if shapely.contains_xy(g, geo["x"], geo["y"])), None)
        if psa:
            out.setdefault(psa, []).append({"id": sid, "name": next((str(v) for k, v in at.items() if "name" in k.lower() and v), None)})
    return out


FEMS_DL2 = "https://fems.fs2c.usda.gov/api/climatology/"            # the path SWCC's spreadsheet uses
FEMS_WX_PATHS = ["download-wx-daily-summary/", "download-wx-dailysummary/", "download-weather-daily-summary/"]
VERIFY_DIR = "data/verify"


def _station_cfg_hash(a):
    import hashlib
    h = hashlib.md5()
    for f in (a.stations, a.psa):
        if os.path.exists(f):
            h.update(open(f, "rb").read())
    return h.hexdigest()[:12]


def load_sig(a):
    """SIG station lists from config/stations.json -> {psa: [{"id", "name"}]} (empty list = none set)."""
    cfg = json.load(open(a.stations)) if os.path.exists(a.stations) else {}
    out = {}
    for p in SW_PSAS:
        v = cfg.get(p) or []
        if isinstance(v, dict):
            v = v.get("stations") or []
        out[p] = [x if isinstance(x, dict) else {"id": str(x), "name": None} for x in v]
        for x in out[p]:
            x["id"] = str(x["id"])
    return out


def psa_meta(a):
    """Descriptions and significant-fire acres per PSA from config/stations.json."""
    cfg = json.load(open(a.stations)) if os.path.exists(a.stations) else {}
    return {p: {"description": (cfg.get(p) or {}).get("description") if isinstance(cfg.get(p), dict) else None,
                "sig_acres": (cfg.get(p) or {}).get("sig_acres") if isinstance(cfg.get(p), dict) else None}
            for p in SW_PSAS}


def fems_station_meta():
    """Every FEMS station in AZ/NM/TX: id -> {name, lat, lon, elev, status}."""
    q = """query($s:String,$p:Int,$n:Int){stationMetaData(stateId:$s,page:$p,per_page:$n){
           _metadata{page_count total_count} data{station_id station_name latitude longitude elevation station_status}}}"""
    out = {}
    for st in FEMS_STATES:
        page = 0
        while True:
            body = json.dumps({"query": q, "variables": {"s": st, "p": page, "n": 500}}).encode()
            res = json.loads(_http(FEMS_GQL, body, {"Content-Type": "application/json", "User-Agent": "sw-psa-map"}))
            if res.get("errors"):
                raise RuntimeError(res["errors"][0].get("message"))
            blk = res["data"]["stationMetaData"]
            for r in blk["data"] or []:
                try:
                    out[str(r["station_id"])] = {"name": r.get("station_name"), "lat": float(r["latitude"]),
                                                 "lon": float(r["longitude"]), "elev": r.get("elevation"),
                                                 "status": str(r.get("station_status") or "A")}
                except (TypeError, ValueError, KeyError):
                    continue
            page += 1
            if page >= (blk["_metadata"].get("page_count") or 1):
                break
    return out


def cmd_stations(a):
    """Write docs/fems_stations.json: the stations each PSA uses, with coordinates.
    SIG lists from config/stations.json; a PSA with an empty list uses every active NFDRS station inside it."""
    h = _station_cfg_hash(a)
    old = json.load(open(a.discovered)) if os.path.exists(a.discovered) else {}
    if old.get("_hash") == h and not a.rediscover and all("lat" in x for p in SW_PSAS for x in old.get(p, [])):
        print("Station list is current")
        return
    sig = load_sig(a)
    meta = {}
    try:
        meta = fems_station_meta()
        print(f"FEMS station metadata: {len(meta)} stations")
    except Exception as e:
        print(f"FEMS station metadata unavailable ({e})")
    oldc = {x["id"]: x for p in SW_PSAS for x in old.get(p, []) if "lat" in x}
    out = {"_hash": h}
    for p in SW_PSAS:
        lst = sig[p]
        if not lst and meta and os.path.exists(a.psa):
            import shapely
            g = load_psas(a.psa).get(p)
            lst = [{"id": i, "name": m["name"]} for i, m in meta.items()
                   if g is not None and m["status"].upper()[:1] in ("A", "") and shapely.contains_xy(g, m["lon"], m["lat"])]
        rows = []
        for x in lst:
            m = meta.get(x["id"]) or oldc.get(x["id"]) or {}
            row = {"id": x["id"], "name": (x.get("name") or m.get("name") or x["id"]).title()}
            if m.get("lat") is not None:
                row.update(lat=round(m["lat"], 4), lon=round(m["lon"], 4))
                if m.get("elev") is not None:
                    row["elev"] = m["elev"]
            rows.append(row)
        out[p] = rows
    missing = [x["id"] for p in SW_PSAS for x in out[p] if "lat" not in x]
    if missing:
        print(f"No coordinates for {', '.join(sorted(set(missing)))} (station-point verification skips them)")
    json.dump(out, open(a.discovered, "w"), indent=1)
    print(f"Wrote {a.discovered}: " + ", ".join(f"{p} {len(out[p])}" for p in SW_PSAS))


def load_station_map(a, full=False):
    if not os.path.exists(a.discovered) or json.load(open(a.discovered)).get("_hash") != _station_cfg_hash(a):
        a.rediscover = getattr(a, "rediscover", False)
        cmd_stations(a)
    st = json.load(open(a.discovered))
    return {p: (st.get(p, []) if full else [x["id"] for x in st.get(p, [])]) for p in SW_PSAS}


def _fems_get(paths, params, label):
    """Try each FEMS base URL and path; return CSV text or None."""
    last = None
    for base in (FEMS_DL, FEMS_DL2):
        for path in paths:
            try:
                txt = _http(f"{base}{path}?{urllib.parse.urlencode(params)}", timeout=300)
                if txt and ("," in txt[:300]):
                    return txt
            except Exception as e:
                last = e
    print(f"  FEMS {label}: no data ({last})", flush=True)
    return None


def _pick(norm, any_, must=(), none=(), prefer=()):
    cands = [(k, c) for k, c in norm.items() if any(x in k for x in any_) and all(m in k for m in must)
             and not any(n in k for n in none)]
    if not cands:
        return None
    for pf in prefer:
        for k, c in cands:
            if pf in k:
                return c
    return cands[0][1]


def fems_wx(station_ids, start, end, dataset, chunk=25):
    """FEMS daily weather summary -> station, date, tmax, tmin, minrh, maxrh, td, precip, wind, gust (deg F, %, in, mph)."""
    import io
    frames, header = [], None
    for i in range(0, len(station_ids), chunk):
        ids = ",".join(station_ids[i:i + chunk])
        txt = _fems_get(FEMS_WX_PATHS, {"dataset": dataset, "startDate": start.isoformat(), "endDate": end.isoformat(),
                                        "dataFormat": "csv", "stationIds": ids}, f"weather {dataset}")
        if not txt:
            continue
        raw = pd.read_csv(io.StringIO(txt))
        if raw.empty:
            continue
        header = list(raw.columns)
        norm = {re.sub(r"[^a-z0-9]", "", c.lower()): c for c in raw.columns}
        nt = ("time", "hour", "flag", "qa")
        col = {
            "station": _pick(norm, ("stationid", "station_id", "wimsid")) or raw.columns[-1],
            "date": _pick(norm, ("observationtime", "summarydate", "obsdate", "date"), none=("max", "min")) or raw.columns[1],
            "tmax": _pick(norm, ("temp", "tmp"), must=("max",), none=nt),
            "tmin": _pick(norm, ("temp", "tmp"), must=("min",), none=nt),
            "minrh": _pick(norm, ("rh", "humid"), must=("min",), none=nt),
            "maxrh": _pick(norm, ("rh", "humid"), must=("max",), none=nt),
            "td": _pick(norm, ("dew", "dpt"), none=nt, prefer=("avg", "mean", "max")),
            "precip": _pick(norm, ("precip", "rain", "ppt", "pcp"), none=nt + ("dur", "rate")),
            "wind": _pick(norm, ("windspeed", "wspd", "wind"), none=nt + ("dir", "gust", "run"), prefer=("max", "avg")),
            "gust": _pick(norm, ("gust", "peakwind"), none=nt + ("dir",)),
        }
        df = pd.DataFrame({"station": raw[col["station"]].astype(str).str.split(".").str[0],
                           "date": pd.to_datetime(raw[col["date"]]).dt.date})
        for k in ("tmax", "tmin", "minrh", "maxrh", "td", "precip", "wind", "gust"):
            df[k] = pd.to_numeric(raw[col[k]], errors="coerce") if col[k] is not None else np.nan
        for k, lo, hi in (("tmax", -40, 130), ("tmin", -60, 120), ("minrh", 0, 100), ("maxrh", 0, 100),
                          ("td", -60, 90), ("precip", 0, 15), ("wind", 0, 150), ("gust", 0, 200)):
            df.loc[(df[k] < lo) | (df[k] > hi), k] = np.nan
        frames.append(df)
    if header:
        os.makedirs("docs", exist_ok=True)
        open("docs/fems_wx_columns.txt", "w").write(f"{dataset}: " + ", ".join(header) + "\n")
    if not frames:
        return pd.DataFrame()
    df = pd.concat(frames, ignore_index=True)
    df["type"] = "O" if dataset == "observation" else "F"
    return df.groupby(["station", "date", "type"], as_index=False).agg(
        {k: ("min" if k == "minrh" else "max" if k in ("tmax", "maxrh", "wind", "gust", "precip") else "mean")
         for k in ("tmax", "tmin", "minrh", "maxrh", "td", "precip", "wind", "gust")})


def vpd_kpa(tmax_f, minrh):
    """Afternoon vapor pressure deficit (kPa) from max temperature (F) and minimum RH (%)."""
    tc = (np.asarray(tmax_f, dtype=float) - 32) * 5 / 9
    return 0.6112 * np.exp(17.67 * tc / (tc + 243.5)) * (1 - np.clip(np.asarray(minrh, dtype=float), 0, 100) / 100)


def psa_daily(df, smap, fields=None):
    """Average stations into one value per PSA-day; observed beats forecast for the same station-day."""
    fields = fields or FEMS_FIELDS
    if df.empty:
        return pd.DataFrame()
    df = df.sort_values("type", key=lambda s: s.map({"O": 0, "F": 1}).fillna(2))
    df = df.drop_duplicates(["station", "date"], keep="first")
    rows = []
    for p, ids in smap.items():
        sub = df[df.station.isin(ids)]
        if sub.empty:
            continue
        g = sub.groupby("date")
        agg = g[[f for f in fields if f in sub]].mean()
        agg["n_stations"] = g["erc"].count() if "erc" in sub and sub["erc"].notna().any() else g["station"].nunique()
        agg["source"] = g["type"].agg(lambda t: "obs" if (t == "O").all() else "fcst" if (t == "F").all() else "mixed")
        agg["psa"] = p
        rows.append(agg.reset_index())
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def bi_percentile(climo, psa, bi):
    c = (climo or {}).get(psa, {}).get("bi")
    if bi is None or pd.isna(bi) or not c:
        return None
    pts = sorted((float(k), v) for k, v in c.items() if v is not None)
    if bi < pts[0][1]:
        return round(pts[0][0] * bi / pts[0][1]) if pts[0][1] else 0
    for (p0, v0), (p1, v1) in zip(pts, pts[1:]):
        if bi < v1:
            return round(p0 + (p1 - p0) * (bi - v0) / (v1 - v0)) if v1 != v0 else round(p1)
    return 99


# How long each archive is kept. The forecast history (what was forecast, what was issued, what happened)
# is small and kept 3 years for the History & skill page; bulky model and network files are kept shorter.
ARCHIVE_DAYS = {"outlook": 1100, "official": 1100, "obs": 1100, "nfdrs": 1100, "fires": 1100,
                "wxobs": 400, "qc": 400, "models": 150}


def _write_daily(kind, df, key_col, keep_days=None):
    """Archive rows as one small CSV per date: data/verify/<kind>/<date>.csv (keeps the repo from growing fast)."""
    keep_days = keep_days or ARCHIVE_DAYS.get(kind, 120)
    if df is None or df.empty:
        return
    d = os.path.join(VERIFY_DIR, kind)
    os.makedirs(d, exist_ok=True)
    for k, part in df.groupby(key_col):
        part.to_csv(os.path.join(d, f"{k}.csv"), index=False)
    cut = (datetime.now(timezone.utc) - timedelta(days=keep_days)).date().isoformat()
    for f in os.listdir(d):
        if f[:10] < cut:
            os.remove(os.path.join(d, f))


def _read_daily(kind, days=60):
    d = os.path.join(VERIFY_DIR, kind)
    if not os.path.isdir(d):
        return pd.DataFrame()
    cut = (datetime.now(timezone.utc) - timedelta(days=days)).date().isoformat()
    parts = [pd.read_csv(os.path.join(d, f), dtype={"station": str}) for f in sorted(os.listdir(d))
             if f.endswith(".csv") and f[:10] >= cut and os.path.getsize(os.path.join(d, f)) > 0]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def _run_tag(now=None):
    """Issue date (MST) and am/pm tag for this run."""
    loc = (now or datetime.now(timezone.utc)).astimezone(MST)
    return loc.date().isoformat(), ("am" if loc.hour < 12 else "pm")


# ------------------------------------------------------------------ observation quality control
# Values that fail are removed from PSA averages, the verification and the dry lightning trends.
# They stay visible (struck through) on the page with the reason, and are listed in docs/qc.json.
QC_DEFAULTS = {
    # gross limits for a Southwest RAWS daily summary
    "qc_limits": {"tmax": [-20, 122], "tmin": [-40, 100], "minrh": [1, 100], "maxrh": [3, 100], "td": [-45, 80],
                  "wind": [0, 70], "gust": [0, 100], "precip": [0, 6]},
    # how far a station may sit from the median of nearby stations the same day
    "qc_buddy_km": 160, "qc_buddy_min": 2, "qc_buddy_max": 8,   # up to the 8 closest stations
    "qc_lapse_f_per_1000ft": 3.5,             # temperatures compared at the same elevation
    "qc_buddy_diff": {"tmax": 18, "minrh": 30, "td": 25, "wind": 22, "gust": 35},
    # without enough neighbors: how far it may jump from its own recent days
    "qc_self_diff": {"tmax": 22, "minrh": 40, "td": 30, "wind": 28, "gust": 45},
    "qc_stuck_days": 6,                       # same temp/RH/dewpoint reading this many days in a row = stuck sensor
    "qc_stuck_wind_days": 7,                  # wind and gust are whole numbers and repeat more often; 0 mph for 5 days also counts
    "qc_gust_hard": 90,                       # gusts this high need a neighbor at 60+ to be kept
    "qc_gust_ratio": 3.0, "qc_gust_spike": 50,  # gust over 3 x sustained + 20 and 50+ mph = spike (debris, bird)
    "qc_rain_alone_in": 2.0,                  # a lone 2"+ day with every neighbor dry
    "qc_fuel_jump": {"erc": 15, "bi": 30},    # day-to-day jump beyond what the neighbors did
    # verification: an observation this far outside every model, with no neighbor backing it, is not scored
    "qc_model_margin": {"tmax": 18, "minrh": 35, "td": 25, "wind": 25, "gust": 40},
}
QC_VARS = ("tmax", "minrh", "td", "wind", "gust", "precip")
QC_NAME = {"tmax": "max temp", "tmin": "min temp", "minrh": "min RH", "maxrh": "max RH", "td": "dewpoint",
           "wind": "wind", "gust": "gust", "precip": "rain", "erc": "ERC", "bi": "BI"}


def _qc_cfg(cfg):
    c = {k: (dict(v) if isinstance(v, dict) else v) for k, v in QC_DEFAULTS.items()}
    for k, v in (cfg or {}).items():
        if k.startswith("qc_"):
            c[k] = {**c.get(k, {}), **v} if isinstance(v, dict) and isinstance(c.get(k), dict) else v
    return c


def _km(a, b):
    la1, lo1, la2, lo2 = map(np.radians, (a[0], a[1], b[0], b[1]))
    h = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2
    return 6371 * 2 * np.arcsin(np.sqrt(h))


def qc_observations(st, st_full, cfg, overrides=None, extra=None, extra_meta=None):
    """Check observed station-days (type O) and blank out values that fail.
    extra / extra_meta: more observations (RAWS, ASOS/AWOS) used only as neighbors.
    Returns (cleaned frame, list of flags, {(row, var): (raw value, reason, kept)})."""
    c = _qc_cfg(cfg)
    st = st.copy()
    meta = {}
    for p, lst in list(st_full.items()) + list((extra_meta or {}).items()):
        for x in lst:
            m = meta.setdefault(str(x["id"]), {"name": x.get("name"), "psas": [], "ll": (x.get("lat"), x.get("lon")),
                                               "elev": x.get("elev"), "net": x.get("net", "RAWS")})
            if p not in m["psas"]:
                m["psas"].append(p)
    targets = set(st.station.astype(str))
    n0 = len(st)
    if extra is not None and not extra.empty:
        ex = extra[~extra.station.astype(str).isin(targets)].copy()
        ex["type"] = "O"
        st = pd.concat([st, ex[[k for k in ex.columns if k in st.columns or k in QC_VARS]]], ignore_index=True)
    obs = st.type == "O"
    # neighbors: the closest stations within qc_buddy_km (or the same PSA when coordinates are missing)
    nb = {}
    for sid in set(st.station.astype(str)):
        m = meta.get(sid)
        if m is None:
            nb[sid] = set()
            continue
        cand = []
        for o, mo in meta.items():
            if o == sid:
                continue
            if None not in m["ll"] and None not in mo["ll"]:
                dk = _km(m["ll"], mo["ll"])
                if dk <= c["qc_buddy_km"]:
                    cand.append((dk, o))
            elif set(m["psas"]) & set(mo["psas"]):
                cand.append((c["qc_buddy_km"], o))
        nb[sid] = {o for _, o in sorted(cand)[:c["qc_buddy_max"]]}
    ov = {}
    if overrides is not None and not overrides.empty:
        for r in overrides.itertuples():
            ov[(str(r.station), str(r.date), str(r.var))] = str(r.action).strip().lower()
    flags, bad = [], {}

    def flag(i, var, why, extra=None):
        row = st.loc[i]
        if i >= n0:
            return
        key = (str(row.station), str(row.date), var)
        act = ov.get(key)
        keep = act == "keep"
        if act == "reject":
            why = why or "rejected in data/qc_overrides.csv"
        if (i, var) in bad:
            return
        bad[(i, var)] = why
        flags.append({"station": str(row.station), "name": meta.get(str(row.station), {}).get("name"),
                      "psa": ",".join(meta.get(str(row.station), {}).get("psas", [])), "date": str(row.date), "var": var,
                      "value": None if pd.isna(row[var]) else round(float(row[var]), 2), "reason": why, "kept": keep,
                      **(extra or {})})

    O = st[obs]
    piv = {v: O.pivot_table(index="date", columns="station", values=v, aggfunc="first") for v in QC_VARS + ("wind",) if v in O}
    # 1. limits and internal consistency
    for i, r in O.iterrows():
        for v, (lo, hi) in c["qc_limits"].items():
            if v in r and pd.notna(r[v]) and not (lo <= r[v] <= hi):
                flag(i, v, f"outside the possible range ({lo} to {hi})")
        if pd.notna(r.get("gust")) and pd.notna(r.get("wind")):
            if r.gust + 0.5 < r.wind:
                flag(i, "gust", f"gust below the sustained wind ({r.wind:.0f} mph)")
            elif r.gust >= c["qc_gust_spike"] and r.gust > c["qc_gust_ratio"] * r.wind + 20:
                flag(i, "gust", f"gust spike far above the sustained wind ({r.wind:.0f} mph), like debris or a bird on the sensor")
        if pd.notna(r.get("td")) and pd.notna(r.get("tmax")) and r.td > r.tmax + 1:
            flag(i, "td", f"dewpoint above the max temperature ({r.tmax:.0f})")
        if pd.notna(r.get("minrh")) and pd.notna(r.get("maxrh")) and r.minrh > r.maxrh + 0.5:
            flag(i, "minrh", "min RH above max RH")
    # 2. neighbors, own history, stuck sensors
    for v in QC_VARS:
        if v not in piv:
            continue
        P = piv[v]
        for sid in P.columns:
            ser = P[sid]
            buddies = [b for b in nb.get(sid, ()) if b in P.columns]
            for d, x in ser.items():
                if pd.isna(x):
                    continue
                idx = O.index[(O.station == sid) & (O.date == d)]
                if not len(idx):
                    continue
                i = idx[0]
                if str(sid) not in targets:
                    continue
                bv = P.loc[d, buddies].dropna() if buddies else pd.Series(dtype=float)
                if v == "tmax" and len(bv):
                    e0 = (meta.get(str(sid)) or {}).get("elev")
                    lap = c["qc_lapse_f_per_1000ft"] / 1000
                    bv = pd.Series({b: val - lap * (float(e0) - float(meta[str(b)]["elev"]))
                                    if e0 is not None and meta.get(str(b), {}).get("elev") is not None else val
                                    for b, val in bv.items()})
                badset = {(O.loc[k[0], "station"], O.loc[k[0], "date"]) for k in bad if k[1] == v}
                bv = bv[[(b, d) not in badset for b in bv.index]] if len(bv) else bv
                if v == "precip":
                    if x >= c["qc_rain_alone_in"] and len(bv) >= c["qc_buddy_min"] and bv.max() < 0.05:
                        flag(i, v, f'{x:.2f}" with every nearby station dry', {"neighbors": 0.0})
                    continue
                if v == "gust" and x >= c["qc_gust_hard"] and not (len(bv) and bv.max() >= 60):
                    flag(i, v, f"{x:.0f} mph with no nearby station above 60", {"neighbors": None if not len(bv) else round(float(bv.median()), 1)})
                    continue
                if len(bv) >= c["qc_buddy_min"]:
                    med = float(bv.median())
                    mad = float((bv - med).abs().median()) if len(bv) >= 3 else 0.0
                    lim = max(c["qc_buddy_diff"][v], 3 * 1.4826 * mad)
                    if abs(x - med) > lim:
                        flag(i, v, f"{x:.0f} vs {med:.0f} at {len(bv)} nearby stations", {"neighbors": round(med, 1)})
                else:
                    prev = ser[ser.index < d].dropna().tail(7)
                    if len(prev) >= 3 and abs(x - prev.median()) > c["qc_self_diff"][v]:
                        flag(i, v, f"{x:.0f} vs {prev.median():.0f} over its own last {len(prev)} days (no close neighbors to check)",
                             {"neighbors": None, "nb": 0})
            # stuck sensor: identical readings day after day (calm or dry spells move at least a little)
            vals = ser.dropna()
            if v in ("tmax", "minrh", "td", "wind", "gust") and len(vals) >= c["qc_stuck_days"]:
                grp = (vals != vals.shift()).cumsum()
                for _, run in vals.groupby(grp):
                    x0 = run.iloc[0]
                    n = c["qc_stuck_wind_days"] if v in ("wind", "gust") and x0 != 0 else c["qc_stuck_days"]
                    if len(run) >= n:
                        # only when nearby stations moved during that stretch (a steady pattern can repeat honestly)
                        bud = [b for b in nb.get(sid, ()) if b in P.columns]
                        if bud:
                            med = P.loc[run.index, bud].median(axis=1).dropna()
                            if len(med) >= 2 and med.max() - med.min() < 3:
                                continue
                        for dd in run.index:
                            ii = O.index[(O.station == sid) & (O.date == dd)]
                            if len(ii):
                                flag(ii[0], v, f"same reading ({x0:g}) {len(run)} days in a row - sensor may be stuck")
    # 3. fuels: a one-station jump in ERC/BI that the neighbors did not have
    for v, lim in c["qc_fuel_jump"].items():
        if v not in O:
            continue
        P = O.pivot_table(index="date", columns="station", values=v, aggfunc="first").sort_index()
        ch = P.diff()
        for sid in P.columns:
            buddies = [b for b in nb.get(sid, ()) if b in P.columns]
            for d, x in ch[sid].dropna().items():
                bch = ch.loc[d, buddies].dropna() if buddies else pd.Series(dtype=float)
                ref = float(bch.median()) if len(bch) >= 1 else 0.0
                if abs(x - ref) > lim:
                    idx = O.index[(O.station == sid) & (O.date == d)]
                    if len(idx):
                        flag(idx[0], v, f"jumped {x:+.0f} in a day while nearby stations changed {ref:+.0f}")
    # forecaster rejects from data/qc_overrides.csv
    for (sid, d, v), act in ov.items():
        if act == "reject" and v in st:
            ii = O.index[(O.station.astype(str) == sid) & (O.date.astype(str) == d)]
            if len(ii):
                flag(ii[0], v, "rejected in data/qc_overrides.csv")
    # fuels depend on the weather: a bad wind reading also spoils that day's BI/SC; bad temp/RH spoils ERC
    for (i, v), why in list(bad.items()):
        if v == "wind" and not any(f["kept"] for f in flags if f["var"] == v and f["station"] == str(st.loc[i, "station"])
                                             and f["date"] == str(st.loc[i, "date"])):
            for fv in ("bi", "sc"):
                if fv in st and pd.notna(st.loc[i, fv]) and (i, fv) not in bad:
                    bad[(i, fv)] = f"uses the suspect {QC_NAME[v]} reading"
    st = st.iloc[:n0].copy()
    # nearest neighbor count for the verification's model check
    st["qc_nb"] = [len([b for b in nb.get(str(sid), ())]) for sid in st.station]
    raw = {}
    for (i, v), why in bad.items():
        kept = any(f["kept"] for f in flags if f["var"] == v and f["station"] == str(st.loc[i, "station"])
                   and f["date"] == str(st.loc[i, "date"]))
        raw[(i, v)] = (st.loc[i, v], why, kept)
        if not kept:
            st.loc[i, v] = np.nan
    return st, flags, raw


def write_qc(flags, today, out="docs/qc.json"):
    """Save this run's flags, keep a history, and point out stations that keep failing (likely needing maintenance)."""
    if os.path.exists("docs/obs_qc.json"):          # flags from the wider RAWS + ASOS/AWOS network
        have = {(f["station"], f["date"], f["var"]) for f in flags}
        flags = flags + [f for f in json.load(open("docs/obs_qc.json")) if (f["station"], f["date"], f["var"]) not in have]
    df = pd.DataFrame(flags)
    if not df.empty:
        df["checked"] = today.isoformat()
        _write_daily("qc", df.assign(date=df.date.astype(str)), "date")
    hist = _read_daily("qc", 30)
    repeat = []
    if not hist.empty:
        h = hist.drop_duplicates(["station", "date", "var"])
        for (sid, v), g in h.groupby(["station", "var"]):
            if len(g) >= 3:
                repeat.append({"station": str(sid), "name": g.name.iloc[0] if "name" in g else None, "var": v,
                               "days": int(len(g)), "last": str(g.date.max()), "psa": g.psa.iloc[0] if "psa" in g else None})
    repeat.sort(key=lambda r: -r["days"])
    js = {"checked": today.isoformat(), "flags": sorted(flags, key=lambda f: (f["date"], f["station"]), reverse=True),
          "repeat": repeat, "n": len(flags), "rules": "range, neighbors, own history, stuck sensor, gust spike, lone rain, fuel jumps"}
    json.dump(js, open(out, "w"), indent=1, default=str)
    print(f"QC: {len(flags)} suspect values" + (f"; {len(repeat)} station/sensor(s) failing repeatedly" if repeat else ""))


def merge_obs_forecast(st, fuel_cols):
    """One row per station-day. Observed values win, but a day whose fuels have not been observed yet
    (today, before FEMS computes the 1300 observation) keeps the NFDRS forecast fuels and is marked "F",
    so a partial morning weather report can't blank out today's ERC and BI."""
    key = ["station", "date"]
    o = st[st.type == "O"].drop_duplicates(key).set_index(key)
    f = st[st.type == "F"].drop_duplicates(key).set_index(key)
    rest = st[~st.type.isin(["O", "F"])].drop_duplicates(key).set_index(key)
    fuel = [c for c in fuel_cols if c in o.columns]
    fuel_obs = o[fuel].notna().any(axis=1) if fuel else pd.Series(True, index=o.index)
    done = fuel_obs[fuel_obs].index.union(o.index.difference(f.index))   # observed fuels, or no forecast to use
    pending = o.index.difference(done)                                        # e.g. today before the 1300 observation
    out = o.loc[done].combine_first(f).combine_first(rest)
    out.loc[pending] = f.loc[pending].combine_first(o.loc[pending]).reindex(columns=out.columns)
    out["type"] = "F"
    out.loc[done, "type"] = "O"
    return out.reset_index()


def cmd_fems(a):
    st_full = load_station_map(a, full=True)
    smap = {p: [x["id"] for x in v] for p, v in st_full.items()}
    ids = sorted({s for v in smap.values() for s in v})
    if not ids:
        sys.exit("No FEMS stations. Fill in config/stations.json.")
    cfg = json.load(open(a.config))
    today = datetime.now(timezone.utc).astimezone(MST).date()
    start, end = today - timedelta(days=a.past_days), today + timedelta(days=7)
    print(f"FEMS: {len(ids)} stations, {start} to {end}", flush=True)

    nf = fems_download(ids, start, end, "all", a.fuel_model)
    if nf.empty:
        sys.exit("FEMS returned no NFDRS rows.")
    parts = [w for w in (fems_wx(ids, start, today, "observation"), fems_wx(ids, today, end, "forecast")) if not w.empty]
    wx = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    print(f"FEMS weather rows: {len(wx)}", flush=True)
    # one row per station-date-type with fuels + weather
    st = nf.merge(wx, on=["station", "date", "type"], how="outer") if not wx.empty else nf.copy()
    for k in ("tmax", "tmin", "minrh", "maxrh", "td", "precip", "wind", "gust"):
        if k not in st:
            st[k] = np.nan
    st = merge_obs_forecast(st, [c for c in nf.columns if c not in ("station", "date", "type")])
    qov = pd.read_csv(a.qc_overrides, dtype=str) if os.path.exists(a.qc_overrides) and os.path.getsize(a.qc_overrides) > 30 else None
    ex, exm = None, None
    if os.path.exists("docs/obs_network.csv") and os.path.exists("docs/obs_stations.json"):
        ex = pd.read_csv("docs/obs_network.csv", dtype={"station": str})
        ex["date"] = pd.to_datetime(ex["date"]).dt.date
        exm = {}
        for x in json.load(open("docs/obs_stations.json")).get("stations", []):
            exm.setdefault(x["psa"], []).append(x)
        print(f"Data checks compare each SIG station with {ex.station.nunique()} RAWS and ASOS/AWOS neighbors")
    st, qflags, qraw = qc_observations(st, st_full, cfg, qov, ex, exm)
    st["vpd"] = vpd_kpa(st["tmax"], st["minrh"])
    write_qc(qflags, today)

    fields = FEMS_FIELDS + ["vpd"]
    daily = psa_daily(st, smap, fields).sort_values(["psa", "date"])
    # observed weather averages (station means) for verification and the panel
    obs = st[st.type == "O"]
    ow = psa_daily(obs, smap, ["tmax", "minrh", "td", "precip", "wind", "gust"])
    if not ow.empty:
        ow = ow.rename(columns={k: "obs_" + k for k in ("tmax", "minrh", "td", "precip", "wind", "gust")})
        daily = daily.merge(ow.drop(columns=["n_stations", "source"]), on=["psa", "date"], how="left")
    n = int(cfg.get("erc_smoothing_days", 1))
    if n > 1:
        daily["erc_raw"] = daily["erc"]
        daily["erc"] = daily.groupby("psa")["erc"].transform(lambda s: s.rolling(n, min_periods=1).mean())
    climo = json.load(open(a.climo)) if os.path.exists(a.climo) else {}
    daily["bi_pct"] = [bi_pct_cfg(cfg, p, b) if cfg["psas"].get(p, {}).get("bi") else bi_percentile(climo, p, b)
                       for p, b in zip(daily.psa, daily.bi)]
    daily["erc_pct"] = [erc_pct(cfg, p, e) for p, e in zip(daily.psa, daily.erc)]
    daily.round(2).to_csv(a.out, index=False)
    print(f"Wrote {a.out}: {len(daily)} PSA-days")

    # every station's daily values, for the click-through tables on the map page
    dates = [(start + timedelta(days=i)).isoformat() for i in range((end - start).days + 1)]
    keys = fields + ["tmax", "minrh", "td", "precip", "wind", "gust"]
    keys = list(dict.fromkeys(keys))
    sd = {"dates": dates, "today": today.isoformat(), "psas": {}}
    for p, lst in st_full.items():
        rows = []
        for x in lst:
            sub = st[st.station == x["id"]]
            sub = sub.set_index(sub["date"].astype(str))
            r = {"id": x["id"], "name": x.get("name"), "type": [sub["type"].get(d) if d in sub.index else None for d in dates]}
            for k in keys:
                r[k] = [None if d not in sub.index or pd.isna(sub[k].get(d)) else round(float(sub[k].get(d)), 2) for d in dates]
            qc = {}
            for (i, v), (val, why, kept) in qraw.items():
                if str(st.loc[i, "station"]) == x["id"] and str(st.loc[i, "date"]) in dates:
                    qc.setdefault(v, {})[dates.index(str(st.loc[i, "date"]))] = [None if pd.isna(val) else round(float(val), 2), why, kept]
            if qc:
                r["qc"] = qc
            rows.append(r)
        sd["psas"][p] = rows
    json.dump(sd, open(a.stations_daily, "w"), separators=(",", ":"))
    print(f"Wrote {a.stations_daily}")

    # verification archives
    o = st[st.type == "O"].copy()
    o["psa"] = o.station.map({s: p for p, v in smap.items() for s in v})
    o["date"] = o["date"].astype(str)
    _write_daily("obs", o[["date", "station", "psa", "qc_nb"] + [k for k in keys if k in o]].round(2), "date")
    f = daily[daily.source == "fcst"].copy()
    if not f.empty:
        f["issued"] = today.isoformat()
        f["date"] = f["date"].astype(str)
        f["lead"] = [(datetime.fromisoformat(d).date() - today).days for d in f["date"]]
        _write_daily("nfdrs", f[["issued", "date", "lead", "psa", "erc", "bi", "vpd"]].round(2), "issued")


def fems_tmax(station_ids, start, end):
    """PSA-average daily max temperature (F) from FEMS daily weather summaries."""
    import io
    series = []
    for sid in station_ids:
        q = urllib.parse.urlencode({"dataset": "observation", "startDate": start.isoformat(), "endDate": end.isoformat(),
                                    "dataFormat": "csv", "stationIds": sid})
        txt = None
        for path in ("download-wx-daily-summary/", "download-wx-dailysummary/"):
            try:
                txt = _http(f"{FEMS_DL}{path}?{q}", timeout=300)
                if txt and "," in txt[:200]:
                    break
            except Exception:
                txt = None
        if not txt:
            continue
        raw = pd.read_csv(io.StringIO(txt))
        norm = {re.sub(r"[^a-z0-9]", "", c.lower()): c for c in raw.columns}
        tcol = next((norm[k] for k in norm if "max" in k and ("temp" in k or "tmp" in k)), None)
        dcol = next((norm[k] for k in norm if k in ("observationtime", "date", "summarydate", "obsdate")), raw.columns[1])
        if tcol is None:
            continue
        s = pd.Series(pd.to_numeric(raw[tcol], errors="coerce").values, index=pd.to_datetime(raw[dcol]).dt.date)
        series.append(s[(s > -40) & (s < 130)])
    if not series:
        raise RuntimeError("no temperature data")
    return pd.concat(series, axis=1).mean(axis=1).dropna()


def doy_normals(daily, window=15):
    """Average value for each calendar day (1-366), smoothed with a centered 15-day window, for every FEMS field."""
    d = daily.copy()
    d["doy"] = pd.to_datetime(d["date"]).dt.dayofyear
    out = {}
    for f in FEMS_FIELDS + ["vpd", "tmax", "minrh", "td"]:
        if f not in d or d[f].notna().sum() < 300:
            continue
        m = d.groupby("doy")[f].mean().reindex(range(1, 367))
        m = m.interpolate(limit_direction="both")
        wrap = pd.concat([m.iloc[-window:], m, m.iloc[:window]])          # wrap Dec/Jan
        sm = wrap.rolling(window, center=True, min_periods=1).mean().iloc[window:-window]
        out[f] = [round(float(v), 2 if f in ("gsi", "vpd") else 1) for v in sm.values]
    return out


def cmd_fems_climo(a):
    """Build BI and ERC percentile breakpoints for each PSA from FEMS history (run once a year)."""
    smap = load_station_map(a)
    start, end = datetime(a.start_year, 1, 1).date(), datetime(a.end_year, 12, 31).date()
    months = set(range(a.start_month, a.end_month + 1))
    pcts = [50, 60, 70, 75, 80, 85, 90, 95, 97]
    out = {"_note": f"FEMS fuel model {a.fuel_model}, {a.start_year}-{a.end_year}, months {a.start_month}-{a.end_month}, "
                    "PSA mean of station daily values.", "percentiles": pcts}
    for p, ids in smap.items():
        if not ids:
            continue
        print(f"{p}: {len(ids)} stations", flush=True)
        df = fems_download(ids, start, end, "observation", a.fuel_model)
        if df.empty:
            continue
        try:
            wx = fems_wx(ids, start, end, "observation", chunk=1)
        except Exception as e:
            print(f"  {p} weather history skipped: {e}")
            wx = pd.DataFrame()
        if not wx.empty:
            df = df.merge(wx, on=["station", "date", "type"], how="left")
            df["vpd"] = vpd_kpa(df["tmax"], df["minrh"])
        daily = psa_daily(df, {p: ids}, FEMS_FIELDS + ["vpd", "tmax", "minrh", "td"])
        normals = doy_normals(daily)
        daily = daily[pd.to_datetime(daily.date).dt.month.isin(months)]
        out[p] = {k: {str(q): round(float(np.nanpercentile(daily[k].dropna(), q)), 1) for q in pcts}
                  for k in ("bi", "erc") if daily[k].notna().sum() > 30}
        out[p]["days"] = int(len(daily))
        out[p]["normals"] = normals
        try:
            t = daily.set_index("date")["tmax"].dropna() if "tmax" in daily and daily["tmax"].notna().sum() > 300 \
                else fems_tmax(ids, start, end)
            t = t[pd.to_datetime(pd.Series(t.index)).dt.month.isin([5, 6, 7]).values]   # peak fire season May-Jul
            if len(t) > 60:
                out[p]["tmax"] = {"peak_normal": round(float(t.mean()), 1),
                                  "hot_day": round(float(np.percentile(t, 75)), 1),
                                  "much_above": round(float(np.percentile(t, 95)), 1)}
        except Exception as e:
            print(f"  {p} temperatures skipped: {e}")
    out["created"] = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    out["psa_hash"] = _station_cfg_hash(a)
    json.dump(out, open(a.out, "w"), separators=(",", ":"))
    print(f"Wrote {a.out}")


# ------------------------------------------------------------------ fires on the ground (NIFC WFIGS)
WFIGS = ["https://services3.arcgis.com/T4QMspbfLg3qTGWY/arcgis/rest/services/WFIGS_Incident_Locations_Current/FeatureServer/0/query",
         "https://services3.arcgis.com/T4QMspbfLg3qTGWY/arcgis/rest/services/Current_WildlandFire_Locations/FeatureServer/0/query"]


def _first(props, *names):
    low = {k.lower(): v for k, v in props.items()}
    for n in names:
        if low.get(n.lower()) not in (None, ""):
            return low[n.lower()]
    return None


def cmd_fires(a):
    """Active wildfires in each PSA from the NIFC WFIGS current incident service -> docs/fires.json."""
    import shapely
    cfg = json.load(open(a.config))
    min_ac = float(cfg.get("fires_min_acres", 100))
    lon0, lon1, lat0, lat1 = SW_BBOX
    q = urllib.parse.urlencode({"where": "1=1", "outFields": "*", "outSR": 4326, "f": "geojson",
                                "geometry": f"{lon0},{lat0},{lon1},{lat1}", "geometryType": "esriGeometryEnvelope",
                                "inSR": 4326, "spatialRel": "esriSpatialRelIntersects", "resultRecordCount": 2000})
    gj = None
    for url in WFIGS:
        try:
            gj = json.loads(_http(f"{url}?{q}"))
            if "features" in gj:
                break
        except Exception as e:
            print(f"  {url.split('/services/')[1].split('/')[0]}: {e}")
    if not gj or "features" not in gj:
        sys.exit("Could not reach the WFIGS incident service.")
    psas = load_psas(a.psa)
    sig = {}
    if os.path.exists(a.stations):
        sc = json.load(open(a.stations))
        sig = {p: (sc.get(p) or {}).get("sig_acres") for p in SW_PSAS if isinstance(sc.get(p), dict)}
    floor = min([min_ac] + [v for v in sig.values() if v])
    fires = []
    for f in gj["features"]:
        pr, geo = f.get("properties") or {}, f.get("geometry")
        if not geo:
            continue
        cat = str(_first(pr, "IncidentTypeCategory") or "WF").upper()
        if cat not in ("WF", "WILDFIRE"):
            continue
        if _first(pr, "FireOutDateTime", "FireOutDate"):
            continue
        acres = _first(pr, "IncidentSize", "DailyAcres", "CalculatedAcres", "DiscoveryAcres")
        acres = float(acres) if acres is not None else 0.0
        cont = _first(pr, "PercentContained")
        cont = float(cont) if cont is not None else None
        if acres < floor or (cont is not None and cont >= 100):
            continue
        x, y = geo["coordinates"][:2]
        psa = next((p for p, g in psas.items() if shapely.contains_xy(g, x, y)), None)
        if not psa:
            continue
        disc = _first(pr, "FireDiscoveryDateTime", "DiscoveryDate", "CreatedOnDateTime_dt")
        try:
            disc = (datetime.fromtimestamp(float(disc) / 1000, timezone.utc) if isinstance(disc, (int, float))
                    else datetime.fromisoformat(str(disc).replace("Z", "+00:00"))).astimezone(MST).date().isoformat()
        except (TypeError, ValueError):
            disc = None
        pers = _first(pr, "TotalIncidentPersonnel", "IncidentPersonnel", "Personnel")
        cx = _first(pr, "IncidentComplexityLevel", "ComplexityLevel", "IncidentManagementOrganization")
        fires.append({"name": str(_first(pr, "IncidentName") or "Unnamed").title(), "psa": psa, "acres": round(acres),
                      "contained": None if cont is None else round(cont), "lat": round(y, 4), "lon": round(x, 4),
                      "discovered": disc, "sig": bool(sig.get(psa) and acres >= sig[psa]),
                      "personnel": int(float(pers)) if pers not in (None, "") and str(pers).replace(".", "").isdigit() else None,
                      "complexity": None if cx in (None, "") else str(cx),
                      "id": str(_first(pr, "UniqueFireIdentifier", "IrwinID", "GlobalID") or f"{x:.3f},{y:.3f}")})
    today, _ = _run_tag()
    fires = fire_activity(fires, today, sig, cfg)
    if fires:
        fa = pd.DataFrame(fires)
        fa["date"] = today
        _write_daily("fires", fa[["date", "id", "name", "psa", "acres", "discovered", "sig", "contained", "personnel",
                                  "complexity"]], "date")
    act, gacc, trend = fire_summary(fires, today, sig, cfg)
    keep = [f for f in fires if f["acres"] >= min_ac or f["sig"]]
    counts = {p: sum(1 for f in keep if f["psa"] == p and f["acres"] >= min_ac) for p in SW_PSAS}
    json.dump({"created": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%MZ"), "min_acres": min_ac,
               "counts": counts, "fires": keep, "psa_activity": act, "gacc": gacc, "trend": trend},
              open(a.out, "w"), indent=1)
    print(f"Wrote {a.out}: {len(keep)} active fires; GACC demand {gacc['demand']} ({gacc['trend']})")


FIRE_DEFAULTS = {"fires_growth_acres": 1000, "fires_growth_pct": 20, "fires_big_personnel": 300,
                 "fires_big_growth_acres": 5000, "fires_raise_level": 2}
DEMAND = ["none", "low", "moderate", "high"]


def fire_activity(fires, today, sig, cfg):
    """Add 24-hour growth and 'new significant' flags by comparing with the last saved snapshot."""
    c = {**FIRE_DEFAULTS, **{k: v for k, v in cfg.items() if k.startswith("fires_")}}
    d = os.path.join(VERIFY_DIR, "fires")
    prev = {}
    if os.path.isdir(d):
        older = sorted(f for f in os.listdir(d) if f.endswith(".csv") and f[:10] < today)
        if older:
            pdf = pd.read_csv(os.path.join(d, older[-1]), dtype={"id": str})
            prev = {r.id: r for r in pdf.itertuples()}
    for f in fires:
        p = prev.get(f["id"])
        f["acres_24h"] = None if p is None else round(f["acres"] - float(p.acres))
        was_sig = p is not None and str(p.sig).lower() == "true"
        f["new_sig"] = bool(f["sig"] and not was_sig)
        g = f["acres_24h"]
        f["growing"] = bool(f["sig"] and g is not None and (g >= c["fires_growth_acres"] or
                            (p is not None and float(p.acres) > 0 and g / float(p.acres) * 100 >= c["fires_growth_pct"])))
        f["days"] = (datetime.fromisoformat(today) - datetime.fromisoformat(f["discovered"])).days if f.get("discovered") else None
    return fires


def fire_summary(fires, today, sig, cfg):
    """Resource-demand level per PSA (none/low/moderate/high), a GACC roll-up, and a 14-day trend from the archive."""
    c = {**FIRE_DEFAULTS, **{k: v for k, v in cfg.items() if k.startswith("fires_")}}
    act = {}
    for p in SW_PSAS:
        fs = [f for f in fires if f["psa"] == p and f["sig"]]
        grow = [f for f in fs if f["growing"] or f["new_sig"]]
        g24 = sum(f["acres_24h"] or 0 for f in fs)
        big = any((f.get("personnel") or 0) >= c["fires_big_personnel"] or
                  str(f.get("complexity") or "").strip().upper()[:6] in ("TYPE 1", "TYPE 2", "COMPLE") for f in fs)
        lvl = 0
        if fs:
            lvl = 1
        if grow or len(fs) >= 2:
            lvl = 2
        if len(grow) >= 2 or big or g24 >= c["fires_big_growth_acres"]:
            lvl = 3
        act[p] = {"sig_fires": len(fs), "growing": len(grow), "acres": sum(f["acres"] for f in fs), "acres_24h": g24,
                  "personnel": sum(f.get("personnel") or 0 for f in fs), "demand": lvl, "sig_acres": sig.get(p)}
    # trend: significant fires, acres and personnel per day over the last 14 days of snapshots
    trend = []
    hist = _read_daily("fires", 15)
    if not hist.empty:
        hist = hist[hist.sig.astype(str).str.lower() == "true"]
        for dte, g in hist.groupby("date"):
            trend.append({"date": dte, "sig_fires": int(g.id.nunique()), "acres": int(g.acres.sum()),
                          "personnel": int(pd.to_numeric(g.get("personnel"), errors="coerce").fillna(0).sum())})
    sf = [f for f in fires if f["sig"]]
    now = {"date": today, "sig_fires": len(sf), "acres": int(sum(f["acres"] for f in sf)),
           "personnel": int(sum(f.get("personnel") or 0 for f in sf))}
    trend = [t for t in trend if t["date"] != today] + [now]
    tr = "steady"
    if len(trend) >= 4:
        b = trend[-4]
        up = (now["sig_fires"] > b["sig_fires"]) + (now["personnel"] > b["personnel"] * 1.2) + (now["acres"] > b["acres"] * 1.2)
        dn = (now["sig_fires"] < b["sig_fires"]) + (now["personnel"] < b["personnel"] * 0.8)
        tr = "rising" if up >= 2 else "falling" if dn >= 1 and up == 0 else "steady"
    lv = [x["demand"] for x in act.values()]
    gl = 3 if lv.count(3) >= 1 or lv.count(2) >= 3 else 2 if lv.count(2) >= 1 or lv.count(1) >= 3 else 1 if any(lv) else 0
    gacc = {"demand": DEMAND[gl], "level": gl, "trend": tr, "sig_fires": len(sf),
            "new_sig_24h": sum(1 for f in sf if f["new_sig"]), "growing": sum(1 for f in sf if f["growing"]),
            "acres": now["acres"], "acres_24h": int(sum(f["acres_24h"] or 0 for f in sf)), "personnel": now["personnel"],
            "psas_moderate_plus": sum(1 for x in lv if x >= 2)}
    return act, gacc, trend[-14:]


# ------------------------------------------------------------------ discussion maps
MAP_FIELDS = {
    "rh": ("Minimum RH", "%", [0, 5, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 100],
           ["#5c0a0a", "#9e1b1b", "#d7301f", "#ef6548", "#fc8d59", "#fdbb84", "#fee8a0",
            "#d9f0a3", "#addd8e", "#78c679", "#41ab5d", "#2b8cbe"]),
    "gust": ("Peak wind gust", "mph", [0, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 80],
             ["#f7fbff", "#d6e9f5", "#a8d8b9", "#e6f598", "#fee08b", "#fdae61", "#f46d43",
              "#d73027", "#a50026", "#7a0177", "#49006a"]),
    "dlp": ("Dry lightning potential", "score", [1.5, 3, 5, 7.5], ["#fee08b", "#f46d43", "#a50026"]),
    "qpf": ("Precipitation", "in", [0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0],
            ["#d9f0d3", "#a6dba0", "#5aae61", "#1b7837", "#a6cee3", "#1f78b4", "#6a51a3",
             "#cb181d", "#fd8d3c", "#fed976"]),
}
OUTLOOK_COLORS = {"nodata": "#9aa0a3", "green": "#3f9a3f", "yellow": "#e8cf2c", "brown": "#8a5a2b",
                  "W": "#f08c1e", "B": "#f08c1e", "L": "#d22b25"}


def _draw_psas(ax, gj, fill=None, letters=None):
    from matplotlib.patches import Polygon as MPoly
    for f in gj["features"]:
        geom, pr = f["geometry"], f["properties"]
        polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        for poly in polys:
            ring = np.array(poly[0])
            if fill:
                ax.add_patch(MPoly(ring, closed=True, facecolor=fill.get(pr["psa"], "#9aa0a3"),
                                   edgecolor="none", alpha=0.92, zorder=1))
            for r in poly:
                r = np.array(r)
                ax.plot(r[:, 0], r[:, 1], color="#111111", lw=1.0, zorder=3)
        lab = pr["psa"] + (f"  {letters[pr['psa']]}" if letters and letters.get(pr["psa"]) else "")
        ax.text(pr["lx"], pr["ly"], lab, ha="center", va="center", fontsize=8.5, fontweight="bold", zorder=4,
                color="#111111", bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.9))


def _frame(gj):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    xs = [c[0] for f in gj["features"] for c in _ring_pts(f["geometry"])]
    ys = [c[1] for f in gj["features"] for c in _ring_pts(f["geometry"])]
    fig, ax = plt.subplots(figsize=(9, 6.2), dpi=100)
    ax.set_xlim(min(xs) - 0.3, max(xs) + 0.3)
    ax.set_ylim(min(ys) - 0.3, max(ys) + 0.3)
    ax.set_aspect(1 / np.cos(np.radians(34.2)))
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.11)
    return fig, ax, plt


def _ring_pts(geom):
    polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
    return [pt for poly in polys for pt in poly[0]]


def _titles(fig, left, right):
    fig.text(0.01, 0.965, left, fontsize=13, fontweight="bold", va="center", color="#111111")
    fig.text(0.99, 0.965, right, fontsize=9, ha="right", va="center", color="#444444")


def _upsample(lon, lat, arr, k=5):
    """Bilinear interpolation of a coarse regular lat/lon grid onto a k-times finer one, so a 0.25-degree
    model (GFS) draws as smooth bands like the 2.5 km NBM instead of blocks. NaNs stay NaN."""
    ny, nx = arr.shape
    yi, xi = np.linspace(0, ny - 1, (ny - 1) * k + 1), np.linspace(0, nx - 1, (nx - 1) * k + 1)
    def interp2(z):
        y0 = np.clip(np.floor(yi).astype(int), 0, ny - 2); x0 = np.clip(np.floor(xi).astype(int), 0, nx - 2)
        fy = (yi - y0)[:, None]; fx = (xi - x0)[None, :]
        z00, z01 = z[y0][:, x0], z[y0][:, x0 + 1]
        z10, z11 = z[y0 + 1][:, x0], z[y0 + 1][:, x0 + 1]
        return (z00 * (1 - fy) * (1 - fx) + z01 * (1 - fy) * fx + z10 * fy * (1 - fx) + z11 * fy * fx)
    return interp2(lon), interp2(lat), interp2(arr)


def _coarse(lat):
    d = np.abs(np.diff(lat, axis=0))
    return d.size > 0 and np.nanmedian(d) > 0.1


def cmd_maps(a):
    """Draw gridded maps (min RH, gusts, QPF) and static outlook maps with PSA outlines; add them to outlook.json."""
    from matplotlib.colors import BoundaryNorm, ListedColormap
    gj = json.load(open(a.psa))
    O = json.load(open(a.outlook))
    days = O["days"]
    os.makedirs(a.out_dir, exist_ok=True)
    rel = os.path.relpath(a.out_dir, os.path.dirname(a.outlook))
    manifest = {"fields": {}, "source": None}
    dlab = lambda d: f"{datetime.fromisoformat(d):%a %b %-d}"

    # static outlook maps
    paths = []
    for i, d in enumerate(days):
        fill = {p: OUTLOOK_COLORS[(c[i]["trigger"] or c[i]["category"])] for p, c in O["outlook"].items()}
        letters = {p: c[i]["trigger"] for p, c in O["outlook"].items() if c[i]["trigger"]}
        fig, ax, plt = _frame(gj)
        _draw_psas(ax, gj, fill=fill, letters=letters)
        _titles(fig, f"7-Day Significant Fire Potential  |  Day {i + 1}  {dlab(d)}", f"Issued {O['run']['created']}")
        from matplotlib.patches import Patch
        hand = [Patch(color=OUTLOOK_COLORS[k], label=l) for k, l in
                [("nodata", "No data"), ("green", "Little/no risk"), ("yellow", "Low"), ("brown", "Moderate"),
                 ("W", "W / B trigger"), ("L", "L trigger")]]
        fig.legend(handles=hand, loc="lower center", ncol=6, frameon=False, fontsize=9)
        fn = f"outlook_d{i + 1}.png"
        fig.savefig(os.path.join(a.out_dir, fn)); plt.close(fig)
        paths.append(f"{rel}/{fn}")
    manifest["fields"]["outlook"] = {"label": "PSA outlook", "days": paths}

    # gridded fields
    gfile = next((f for f in [os.path.join(a.partials, "NBM_grids.npz"), os.path.join(a.partials, "GFS_grids.npz")]
                  if os.path.exists(f)), None)
    if gfile:
        G = np.load(gfile, allow_pickle=False)
        model = os.path.basename(gfile).split("_")[0]
        manifest["source"] = f"{model} {str(G['init'])}"
        lat, lon = G["lat"].astype(float), G["lon"].astype(float)
        lon = np.where(lon > 180, lon - 360, lon)
        gdays = [str(x) for x in G["days"]]
        others = [np.load(x, allow_pickle=False) for x in
                  [os.path.join(a.partials, "GFS_grids.npz"), os.path.join(a.partials, "NBM_grids.npz")] if os.path.exists(x)]
        grids = {}
        for nm in ("NBM", "GFS"):
            fp = os.path.join(a.partials, f"{nm}_grids.npz")
            if os.path.exists(fp):
                grids[nm] = np.load(fp, allow_pickle=False)
        def day_arr(X, f, d):
            """This field for this day from one grid file, or None when the model has nothing there."""
            if f not in X.files:
                return None
            xd = [str(x) for x in X["days"]]
            if d not in xd:
                return None
            arr = X[f].astype(float)[xd.index(d)]
            return arr if np.isfinite(arr).any() and (f not in ("qpf", "dlp") or np.nanmax(arr) >= 0) else None
        for f, (label, unit, bins, colors) in MAP_FIELDS.items():
            # each day from the first model that has it: NBM first (finer), GFS for days NBM didn't reach
            order = [m for m in (("GFS", "NBM") if f == "dlp" else ("NBM", "GFS")) if m in grids]
            have = {m: [day_arr(grids[m], f, d) for d in days] for m in order}
            for m in order:
                print(f"  {f}: {m} has days {[i + 1 for i, x in enumerate(have[m]) if x is not None]}")
            if not any(x is not None for m in order for x in have[m]):
                continue
            cmap = ListedColormap(colors)
            if f in ("qpf", "dlp"):
                cmap.set_under((1, 1, 1, 0))
            norm = BoundaryNorm(bins, cmap.N, clip=f not in ("qpf", "dlp"))
            series, srcs = [], []
            for i, d in enumerate(days):
                m = next((m for m in order if have[m][i] is not None), None)
                series.append((i, None if m is None else have[m][i], m))
            if f == "qpf":
                # 7-day total from one model so the grids line up: the one covering the most days
                m = max(order, key=lambda m: sum(x is not None for x in have[m]))
                xs = [x for x in have[m] if x is not None]
                series.append(("total", np.nansum(np.stack(xs), axis=0), m))
            paths = []
            for i, arr, m in series:
                if arr is None or np.all(np.isnan(arr)):
                    paths.append(None); srcs.append(None)
                    continue
                X = grids[m]
                flat, flon = X["lat"].astype(float), X["lon"].astype(float)
                flon = np.where(flon > 180, flon - 360, flon)
                fig, ax, plt = _frame(gj)
                if _coarse(flat):
                    # coarse global model: smooth it and draw filled contours on the color breaks
                    ulon, ulat, uarr = _upsample(flon, flat, arr)
                    top = bins[-1]
                    mesh = ax.contourf(ulon, ulat, np.ma.masked_invalid(np.clip(uarr, None, top - 1e-6) if f != "qpf" else uarr),
                                       levels=bins, cmap=cmap, norm=norm, zorder=0,
                                       extend="max" if f == "qpf" else "neither", antialiased=True)
                else:
                    mesh = ax.pcolormesh(flon, flat, np.ma.masked_invalid(arr), cmap=cmap, norm=norm, shading="auto", zorder=0)
                _draw_psas(ax, gj)
                when = f"7-day total {dlab(days[0])} - {dlab(days[-1])}" if i == "total" else f"Day {i + 1}  {dlab(days[i])}"
                _titles(fig, f"{m} {label}" + ("" if f == "dlp" else f" ({unit})") + f"  |  {when}", f"Init {str(X['init'])}")
                cax = fig.add_axes([0.15, 0.055, 0.7, 0.025])
                cb = fig.colorbar(mesh, cax=cax, orientation="horizontal", ticks=bins,
                                  extend="max" if f == "qpf" else "neither")
                cb.ax.tick_params(labelsize=8)
                if f == "qpf":
                    cb.ax.set_xticklabels([f"{b:g}" for b in bins])
                if f == "dlp":
                    cb.set_ticks([2.25, 4, 6.25]); cb.ax.set_xticklabels(["Low", "Moderate", "High"])
                fn = f"{f}_{'total' if i == 'total' else 'd' + str(i + 1)}.png"
                fig.savefig(os.path.join(a.out_dir, fn)); plt.close(fig)
                paths.append(f"{rel}/{fn}")
                srcs.append(f"{m} {str(X['init'])}")
            entry = {"label": label, "unit": unit, "days": paths[:7], "sources": srcs[:7],
                     "source": next((x for x in srcs if x), None)}
            if f == "qpf":
                entry["total"] = paths[7]
                entry["total_source"] = srcs[7]
            manifest["fields"][f] = entry

    # featured map: the thing the discussion is about
    feat = ("outlook", 0, "PSA outlook for today")
    trig = [(i, p, c[i]["trigger"]) for p, c in O["outlook"].items() for i in range(7) if c[i]["trigger"]]
    brown = [i for p, c in O["outlook"].items() for i in range(7) if c[i]["category"] == "brown"]
    if trig and gfile:
        i, p, t = sorted(trig)[0]
        if t == "W":
            feat = ("gust", i, "Peak gusts on the first wind trigger day")
        elif t == "L" and manifest["fields"].get("dlp"):
            feat = ("dlp", i, "Dry lightning potential on the first lightning trigger day")
        else:
            feat = ("rh", i, "Minimum RH on the first trigger day")
    elif trig or brown:
        feat = ("outlook", sorted(trig)[0][0] if trig else min(brown), "PSA outlook on the first day of concern")
    elif gfile and manifest["fields"].get("qpf", {}).get("total"):
        tot = np.nansum(np.stack([G["qpf"].astype(float)[k] for k in range(len(gdays))]), axis=0)
        if np.nanpercentile(tot, 75) >= 0.10:
            feat = ("qpf", "total", "7-day precipitation")
        else:
            lows = [np.nanpercentile(G["rh"].astype(float)[k], 10) for k in range(len(gdays))]
            feat = ("rh", int(np.nanargmin(lows)), "Minimum RH on the driest day")
    manifest["featured"] = {"field": feat[0], "day": feat[1], "caption": feat[2]}
    O["maps"] = manifest
    json.dump(O, open(a.outlook, "w"), indent=1, default=str)
    print(f"Maps written to {a.out_dir}; featured: {feat}")


# ------------------------------------------------------------------ the wider observing network (all RAWS + ASOS/AWOS)
IEM_DAILY = "https://mesonet.agron.iastate.edu/cgi-bin/request/daily.py"
IEM_GEO = ["https://mesonet.agron.iastate.edu/api/1/network/{n}.geojson",
           "https://mesonet.agron.iastate.edu/geojson/network/{n}.geojson"]
IEM_NETS = ["AZ_ASOS", "NM_ASOS", "TX_ASOS"]          # IEM's state airport networks (ASOS and AWOS sites)
OBS_VARS = ["tmax", "minrh", "td", "precip", "wind", "gust"]
# PSA-wide observed value per day, built the same way as the model's PSA value
OBS_AREA = {"tmax": ("p90", "tmax"), "minrh": ("p10", "minrh"), "wind": ("p90", "wind"), "gust": ("p90", "gust"),
            "td": ("median", "td"), "precip": ("median", "qpf")}


def obs_network_meta(a, max_age_days=7):
    """Every active RAWS (from FEMS) and ASOS/AWOS (from IEM) inside the Southwest PSAs; cached for a week."""
    import shapely
    if os.path.exists(a.network) and not a.refresh:
        js = json.load(open(a.network))
        age = (datetime.now(timezone.utc) - datetime.fromisoformat(js.get("built", "2000-01-01T00:00+00:00"))).days
        if age < max_age_days and js.get("stations"):
            return js["stations"]
    psas = load_psas(a.psa)
    def where(lon, lat):
        return next((p for p in SW_PSAS if p in psas and shapely.contains_xy(psas[p], lon, lat)), None)
    out, old = [], (json.load(open(a.network)).get("stations", []) if os.path.exists(a.network) else [])
    try:
        for sid, m in fems_station_meta().items():
            p = where(m["lon"], m["lat"])
            if p and m["status"].upper()[:1] in ("A", ""):
                el = m.get("elev")
                out.append({"id": sid, "name": (m["name"] or sid).title(), "net": "RAWS", "psa": p,
                            "lat": round(m["lat"], 4), "lon": round(m["lon"], 4),
                            "elev": float(el) if el not in (None, "") else None})
    except Exception as e:
        print(f"  RAWS list unavailable ({e}); keeping the last one")
        out += [x for x in old if x["net"] == "RAWS"]
    for net in IEM_NETS:
        got = False
        for url in IEM_GEO:
            try:
                gj = json.loads(_http(url.format(n=net), timeout=120))
            except Exception:
                continue
            for f in gj.get("features", []):
                pr, g = f.get("properties") or {}, f.get("geometry") or {}
                try:
                    lon, lat = map(float, g["coordinates"][:2])
                except (KeyError, TypeError, ValueError):
                    continue
                if str(pr.get("online", True)).lower() in ("false", "0") or pr.get("archive_end"):
                    continue
                p = where(lon, lat)
                if p:
                    el = pr.get("elevation")
                    out.append({"id": str(pr.get("sid") or pr.get("id") or f.get("id")), "name": str(pr.get("sname") or pr.get("name") or "").title(),
                                "net": "ASOS", "iem": net, "psa": p, "lat": round(lat, 4), "lon": round(lon, 4),
                                "elev": None if el in (None, "") else round(float(el) * 3.281)})
            got = True
            break
        if not got:
            print(f"  {net} station list unavailable; keeping the last one")
            out += [x for x in old if x.get("iem") == net]
    js = {"built": datetime.now(timezone.utc).isoformat(timespec="minutes"), "stations": out}
    json.dump(js, open(a.network, "w"), indent=0)
    print(f"Observing network: {sum(x['net'] == 'RAWS' for x in out)} RAWS, {sum(x['net'] == 'ASOS' for x in out)} ASOS/AWOS")
    return out


def iem_daily(stations, start, end):
    """IEM daily summaries (local calendar day) for ASOS/AWOS sites -> station, date, tmax, minrh, td, precip, wind, gust."""
    import io
    frames = []
    by = {}
    for x in stations:
        by.setdefault(x["iem"], []).append(x["id"])
    for net, ids in by.items():
        q = urllib.parse.urlencode({"network": net, "stations": ",".join(ids), "sts": start.isoformat(), "ets": end.isoformat(),
                                    "var": "max_temp_f,min_temp_f,max_dewpoint_f,min_dewpoint_f,min_rh,max_rh,precip_in,"
                                           "max_wind_speed_kts,max_wind_gust_kts", "format": "csv", "na": "blank"})
        try:
            txt = _http(f"{IEM_DAILY}?{q}", timeout=300)
            raw = pd.read_csv(io.StringIO(txt))
        except Exception as e:
            print(f"  IEM {net}: {e}")
            continue
        if raw.empty or "station" not in raw:
            continue
        num = lambda c: pd.to_numeric(raw[c], errors="coerce") if c in raw else np.nan
        df = pd.DataFrame({"station": raw["station"].astype(str), "date": pd.to_datetime(raw["day"]).dt.date,
                           "tmax": num("max_temp_f"), "minrh": num("min_rh"), "maxrh": num("max_rh"),
                           "td": (num("max_dewpoint_f") + num("min_dewpoint_f")) / 2, "precip": num("precip_in"),
                           "wind": num("max_wind_speed_kts") * 1.15078, "gust": num("max_wind_gust_kts") * 1.15078})
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _area_obs(df, min_n=3):
    """PSA-wide observed values per day (p90 wind/gust/max temp, p10 min RH, median dewpoint and rain)."""
    rows = []
    for (p, d), g in df.groupby(["psa", "date"]):
        r = {"psa": p, "date": d}
        for v, (how, _) in OBS_AREA.items():
            x = g[v].dropna() if v in g else pd.Series(dtype=float)
            r[v] = (None if len(x) < min_n else float(np.percentile(x, 90)) if how == "p90" else
                    float(np.percentile(x, 10)) if how == "p10" else float(x.median()))
            r["n_" + v] = int(len(x))
        rows.append(r)
    return pd.DataFrame(rows)


def cmd_obs(a):
    """Observed weather at every RAWS and ASOS/AWOS in the PSAs: checked, archived, summarized per PSA."""
    cfg = json.load(open(a.config))
    meta = obs_network_meta(a)
    if not meta:
        sys.exit("No observing stations found.")
    today = datetime.now(timezone.utc).astimezone(MST).date()
    start = today - timedelta(days=a.past_days)
    raws = [x for x in meta if x["net"] == "RAWS"]
    asos = [x for x in meta if x["net"] == "ASOS"]
    parts = []
    if raws:
        w = fems_wx(sorted({x["id"] for x in raws}), start, today, "observation")
        if not w.empty:
            parts.append(w.drop(columns=["type"], errors="ignore"))
        print(f"  RAWS: {0 if w.empty else w.station.nunique()} of {len(raws)} stations reported", flush=True)
    if asos:
        w = iem_daily(asos, start, today)
        if not w.empty:
            parts.append(w)
        print(f"  ASOS/AWOS: {0 if w.empty else w.station.nunique()} of {len(asos)} stations reported", flush=True)
    if not parts:
        sys.exit("No observations from FEMS or IEM.")
    ob = pd.concat(parts, ignore_index=True)
    ob["type"] = "O"
    ob = ob.drop_duplicates(["station", "date"]).reset_index(drop=True)
    # data checks across the whole network (every station's neighbors now include airports and other RAWS)
    groups = {}
    for x in meta:
        groups.setdefault(x["psa"], []).append(x)
    qov = pd.read_csv(a.qc_overrides, dtype=str) if os.path.exists(a.qc_overrides) and os.path.getsize(a.qc_overrides) > 30 else None
    ob, flags, raw = qc_observations(ob, groups, cfg, qov)
    info = {x["id"]: x for x in meta}
    for f in flags:
        f["net"] = info.get(f["station"], {}).get("net")
    json.dump(flags, open("docs/obs_qc.json", "w"), default=str)
    ob["psa"] = ob.station.map(lambda s: info.get(s, {}).get("psa"))
    ob["net"] = ob.station.map(lambda s: info.get(s, {}).get("net"))
    ob = ob.dropna(subset=["psa"])
    ob["date"] = ob["date"].astype(str)
    ob[["date", "station", "net", "psa", "qc_nb"] + OBS_VARS].round(2).to_csv("docs/obs_network.csv", index=False)
    _write_daily("wxobs", ob[["date", "station", "net", "psa", "qc_nb"] + OBS_VARS].round(2), "date")
    # page data: per PSA, every station's daily values plus the PSA-wide observed value
    dates = [(start + timedelta(days=i)).isoformat() for i in range((today - start).days + 1)]
    area = _area_obs(ob)
    crit = _obs_wind_crit(ob, cfg)
    out = {"dates": dates, "today": today.isoformat(), "psas": {}, "counts": {"RAWS": len(raws), "ASOS": len(asos)}}
    for p in SW_PSAS:
        sts = []
        for x in sorted(groups.get(p, []), key=lambda x: (x["net"], x["name"])):
            sub = ob[ob.station == x["id"]].set_index("date")
            if sub.empty:
                continue
            r = {"id": x["id"], "name": x["name"], "net": x["net"]}
            for v in OBS_VARS:
                r[v] = [None if d not in sub.index or pd.isna(sub[v].get(d)) else round(float(sub[v].get(d)), 1) for d in dates]
            q = {}
            for (i, v), (val, why, kept) in raw.items():
                if str(ob.loc[i, "station"]) == x["id"] if i in ob.index else False:
                    d = str(ob.loc[i, "date"])
                    if d in dates:
                        q.setdefault(v, {})[dates.index(d)] = [None if pd.isna(val) else round(float(val), 1), why, kept]
            if q:
                r["qc"] = q
            sts.append(r)
        ar = area[area.psa == p].set_index("date") if not area.empty else pd.DataFrame()
        cr = crit[crit.psa == p].set_index("date") if not crit.empty else pd.DataFrame()
        out["psas"][p] = {"stations": sts,
                          "area": {v: [None if ar.empty or d not in ar.index or pd.isna(ar[v].get(d)) else round(float(ar[v].get(d)), 1)
                                       for d in dates] for v in OBS_VARS},
                          "n": [int(ar["n_tmax"].get(d)) if not ar.empty and d in ar.index else 0 for d in dates],
                          "crit": [int(cr["n_crit"].get(d)) if not cr.empty and d in cr.index else 0 for d in dates]}
    json.dump(out, open(a.out, "w"), separators=(",", ":"))
    print(f"Wrote {a.out}: {ob.station.nunique()} stations, {len(flags)} readings flagged")


def _obs_wind_crit(ob, cfg):
    """Stations meeting critical wind + low RH each PSA-day, and whether the PSA counts as critical
    (at least obs_crit_stations stations, or 1 when fewer than 4 report)."""
    if ob.empty or not {"gust", "wind", "minrh"} <= set(ob.columns):
        return pd.DataFrame(columns=["psa", "date", "n_crit", "n", "wcrit"])
    x = ob.assign(c=((ob.gust >= cfg["wind_gust_mph"]) | (ob.wind >= cfg["wind_sustained_mph"])) & (ob.minrh <= cfg["wind_rh_max"]))
    g = x.groupby(["psa", "date"]).agg(n_crit=("c", "sum"), n=("minrh", "count")).reset_index()
    need = int(cfg.get("obs_crit_stations", 2))
    g["wcrit"] = (g.n_crit >= need) | ((g.n < 4) & (g.n_crit >= 1))
    return g


# ------------------------------------------------------------------ resources: crews and teams (SWCC spreadsheets)
RES_DEFAULTS = {
    # Availability levels, as in the SWA PL dashboard: above 60% High, 40-60% Moderate, below 40% Low, below 20% Minimum
    "res_high_pct": 60, "res_mod_pct": 40, "res_min_pct": 20,
    "res_min_pool": 4,                  # fewer crews than this in season (winter) = no signal
    "res_raise_level": 2,               # resource stress (0-3) that can raise a PSA-day: 2 = slim
    "res_team_ooa_weight": 0.25,        # an SWA team committed out of area counts this much toward team load
    "res_t3_weight": 0.5,               # a committed Type 3 team counts this much (a CIMT counts 1)
    "res_max_age_days": 3,              # older spreadsheets are ignored
}
CREW_AVAIL = {"A", "AG", "AD"}          # available national, geographic area, day off (as the PL dashboard counts them)
CREW_COMMIT = {"C", "TI", "R"}          # committed, travelling to incident, reassigned
OUT_OF_SEASON = {"UE"}                  # unavailable, end of season: not part of this season's pool
SW_DISPATCH = ("SWCC", "SWC", "AZ", "NM", "SW")


def _sp_download(url, log=None):
    """A SharePoint 'anyone with the link' share -> the workbook's bytes.
    SharePoint first sends a guest to a page that sets a cookie and redirects, so this keeps cookies,
    follows redirects, and tries the share link's download forms in turn."""
    import http.cookiejar
    import io
    log = log if log is not None else []
    jar = http.cookiejar.CookieJar()
    op = urllib.request.build_opener(urllib.request.HTTPCookieProcessor(jar), urllib.request.HTTPRedirectHandler())
    hdr = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124 Safari/537.36",
           "Accept": "*/*"}
    m = re.match(r"(https://[^/]+)/:[a-z]:/([rs])/([^/]+)/([^?]+)", url)
    base = url.split("?")[0]
    tries = [base + "?download=1"]
    if m:
        host, kind, site, token = m.groups()
        root = f"{host}/{'sites' if kind == 's' else 'teams'}/{site}"
        tries += [f"{root}/_layouts/15/download.aspx?share={token}",
                  f"{host}/:x:/{kind}/{site}/{token}?download=1"]
    tries.append(url + ("&" if "?" in url else "?") + "download=1")

    def get(u):
        with op.open(urllib.request.Request(u, headers=hdr), timeout=120) as r:
            return r.status, r.headers.get("Content-Type", ""), r.geturl(), r.read()

    for rnd in range(2):
        for u in tries:
            try:
                code, ctype, final, b = get(u)
            except Exception as e:
                log.append(f"  download {u[:110]} -> {e}")
                continue
            if b[:2] == b"PK":
                log.append(f"  download {u[:110]} -> workbook, {len(b):,} bytes")
                return io.BytesIO(b)
            log.append(f"  download {u[:110]} -> {code} {ctype[:40]}, ended at {final[:110]}, starts {b[:80]!r}")
        if rnd == 0:                      # open the share page itself once so SharePoint sets its guest cookie
            try:
                get(url)
                log.append(f"  opened the share page; cookies: {', '.join(c.name for c in jar) or 'none'}")
            except Exception as e:
                log.append(f"  share page {url[:110]} -> {e}")
    raise RuntimeError("SharePoint did not return a workbook; see docs/resources_read.txt for what it sent back")


def _tables(wb):
    """Every block in the workbook with a STATUS column: (sheet, context text, header, rows)."""
    out = []
    for ws in wb.worksheets:
        rows = [[("" if c is None else str(c).strip()) for c in r] for r in ws.iter_rows(values_only=True)]
        i = 0
        while i < len(rows):
            hdr = [h.upper().replace("\n", " ") for h in rows[i]]
            if any(h == "STATUS" for h in hdr):
                ctx = " ".join([ws.title] + [" ".join(rows[k]) for k in range(max(0, i - 3), i)] + [rows[i][0]]).upper()
                body = []
                j = i + 1
                while j < len(rows):
                    r = rows[j]
                    first = r[0] if r else ""
                    if any(h == "STATUS" for h in [x.upper() for x in r]):
                        break
                    if not any(r) and body:
                        if j + 1 < len(rows) and any(rows[j + 1]):
                            j += 1
                            continue
                        break
                    if first and not set(first) <= set("-*= ") and "LAST UPDATE" not in " ".join(r).upper():
                        body.append(dict(zip(hdr, r)))
                    j += 1
                upd = None
                for r in rows[i:j + 2]:
                    t = " ".join(r)
                    if "LAST UPDATE" in t.upper():
                        m = re.search(r"(\d{4}-\d{2}-\d{2})|(\d{1,2}/\d{1,2}/\d{4})", t)
                        if m:
                            upd = m.group(0)
                out.append((ws.title, ctx, hdr, body, upd))
                i = j
            else:
                i += 1
    return out


def _col(row, *names):
    for k, v in row.items():
        kk = k.replace(" ", "").replace(".", "").replace("_", "")
        if any(n in kk for n in names):
            return v
    return ""


def _date_of(s):
    for fmt in ("%Y-%m-%d", "%m/%d/%Y"):
        try:
            return datetime.strptime(s[:10], fmt).date()
        except (TypeError, ValueError):
            pass
    return None


CREW_TABS = {"SWA Type 1 IHC": "SWA Type 1 IHC", "SWA Type 2IA": "SWA Type 2IA", "OOA Type 1 IHC": "OOA Type 1 IHC"}
TEAM_TABS = ["Incident Management Teams"]


def _norm(t):
    return re.sub(r"[^A-Z0-9]", "", str(t).upper())


def _pick_tabs(wb, wanted, log, what):
    """The named tabs only (like the PL dashboard's queries), matched ignoring spaces and case."""
    names = {_norm(ws.title): ws.title for ws in wb.worksheets}
    found = {}
    for want, label in (wanted.items() if isinstance(wanted, dict) else ((w, w) for w in wanted)):
        hit = names.get(_norm(want)) or next((t for n, t in names.items() if _norm(want) in n), None)
        if hit:
            found[hit] = label
        else:
            log.append(f"{what}: no tab named '{want}'")
    log.append(f"{what}: tabs in the workbook: {', '.join(ws.title for ws in wb.worksheets)}")
    return found


def read_crews(src, log):
    import openpyxl
    wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
    tabs = _pick_tabs(wb, CREW_TABS, log, "crews")
    crews, upd = [], []
    for sheet, ctx, hdr, body, u in _tables(wb):
        if sheet not in tabs or any(t[0] == sheet for t in upd if isinstance(t, tuple)):
            continue
        kind = tabs[sheet]
        upd.append((sheet, u))                      # first table on the tab only
        for r in body:
            name = next(iter(r.values()), "")
            st = str(_col(r, "STATUS")).upper().replace(" ", "")
            crews.append({"name": name, "kind": kind, "status": st,
                          "type": str(_col(r, "CURRENTTYPE", "TYPE")).upper(),
                          "gacc": str(_col(r, "INCIDENTDISP", "DISPATCHGACC", "INCIDENTGACC")).upper(),
                          "state": str(_col(r, "INCIDENTSTATE")).upper(),
                          "incident": _col(r, "INCIDENTNAME", "INCIDENT")})
        log.append(f"crews: '{sheet}' as {kind}: {len(body)} crews, statuses "
                   f"{', '.join(f'{k} {v}' for k, v in sorted(pd.Series([x['status'] for x in crews if x['kind'] == kind]).value_counts().items()))}; "
                   f"last update {u}; columns {', '.join(h for h in hdr if h)[:200]}")
    return crews, [u for _, u in upd if u]


def read_teams(src, log):
    import openpyxl
    wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
    tabs = _pick_tabs(wb, TEAM_TABS, log, "teams")
    if not tabs and len(wb.worksheets) == 1:
        tabs = {wb.worksheets[0].title: "teams"}
    teams, upd, done = [], [], set()
    for sheet, ctx, hdr, body, u in _tables(wb):
        if sheet not in tabs or sheet in done or not any("TYPE" in h for h in hdr):
            continue
        done.add(sheet)
        for r in body:
            typ = str(_col(r, "TYPE")).upper().strip()
            if typ in ("", "TYPE"):
                continue
            st = str(_col(r, "STATUS")).upper().replace(" ", "")
            teams.append({"name": " ".join(x for x in (str(_col(r, "MOBLOCATION")), typ, str(_col(r, "NBR", "ZONE")),
                                                         str(_col(r, "COMMANDER"))) if x),
                          "type": typ, "status": st, "gacc": str(_col(r, "DISPATCHGACC", "DISPATCH/GACC", "GACC")).upper(),
                          "state": str(_col(r, "STATE")).upper(), "incident": _col(r, "INCIDENT")})
        if u:
            upd.append(u)
        log.append(f"teams: '{sheet}': {len(teams)} teams, statuses "
                   f"{', '.join(f'{k} {v}' for k, v in sorted(pd.Series([x['status'] for x in teams]).value_counts().items()))}; "
                   f"last update {u}; columns {', '.join(h for h in hdr if h)[:200]}")
    return teams, upd


def _out_of_area(x):
    if x["status"] in ("C-O", "CO", "C-OOA"):
        return True
    if x["status"] in CREW_COMMIT:
        where = (x.get("gacc") or "") + " " + (x.get("state") or "")
        return bool(where.strip()) and not any(t in where for t in SW_DISPATCH)
    return False


def crew_summary(crews, c):
    """Availability among crews working for the Southwest right now.
    SWA crews out of area leave both the count and the total (5 of 20 go out -> 15/15, not 15/20);
    out-of-season crews (UE) are not counted; OOA crews in the Southwest add to both."""
    pool = avail = commit = out = 0
    by = {}
    for x in crews:
        k = by.setdefault(x["kind"], {"total": 0, "end_season": 0, "pool": 0, "available": 0, "committed": 0, "out_of_area": 0})
        k["total"] += 1
        if x["status"] in OUT_OF_SEASON:
            k["end_season"] += 1
            continue
        if x["status"] in ("RE",) and x["kind"].startswith("OOA"):
            continue
        if x["kind"].startswith("SWA") and _out_of_area(x):
            out += 1
            k["out_of_area"] += 1
            continue
        pool += 1
        k["pool"] += 1
        if x["status"] in CREW_AVAIL or (x["status"] == "P" and "SWCC" in x.get("gacc", "")):
            avail += 1
            k["available"] += 1
        elif x["status"] in CREW_COMMIT:
            commit += 1
            k["committed"] += 1
    pct = None if pool == 0 else round(100 * avail / pool)
    if pool < c["res_min_pool"]:
        lvl, word = 0, "out of season"
    elif pct > c["res_high_pct"]:
        lvl, word = 0, "high"
    elif pct >= c["res_mod_pct"]:
        lvl, word = 1, "moderate"
    elif pct >= c["res_min_pct"]:
        lvl, word = 2, "low"
    else:
        lvl, word = 3, "minimum"
    return {"pool": pool, "available": avail, "committed": commit, "out_of_area": out, "pct": pct,
            "availability": word, "stress": lvl, "by_kind": by}


def team_summary(teams, c):
    """Team load: committed CIMTs in the Southwest (SWA or OOA teams) count 1, committed Type 3 teams count
    res_t3_weight, SWA teams committed out of area count res_team_ooa_weight. Teams follow fire activity."""
    load, cim_in, t3_in, out, t3_avail, t3_pool = 0.0, 0, 0, 0, 0, 0
    for x in teams:
        if x["status"] in OUT_OF_SEASON:
            continue
        typ = x["type"]
        is_t3 = typ in ("3", "T3", "TYPE 3")
        is_cimt = "CIMT" in typ or typ in ("1", "2", "NIMO", "AC")
        if is_t3:
            t3_pool += 1
            if x["status"] in ("AN", "AG", "A"):
                t3_avail += 1
        if x["status"] not in CREW_COMMIT:
            continue
        if _out_of_area(x) and not typ.startswith("OOA"):
            out += 1
            load += c["res_team_ooa_weight"]
        elif is_cimt:
            cim_in += 1
            load += 1
        elif is_t3:
            t3_in += 1
            load += c["res_t3_weight"]
    lvl = 0 if load < 0.5 else 1 if load < 2 else 2 if load < 3 else 3
    return {"load": round(load, 2), "cimt_committed_sw": cim_in, "t3_committed_sw": t3_in, "out_of_area": out,
            "t3_available": t3_avail, "t3_pool": t3_pool, "stress": lvl,
            "level": ["none", "moderate", "high", "maximum"][lvl]}


def cmd_resources(a):
    """Crews and teams from SWCC's SharePoint spreadsheets -> docs/resources.json."""
    cfg = json.load(open(a.config))
    rc = json.load(open(a.sources)) if os.path.exists(a.sources) else {}
    c = {**RES_DEFAULTS, **{k: v for k, v in cfg.items() if k.startswith("res_")}}
    today = datetime.now(timezone.utc).astimezone(MST).date()
    log, out = [], {"checked": datetime.now(timezone.utc).astimezone(MST).strftime("%Y-%m-%d %H:%M MST"), "notes": []}
    for what, reader, summ in (("crews", read_crews, crew_summary), ("teams", read_teams, team_summary)):
        url = rc.get(what + "_url")
        if not url:
            out["notes"].append(f"No {what} spreadsheet link in config/resources.json.")
            continue
        try:
            log.append(f"{what}: {url}")
            rows, upd = reader(_sp_download(url, log), log)
        except Exception as e:
            out["notes"].append(f"Could not read the {what} spreadsheet: {e}")
            continue
        last = max((d for d in (_date_of(u) for u in upd) if d), default=None)
        stale = last is not None and (today - last).days > c["res_max_age_days"]
        res = summ(rows, c)
        res.update(updated=None if last is None else last.isoformat(), stale=stale, rows=rows)
        if stale:
            res["stress"] = 0
            out["notes"].append(f"The {what} spreadsheet was last updated {last}; it is not used until it is updated.")
        out[what] = res
    cr, tm = out.get("crews", {}), out.get("teams", {})
    out["stress"] = max(cr.get("stress", 0), tm.get("stress", 0))
    out["word"] = ["none", "moderate", "slim", "critical"][out["stress"]]
    open("docs/resources_read.txt", "w").write("\n".join(log) + "\n")
    json.dump(out, open(a.out, "w"), indent=1, default=str)
    print(f"Resources: crews {cr.get('available')}/{cr.get('pool')} available ({cr.get('availability')}), "
          f"{cr.get('out_of_area')} out of area; team load {tm.get('load')} ({tm.get('level')}); stress {out['word']}")


# ------------------------------------------------------------------ published 7-Day (NWCG) for comparison
OFFICIAL_URL = NWCG_NPSG + "/outlooks_forecast/MapServer/{layer}/query"
OFFICIAL_CODES = {"0": "nodata", "1": "green", "2": "yellow", "3": "brown", "4": "high", "5": "high", "6": "high"}


def _official_parse(at, codes):
    """Category and trigger from one PSA's attributes, whatever the field names are."""
    cat, trig, when = None, None, None
    for k, v in at.items():
        kl, vs = k.lower(), str(v).strip()
        vu = vs.upper()
        if v is None or vs == "":
            continue
        if any(t in kl for t in ("trig", "highrisk", "high_risk", "hr_type", "event")):
            if vu[:1] in ("W", "L", "B") and (len(vu) == 1 or vu.split()[0] in ("WIND", "LIGHTNING", "BURN")):
                trig = vu[:1]
        if vu in ("W", "L", "B") and any(t in kl for t in ("trig", "risk", "type", "code", "hr", "label", "symbol")):
            trig = vu
        if any(w in vu for w in ("WIND", "LIGHTNING", "BURN ENV")) and "HIGH" in vu or vu in ("HIGH RISK - WIND", "HIGH RISK - LIGHTNING"):
            trig = trig or vu.replace("HIGH RISK", "").strip(" -")[:1]
        if cat is None:
            if "LITTLE" in vu or "NO RISK" in vu:
                cat = "green"
            elif vu.startswith("LOW"):
                cat = "yellow"
            elif vu.startswith("MOD"):
                cat = "brown"
            elif "NO DATA" in vu:
                cat = "nodata"
            elif vu.startswith("HIGH"):
                cat = "high"
        if cat is None and any(t in kl for t in ("level", "risk", "potential", "dry", "fp", "class", "rating", "category")):
            if re.fullmatch(r"\d", vs.split(".")[0]) and vs.split(".")[0] in codes:
                cat = codes[vs.split(".")[0]]
        if when is None and any(t in kl for t in ("date", "valid", "issue", "fcst", "forecast_d")):
            try:
                when = (datetime.fromtimestamp(float(v) / 1000, timezone.utc).astimezone(MST).date() if isinstance(v, (int, float))
                        else datetime.fromisoformat(vs.replace("Z", "+00:00")[:19]).date())
            except (TypeError, ValueError, OverflowError):
                pass
    if cat == "high":
        trig = trig or "H"
    return cat, trig, when


def cmd_official(a):
    """Read the published NWCG 7-Day Significant Fire Potential (SWCC's issued forecast) and archive it."""
    cfg = json.load(open(a.config))
    codes = {**OFFICIAL_CODES, **{str(k): v for k, v in cfg.get("official_codes", {}).items()}}
    lon0, lon1, lat0, lat1 = SW_BBOX
    q = urllib.parse.urlencode({"where": "1=1", "outFields": "*", "f": "json", "returnGeometry": "false",
                                "geometry": f"{lon0},{lat0},{lon1},{lat1}", "geometryType": "esriGeometryEnvelope",
                                "inSR": 4326, "spatialRel": "esriSpatialRelIntersects"})
    now = datetime.now(timezone.utc).astimezone(MST)
    # SWCC issues the 7-Day mid-morning, so before noon the newest one is yesterday's
    issued_guess = (now.date() if now.hour >= int(cfg.get("official_issue_hour", 12)) else now.date() - timedelta(days=1))
    rows, sample = [], None
    for layer in range(7):
        try:
            js = json.loads(_http(OFFICIAL_URL.format(layer=layer) + "?" + q, timeout=120))
        except Exception as e:
            print(f"  7-Day day {layer + 1}: {e}")
            continue
        for f in js.get("features", []):
            at = f.get("attributes") or {}
            psa = _psa_code(at)
            if psa not in SW_PSAS:
                continue
            sample = sample or at
            cat, trig, when = _official_parse(at, codes)
            rows.append({"layer": layer, "psa": psa, "category": cat, "trigger": trig, "when": when})
    if sample:
        open("docs/official_fields.txt", "w").write("Day 1 attributes for one PSA:\n" +
                                                    "\n".join(f"{k} = {v!r}" for k, v in sample.items()) + "\n")
    if not rows:
        sys.exit("Could not read the published 7-Day forecast.")
    df = pd.DataFrame(rows)
    d1 = df[df.layer == 0]["when"].dropna()
    issued = d1.iloc[0] if len(d1) else issued_guess
    df["issued"] = issued.isoformat()
    df["date"] = [(issued + timedelta(days=int(l))).isoformat() for l in df.layer]
    df["lead"] = df.layer
    df["category"] = df.category.fillna("nodata")
    _write_daily("official", df[["issued", "date", "lead", "psa", "category", "trigger"]], "issued")
    cur = {p: [None] * 7 for p in SW_PSAS}
    for r in df.itertuples():
        cur[r.psa][r.layer] = {"category": r.category, "trigger": r.trigger if isinstance(r.trigger, str) and r.trigger else None,
                               "date": r.date}
    json.dump({"issued": issued.isoformat(), "fetched": now.strftime("%Y-%m-%d %H:%M %Z"), "psas": cur},
              open(a.out, "w"), indent=1, default=str)
    unk = int((df.category == "nodata").sum())
    print(f"Wrote {a.out}: 7-Day issued {issued}, {len(df)} PSA-days" +
          (f" ({unk} with no level found; check docs/official_fields.txt)" if unk else ""))


# ------------------------------------------------------------------ forecast history and human skill
CATLVL = {"green": 1, "yellow": 2, "brown": 3}


def _hss(f, o, k=(1, 2, 3)):
    """Heidke skill score for categorical forecasts: 1 perfect, 0 no better than chance, below 0 worse."""
    n = len(f)
    if n == 0:
        return None
    pc = float(np.mean(f == o))
    pe = sum(float(np.mean(f == c)) * float(np.mean(o == c)) for c in k)
    return None if pe >= 1 else round((pc - pe) / (1 - pe), 2)


def _cmp(d, col):
    """Scores of one forecast column against the observed category."""
    x = d.dropna(subset=[col, "obs"])
    if x.empty:
        return None
    f, o = x[col].astype(int).values, x["obs"].astype(int).values
    return {"n": int(len(x)), "exact": round(float(np.mean(f == o)) * 100), "miss": round(float(np.mean(np.abs(f - o))), 2),
            "bias": round(float(np.mean(f - o)), 2), "hss": _hss(f, o)}


def _fire_days(fi, cfg, today):
    """PSA-days with a significant fire: a new one discovered that day, or one that grew at least
    fires_growth_acres or fires_growth_pct since the day before (the product covers growth too)."""
    if fi.empty or "acres" not in fi:
        return pd.DataFrame(columns=["psa", "date", "new", "growth"])
    c = {**FIRE_DEFAULTS, **{k: v for k, v in cfg.items() if k.startswith("fires_")}}
    f = fi.copy()
    f["sig"] = f.sig.astype(str).str.lower() == "true"
    new = f[f.sig].dropna(subset=["discovered"]).drop_duplicates("id")[["psa", "discovered"]].rename(columns={"discovered": "date"})
    new = new.assign(new=1).groupby(["psa", "date"]).new.sum().reset_index()
    f = f.sort_values(["id", "date"])
    f["prev"] = f.groupby("id").acres.shift()
    f["gap"] = (pd.to_datetime(f.date) - pd.to_datetime(f.groupby("id").date.shift())).dt.days
    g = f[f.sig & (f.gap <= 2) & (((f.acres - f.prev) >= c["fires_growth_acres"]) |
                                  ((f.acres - f.prev) >= f.prev * c["fires_growth_pct"] / 100))]
    grow = g.assign(growth=1).groupby(["psa", "date"]).growth.sum().reset_index()
    out = new.merge(grow, on=["psa", "date"], how="outer").fillna(0)
    return out[out.date < today.isoformat()]


def _issue_files(a, ob, today, days=60):
    """docs/hist/<issued>_<run>.json: everything behind each forecast of the last `days` days, for the History page's
    'check the inputs' view: the blended inputs and chance multipliers per PSA and day, each model's values,
    and what was observed."""
    out_dir = os.path.join(os.path.dirname(a.out) or ".", "hist")
    os.makedirs(out_dir, exist_ok=True)
    ol = _read_daily("outlook", days + 2)
    md = _read_daily("models", days + 2)
    if ol.empty:
        return
    obm = ob.set_index(["psa", "date"]) if not ob.empty else None
    clean = lambda v: None if v is None or (isinstance(v, float) and np.isnan(v)) else (round(float(v), 2) if isinstance(v, (float, np.floating, int, np.integer)) and not isinstance(v, bool) else v)
    keep = set()
    for fkey, g in ol.groupby("file"):
        res = {"file": fkey, "issued": g.issued.iloc[0], "run": g.run.iloc[0], "psas": {}}
        m = md[md.file == fkey] if not md.empty and "file" in md else pd.DataFrame()
        mcols = [c for c in m.columns if c not in ("psa", "date", "model", "file", "lead")] if not m.empty else []
        for r in g.to_dict("records"):
            fac = [x.rsplit("=", 1) for x in str(r.get("factors") or "").split("|") if "=" in x]
            cell = {k: clean(v) for k, v in r.items() if k not in ("file", "psa", "date", "factors", "issued", "run")}
            cell["factors"] = [[t, float(v)] for t, v in fac]
            if not m.empty:
                mm = m[(m.psa == r["psa"]) & (m.date == r["date"])]
                cell["models"] = {x["model"]: {c: clean(x[c]) for c in mcols} for x in mm.to_dict("records")}
            if obm is not None and (r["psa"], r["date"]) in obm.index:
                o = obm.loc[(r["psa"], r["date"])]
                o = o.iloc[0] if isinstance(o, pd.DataFrame) else o
                cell["obs"] = {k: clean(o[k]) for k in o.index if not pd.isna(o[k])}
            res["psas"].setdefault(r["psa"], {})[r["date"]] = cell
        fn = f"{fkey}.json"
        keep.add(fn)
        json.dump(res, open(os.path.join(out_dir, fn), "w"), separators=(",", ":"), default=str)
    for f in os.listdir(out_dir):
        if f.endswith(".json") and f not in keep:
            os.remove(os.path.join(out_dir, f))


def _disagreements(pr, fd, max_rows=400):
    """Every PSA-day (days 0-2 ahead) where the published call and the automated call differed, and which was right.
    By fuels: the call closer to the observed ERC category. By fire: a Moderate/High Risk call is right when a
    significant fire (or significant growth) followed and a Little/Low call is right when none did."""
    if pr.empty or "pub" not in pr:
        return {}
    x = pr[pr.lead.between(0, 2)].dropna(subset=["auto", "pub"]).copy()
    if x.empty:
        return {}
    ta, tp = x.trigger.fillna("").astype(str), x.pub_trig.fillna("").astype(str)
    x = x[(x.auto != x.pub) | (ta != tp)].copy()
    if x.empty:
        return {"rows": [], "summary": {}}
    if not fd.empty:
        x = x.merge(fd, on=["psa", "date"], how="left")
        x["fire"] = (x.new.fillna(0) + x.growth.fillna(0)) > 0
        known = x.date <= fd.date.max()
    else:
        x["fire"], known = False, pd.Series(False, index=x.index)
    ta, tp = x.trigger.fillna("").astype(str), x.pub_trig.fillna("").astype(str)
    la = np.where(ta != "", 4, x.auto)
    lp = np.where(tp != "", 4, x.pub)

    def by_fuel(r_obs, a, p):
        if pd.isna(r_obs):
            return "not yet"
        da, dp = abs(min(a, 3) - r_obs), abs(min(p, 3) - r_obs)
        return "forecaster" if dp < da else "automated" if da < dp else ("both right" if da == 0 else "both off")

    def by_fire(f, a, p, k):
        if not k:
            return "not yet"
        ra, rp = (a >= 3) == f, (p >= 3) == f
        return "both right" if ra and rp else "forecaster" if rp else "automated" if ra else "both off"
    x["v_fuel"] = [by_fuel(o, a, p) for o, a, p in zip(x.obs, la, lp)]
    x["v_fire"] = [by_fire(bool(f), a, p, k) for f, a, p, k in zip(x.fire, la, lp, known)]
    summ = {}
    for col in ("v_fuel", "v_fire"):
        summ[col] = {k: int((x[col] == k).sum()) for k in ("forecaster", "automated", "both right", "both off", "not yet")}
        for L in (0, 1, 2):
            summ[f"{col}_lead{L}"] = {k: int(((x[col] == k) & (x.lead == L)).sum()) for k in ("forecaster", "automated", "both off")}
    name = lambda c, t: (t if t else {1: "green", 2: "yellow", 3: "brown"}.get(int(c), "?"))
    rows = [{"psa": r.psa, "date": r.date, "lead": int(r.lead), "issued": r.issued,
             "auto": name(r.auto, r.trigger if isinstance(r.trigger, str) else ""),
             "pub": name(r.pub, r.pub_trig if isinstance(r.pub_trig, str) else ""),
             "dir": "raised" if lp_ > la_ else "lowered" if lp_ < la_ else "other trigger",
             "obs": None if pd.isna(r.obs) else int(r.obs), "fire": bool(r.fire), "wcrit": None if "wcrit" not in x or pd.isna(r.wcrit) else bool(r.wcrit),
             "v_fuel": r.v_fuel, "v_fire": r.v_fire}
            for r, la_, lp_ in zip(x.itertuples(), la, lp)]
    rows.sort(key=lambda r: (r["date"], r["psa"]), reverse=True)
    return {"rows": rows[:max_rows], "total": len(rows), "summary": summ}


def _learn_chance(cfg, ol, fi, today, k_season=10.0, k_psa=5.0):
    """Rescale the fire-chance estimate from what happened: by season, then by PSA, as
    (observed fire days + k) / (expected fire days + k), so a few days barely move it and a season of data does.
    Uses the chance before any earlier correction (p_raw), Day 1-3, morning runs."""
    if ol.empty or "p_raw" not in ol:
        return None
    fd = _fire_days(fi, cfg, today)
    if fd.empty:
        return None
    x = ol[ol.lead.between(0, 2) & (ol.date >= fd.date.min()) & (ol.date < today.isoformat())].dropna(subset=["p_raw"]).copy()
    if x.empty:
        return None
    x = x.merge(fd, on=["psa", "date"], how="left")
    x["fire"] = ((x.new.fillna(0) + x.growth.fillna(0)) > 0).astype(float)
    x["e"] = x.p_raw.astype(float) / 100
    x["season"] = [_season(cfg, d) for d in x.date]
    clip = lambda v: round(float(min(2.0, max(0.5, v))), 3)
    out = {"season": {}, "psa": {}, "n": int(len(x)), "observed": int(x.fire.sum()), "expected": round(float(x.e.sum()), 1),
           "note": "factor = (observed fire days + k) / (expected + k); 1 = no change"}
    for s_, g in x.groupby("season"):
        out["season"][s_] = clip((g.fire.sum() + k_season) / (g.e.sum() + k_season))
    x["e2"] = x.e * x.season.map(out["season"]).fillna(1.0)
    for p, g in x.groupby("psa"):
        out["psa"][p] = clip((g.fire.sum() + k_psa) / (g.e2.sum() + k_psa))
    return out


def _fire_skill(cfg, ol, off, fi, today):
    """How often a significant fire followed each kind of call, Day 1 (issued that morning) and Day 2."""
    fd = _fire_days(fi, cfg, today)
    if fd.empty:
        return {}
    first = fi.date.min() if "date" in fi else None
    res = {"benchmark_hr": 20, "since": first, "note": "A fire day has a new significant fire or significant growth on one."}
    cal = _cal(cfg)
    for name, src, lead in (("auto", ol, 0), ("pub", off, 0), ("auto_d2", ol, 1), ("pub_d2", off, 1)):
        if src is None or src.empty:
            continue
        x = src[(src.lead == lead) & (src.date >= first) & (src.date < today.isoformat())].copy()
        if x.empty:
            continue
        if "erc_pct" not in x and "erc_pct" in ol:      # published rows: the fuel percentile from the same morning
            x = x.merge(ol[["issued", "date", "psa", "erc_pct"]].drop_duplicates(["issued", "date", "psa"]),
                        on=["issued", "date", "psa"], how="left")
        x = x.merge(fd, on=["psa", "date"], how="left")
        x["fire"] = (x.new.fillna(0) + x.growth.fillna(0)) > 0
        trig = x.trigger.fillna("").astype(str)
        x["kind"] = np.where(trig != "", "high", x.category)
        rate = lambda m: {"n": int(m.sum()), "fire": round(100 * float(x.fire[m].mean()), 1) if m.sum() else None}
        r = {"n": int(len(x)), "base": round(100 * float(x.fire.mean()), 1), "fire_days": int(x.fire.sum()),
             "issued_mod_hr": round(100 * float(x.kind.isin(["brown", "high"]).mean()), 1),
             "by_kind": {k: rate(x.kind == k) for k in ("green", "yellow", "brown", "high")},
             "by_trigger": {t: rate(trig == t) for t in ("W", "L", "B")},
             "fires_on_quiet_days": round(100 * float(x[x.fire].kind.isin(["green", "yellow"]).mean()), 1) if x.fire.any() else None}
        if "erc_pct" in x:
            ep = pd.to_numeric(x.erc_pct, errors="coerce")
            r["w_by_erc"] = {"below80": rate((trig == "W") & (ep < 80)), "80plus": rate((trig == "W") & (ep >= 80))}
            r["modhr_below80_pct"] = round(100 * float((x.kind.isin(["brown", "high"]) & (ep < 80)).sum() /
                                                 max(1, x.kind.isin(["brown", "high"]).sum())), 1)
        x["season"] = [_season(cfg, d) for d in x.date]
        r["by_season"] = {s: {"modhr": rate((x.season == s) & x.kind.isin(["brown", "high"])),
                              "base": rate(x.season == s)} for s in ("winter", "spring", "summer", "fall")}
        r["by_psa"] = {p: {"modhr": rate((x.psa == p) & x.kind.isin(["brown", "high"])), "base": rate(x.psa == p)}
                       for p in SW_PSAS}
        res[name] = r
    return res


def cmd_history(a):
    """docs/history.json: every PSA-day's automated forecast at each lead, the published 7-Day, what happened,
    and how much the human adjustments add (or take away)."""
    cfg = json.load(open(a.config))
    D = a.days
    today = datetime.now(timezone.utc).astimezone(MST).date()
    ol, off = _read_daily("outlook", D + 10), _read_daily("official", D + 10)
    obs, wx, fi = _read_daily("obs", D + 10), _read_daily("wxobs", D + 10), _read_daily("fires", D + 10)
    if ol.empty:
        sys.exit("No forecast archive yet.")
    # automated: the morning run of each issue day (the one SWCC's issued product is built alongside), pm when no am
    ol = ol.sort_values("run").drop_duplicates(["issued", "date", "psa"], keep="first")
    ol["lvl"] = ol.category.map(CATLVL)
    off = off.copy() if not off.empty else pd.DataFrame(columns=["issued", "date", "lead", "psa", "category", "trigger"])
    off["lvl"] = off.category.map(CATLVL)
    # observed: PSA-average observed ERC -> category with the SWCC breakpoints; critical wind; fires that started
    ob = pd.DataFrame(columns=["psa", "date"])
    if not obs.empty and "erc" in obs:
        ob = obs[obs.date < today.isoformat()].groupby(["psa", "date"]).agg(erc=("erc", "mean")).reset_index()
        ob["erc_pct"] = [erc_pct(cfg, p, e) for p, e in zip(ob.psa, ob.erc)]
        ob["obs"] = [None if pc is None else 1 if pc < cfg["erc_low_pct"] else 2 if pc < cfg["erc_mod_pct"] else 3 for pc in ob.erc_pct]
    if not wx.empty:
        w = _obs_wind_crit(wx[wx.date < today.isoformat()], cfg)[["psa", "date", "wcrit"]]
        ob = ob.merge(w, on=["psa", "date"], how="outer")
        ar = _area_obs(wx[wx.date < today.isoformat()])
        if not ar.empty:
            ar = ar[["psa", "date"] + [v for v in OBS_AREA if v in ar]].rename(columns={v: "o_" + v for v in OBS_AREA})
            ob = ob.merge(ar, on=["psa", "date"], how="outer")
    if not fi.empty and "sig" in fi:
        st = fi[fi.sig.astype(str).str.lower() == "true"].dropna(subset=["discovered"]).drop_duplicates("id")
        st = st.groupby(["psa", "discovered"]).agg(sig_starts=("id", "count"), sig_names=("name", lambda x: ", ".join(map(str, x)))).reset_index()
        ob = ob.merge(st.rename(columns={"discovered": "date"}), on=["psa", "date"], how="outer")
    # pairs: automated and published for the same issue day, target day and PSA
    pr = ol.merge(off[["issued", "date", "psa", "lvl", "trigger"]].rename(columns={"lvl": "pub", "trigger": "pub_trig"}),
                  on=["issued", "date", "psa"], how="left").rename(columns={"lvl": "auto"})
    pr = pr.merge(ob[[c for c in ("psa", "date", "obs", "wcrit") if c in ob]], on=["psa", "date"], how="left")
    both = pr.dropna(subset=["auto", "pub"])
    skill = {"by_lead": {}, "by_psa": {}, "rolling": [], "adjust": {}, "wind": {}}
    for L in range(7):
        d = both[both.lead == L]
        skill["by_lead"][str(L)] = {"auto": _cmp(d, "auto"), "pub": _cmp(d, "pub")}
    for p in SW_PSAS:
        d = both[(both.psa == p) & both.lead.between(1, 3)]
        skill["by_psa"][p] = {"auto": _cmp(d, "auto"), "pub": _cmp(d, "pub")}
    v = both[both.lead.between(1, 3)].dropna(subset=["obs"])
    if len(v):
        daily = v.assign(a=(v.auto == v.obs).astype(float), b=(v.pub == v.obs).astype(float)).groupby("date")[["a", "b"]].agg(["sum", "count"])
        dates = sorted(daily.index)
        for i, d in enumerate(dates):
            win = [x for x in dates[max(0, i - 29):i + 1]]
            sub = daily.loc[win]
            na, nb = sub[("a", "count")].sum(), sub[("b", "count")].sum()
            skill["rolling"].append({"date": d, "auto": round(100 * sub[("a", "sum")].sum() / na) if na else None,
                                     "pub": round(100 * sub[("b", "sum")].sum() / nb) if nb else None, "n": int(na)})
        ch = v[v.auto != v.pub]
        better = (ch.pub - ch.obs).abs() < (ch.auto - ch.obs).abs()
        worse = (ch.pub - ch.obs).abs() > (ch.auto - ch.obs).abs()
        for lab, m in (("raised", ch.pub > ch.auto), ("lowered", ch.pub < ch.auto)):
            skill["adjust"][lab] = {"n": int(m.sum()), "better": int((m & better).sum()), "worse": int((m & worse).sum()),
                                    "same": int((m & ~better & ~worse).sum())}
        skill["adjust"]["changed_pct"] = round(100 * len(ch) / len(v))
    if "wcrit" in both:
        t = both[both.lead.between(0, 2)].dropna(subset=["wcrit"])
        if len(t):
            wc = t.wcrit.astype(bool)
            for lab, col, codes in (("auto", "trigger", ("W",)), ("pub", "pub_trig", ("W", "H"))):
                is_w = t[col].fillna("").astype(str).isin(codes)
                skill["wind"][lab] = {"issued": int(is_w.sum()), "hits": int((is_w & wc).sum()), "observed": int(wc.sum())}
    # per PSA, the most recent target days: every lead of both forecasts, plus what happened
    keep = sorted(set(pr.date))[-a.table_days:]
    rows = {}
    pubm = off.set_index(["psa", "date", "lead"]) if not off.empty else None
    obm = ob.set_index(["psa", "date"]) if not ob.empty else None
    num = lambda x: None if x is None or (isinstance(x, float) and np.isnan(x)) else (round(float(x), 2) if isinstance(x, (float, np.floating)) else x)
    cols = [c for c in ("p_fire", "erc", "erc_pct", "bi_pct", "wind", "td", "gust", "minrh", "tmax", "qpf", "thunder", "dlp", "fire_demand", "res_stress", "override") if c in ol]
    for p in SW_PSAS:
        sub = ol[(ol.psa == p) & ol.date.isin(keep)]
        out = []
        for d in keep:
            a_ = sub[sub.date == d]
            if a_.empty:
                continue
            auto = {str(int(r.lead)): {"c": r.category, "t": r.trigger if isinstance(r.trigger, str) else None,
                                       "i": r.issued, "r": r.run, **{c: num(getattr(r, c)) for c in cols}} for r in a_.itertuples()}
            pub = {}
            if pubm is not None:
                for L in range(7):
                    if (p, d, L) in pubm.index:
                        r = pubm.loc[(p, d, L)]
                        r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
                        pub[str(L)] = {"c": r.category, "t": r.trigger if isinstance(r.trigger, str) else None}
            o = {}
            if obm is not None and (p, d) in obm.index:
                r = obm.loc[(p, d)]
                r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
                o = {k: num(r[k]) for k in ("erc", "erc_pct", "obs", "wcrit", "sig_starts", "sig_names", "o_gust", "o_wind", "o_minrh",
                                            "o_tmax", "o_td", "o_precip") if k in r and not pd.isna(r[k])}
                if "wcrit" in o:
                    o["wcrit"] = bool(o["wcrit"])
            out.append({"date": d, "auto": auto, "pub": pub, "obs": o})
        rows[p] = out
    _issue_files(a, ob, today)
    fire_skill = _fire_skill(cfg, ol, off, fi, today)
    disagree = _disagreements(pr, _fire_days(fi, cfg, today))
    calibration = _learn_chance(cfg, ol, fi, today)
    js = {"updated": datetime.now(timezone.utc).astimezone(MST).strftime("%Y-%m-%d %H:%M MST"),
          "archive_days": D, "fire": fire_skill, "disagree": disagree, "calibration": calibration, "pairs": int(len(both)), "verified": int(both.obs.notna().sum()) if "obs" in both else 0,
          "first_published": str(off.issued.min()) if len(off) else None, "skill": skill, "psas": rows}
    json.dump(js, open(a.out, "w"), separators=(",", ":"), default=str)
    print(f"Wrote {a.out}: {js['pairs']} automated/published pairs, {js['verified']} with observed fuels")


# ------------------------------------------------------------------ verification
def _rng(x, step):
    """A rounded range around x, e.g. 3.4 -> '2-4'."""
    lo, hi = int(np.floor(abs(x) - step / 2)), int(np.ceil(abs(x) + step / 2))
    return f"{max(lo, 0)}-{hi}" if hi > max(lo, 0) else f"about {round(abs(x))}"


def _stats(err):
    err = np.asarray(err, float)
    err = err[np.isfinite(err)]
    if not len(err):
        return None
    return {"mae": round(float(np.mean(np.abs(err))), 2), "bias": round(float(np.mean(err)), 2), "n": int(len(err))}


def _cat_level(c):
    return {"nodata": None, "green": 1, "yellow": 2, "brown": 3}.get(c)


def qc_against_models(obs, mf, cfg):
    """Last check before scoring: a reading far outside every model's forecast (days 1-3) at a station with
    no close neighbors is not scored. Readings that neighbors agree with were already kept by the FEMS step."""
    c = _qc_cfg(cfg)
    res = {"n": 0, "flags": []}
    if obs.empty or mf is None or mf.empty:
        return obs, res
    m = mf[(mf.model != "BLEND") & mf.lead.between(1, 3)]
    nb = obs["qc_nb"] if "qc_nb" in obs else pd.Series(0, index=obs.index)
    for v, marg in c["qc_model_margin"].items():
        fc = VERIFY_VARS.get(v, (None,))[0]
        if fc not in m or v not in obs:
            continue
        env = m.groupby(["psa", "date"])[fc].agg(["min", "max", "count"]).reset_index()
        env = env[env["count"] >= 2]
        x = obs[["psa", "date", "station", v]].reset_index().merge(env, on=["psa", "date"])
        x = x[(nb.reindex(x["index"]).fillna(0).values < c["qc_buddy_min"])]
        out = x[(x[v] > x["max"] + marg) | (x[v] < x["min"] - marg)]
        for r in out.itertuples():
            obs.loc[r.index, v] = np.nan
            res["flags"].append({"station": str(r.station), "psa": r.psa, "date": r.date, "var": v, "value": round(float(getattr(r, v)), 1),
                                 "reason": f"outside every model ({r.min:.0f} to {r.max:.0f}) by more than {marg}"})
    res["n"] = len(res["flags"])
    return obs, res


def _wind_obs(obs, wx, cfg):
    """Observed critical wind/RH per PSA-day: from every RAWS and ASOS/AWOS when available, else the SIG stations."""
    if wx is not None and not wx.empty:
        return _obs_wind_crit(wx, cfg)[["psa", "date", "wcrit"]]
    sw = obs.assign(wcrit=((obs.gust >= cfg["wind_gust_mph"]) | (obs.wind >= cfg["wind_sustained_mph"]))
                    & (obs.minrh <= cfg["wind_rh_max"]))
    return sw.groupby(["psa", "date"]).wcrit.any().reset_index()


def cmd_verify(a):
    """Score past forecasts against observations; write docs/verification.json (stats, model weights,
    bias corrections, notes). The blend reads the weights and corrections."""
    cfg = json.load(open(a.config))
    W, min_n = a.window, a.min_n
    now = datetime.now(timezone.utc)
    obs, mf = _read_daily("obs", W + 10), _read_daily("models", W + 10)
    nf, ol, fi = _read_daily("nfdrs", W + 10), _read_daily("outlook", W + 10), _read_daily("fires", W + 40)
    off = _read_daily("official", W + 10)
    wx = _read_daily("wxobs", W + 10)
    today_s = now.astimezone(MST).date().isoformat()
    if not wx.empty:     # today's summary is still incomplete, so it is not scored until tomorrow
        wx = wx[(wx.date >= (now.astimezone(MST).date() - timedelta(days=W)).isoformat()) & (wx.date < today_s)]
    out = {"updated": now.strftime("%Y-%m-%dT%H:%MZ"), "window_days": W, "vars": {}, "weights": {}, "bias": {},
           "nfdrs": {}, "categories": {}, "wind_trigger": {}, "fires": {}, "stations": {}, "official": {}, "area": {}, "bias_area": {},
           "network": {}, "notes": []}
    notes = out["notes"]
    cut = (now.astimezone(MST).date() - timedelta(days=W)).isoformat()
    po = pd.DataFrame()
    if not obs.empty:
        obs = obs[(obs.date >= cut) & (obs.date < today_s)].copy()
        obs, out["qc"] = qc_against_models(obs, mf, cfg)
        if out["qc"]["n"]:
            notes.append(f"{out['qc']['n']} station reading(s) were left out of scoring because they sat far outside every "
                         f"model with no nearby station to back them up; see the data checks on the page.")
        cols = [c for c in ("tmax", "minrh", "td", "precip", "wind", "gust", "erc", "bi", "vpd") if c in obs]
        po = obs.groupby(["psa", "date"])[cols].mean().reset_index()

    # ---- weather: every model and the blend at the SIG stations
    if not mf.empty and not po.empty:
        mf = mf[mf.date >= cut].sort_values("run").drop_duplicates(["issued", "date", "psa", "model"], keep="first")
        m = mf[[c for c in mf.columns if c not in po.columns or c in ("psa", "date")]].merge(po, on=["psa", "date"], how="inner")
        m = m[m.lead >= 1]
        for var, (fc, oc, unit, _) in VERIFY_VARS.items():
            if fc not in m or oc not in m:
                continue
            d = m[["lead", "psa", "model", fc, oc]].dropna()
            if d.empty:
                continue
            d = d.assign(err=d[fc] - d[oc])
            v = {"unit": unit, "blend": {}, "models": {}, "psa_bias": {}}
            bl = d[d.model == "BLEND"]
            for ld, grp in bl.groupby("lead"):
                v["blend"][str(int(ld))] = _stats(grp.err)
            short = d[d.lead <= 3]
            for mdl, grp in short.groupby("model"):
                v["models"][mdl] = _stats(grp.err)
            for p, grp in short[short.model == "BLEND"].groupby("psa"):
                v["psa_bias"][p] = _stats(grp.err)
            out["vars"][var] = v
            if var == "qpf":
                continue
            ok = {k: x for k, x in v["models"].items() if k != "BLEND" and x and x["n"] >= min_n and x["mae"] > 0}
            if len(ok) >= 2:
                inv = {k: 1 / x["mae"] ** 2 for k, x in ok.items()}
                tot = sum(inv.values())
                out["weights"][var] = {k: round(w / tot * len(inv), 3) for k, w in inv.items()}   # mean weight = 1
            cap = VERIFY_CAPS.get(var, 10)
            bb = {}
            for (mdl, p), grp in short[short.model != "BLEND"].groupby(["model", "psa"]):
                if len(grp) >= max(3, min_n // 2):
                    bb.setdefault(mdl, {})[p] = round(float(np.clip(grp.err.mean(), -cap, cap)), 2)
            if bb:
                out["bias"][var] = bb

    # ---- PSA-wide: each model's PSA value against the same statistic over every RAWS and ASOS/AWOS in the PSA
    if not wx.empty and not mf.empty:
        ar = _area_obs(wx)
        out["network"] = {"stations": int(wx.station.nunique()), "raws": int(wx[wx.net == "RAWS"].station.nunique()),
                          "asos": int(wx[wx.net == "ASOS"].station.nunique()), "days": int(wx.date.nunique())}
        mm = mf.merge(ar, on=["psa", "date"], suffixes=("", "_obs"))
        mm = mm[mm.lead >= 1]
        for v, (how, fc) in OBS_AREA.items():
            oc = v + "_obs" if v in mf.columns else v
            if fc not in mf.columns or oc not in mm:
                continue
            d = mm[["lead", "psa", "model", fc, oc]].dropna()
            if d.empty:
                continue
            d = d.assign(err=d[fc] - d[oc])
            av = {"unit": VERIFY_VARS.get(v if v != "precip" else "qpf", (None, None, ""))[2], "how": how,
                  "blend": {str(int(l)): _stats(g.err) for l, g in d[d.model == "BLEND"].groupby("lead")},
                  "models": {m: _stats(g.err) for m, g in d[d.lead <= 3].groupby("model")}}
            out["area"][v] = av
            if v in VERIFY_CAPS:
                cap = VERIFY_CAPS[v]
                bb = {}
                for (mdl, p), g in d[(d.lead <= 3) & (d.model != "BLEND")].groupby(["model", "psa"]):
                    if len(g) >= max(3, min_n // 2):
                        bb.setdefault(mdl, {})[p] = round(float(np.clip(g.err.mean(), -cap, cap)), 2)
                if bb:
                    out["bias_area"][v] = bb

    # ---- FEMS NFDRS ERC forecasts vs observed ERC
    if not nf.empty and not po.empty and "erc" in po:
        d = nf[nf.date >= cut].merge(po[["psa", "date", "erc"]].rename(columns={"erc": "obs_erc"}), on=["psa", "date"])
        d = d.dropna(subset=["erc", "obs_erc"])
        if not d.empty:
            d = d.assign(err=d.erc - d.obs_erc)
            out["nfdrs"] = {"erc": {str(int(l)): _stats(g.err) for l, g in d.groupby("lead")},
                            "psa_bias_late": {p: _stats(g.err) for p, g in d[d.lead >= 5].groupby("psa")}}

    # ---- categories vs observed ERC percentile, and the wind trigger vs station obs
    if not ol.empty and not po.empty and "erc" in po:
        o = po[["psa", "date", "erc"]].dropna().copy()
        o["obs_cat"] = [1 if (pc := erc_pct(cfg, p, e)) is None or pc < cfg["erc_low_pct"] else 2 if pc < cfg["erc_mod_pct"] else 3
                        for p, e in zip(o.psa, o.erc)]
        c = ol[(ol.date >= cut) & (ol.lead >= 1)].sort_values("run").drop_duplicates(["issued", "date", "psa"])
        c = c.merge(o, on=["psa", "date"])
        c["fc_cat"] = c.category.map(_cat_level)
        c = c.dropna(subset=["fc_cat"])
        if len(c):
            diff = c.fc_cat - c.obs_cat
            out["categories"] = {"n": int(len(c)), "exact": round(float((diff == 0).mean() * 100)),
                                 "within_one": round(float((diff.abs() <= 1).mean() * 100)),
                                 "too_low": round(float((diff < 0).mean() * 100)), "too_high": round(float((diff > 0).mean() * 100)),
                                 "by_lead": {str(int(l)): round(float((g.fc_cat == g.obs_cat).mean() * 100))
                                             for l, g in c.assign(fc_cat=c.fc_cat).groupby("lead")}}
        if {"gust", "minrh"} <= set(obs.columns) or not wx.empty:
            ow = _wind_obs(obs, wx, cfg)
            t = ol[(ol.date >= cut) & (ol.lead.between(1, 3))].sort_values("run").drop_duplicates(["issued", "date", "psa"])
            t = t.merge(ow, on=["psa", "date"])
            if len(t):
                fw = t.trigger.fillna("").astype(str).str.contains("W")
                hits, obs_n, fc_n = int((fw & t.wcrit).sum()), int(t.wcrit.sum()), int(fw.sum())
                out["wind_trigger"] = {"observed": obs_n, "forecast": fc_n, "hits": hits,
                                       "pod": round(hits / obs_n * 100) if obs_n else None,
                                       "far": round((fc_n - hits) / fc_n * 100) if fc_n else None}

    # ---- large fires vs the risk we had out for that day
    if not fi.empty and not ol.empty:
        big = fi[fi.sig.astype(str).str.lower() == "true"].dropna(subset=["discovered"]).drop_duplicates("id")
        big = big[big.discovered >= cut]
        rows = []
        for _, f in big.iterrows():
            q = ol[(ol.psa == f.psa) & (ol.date == f.discovered) & (ol.lead.between(1, 3))]
            if q.empty:
                continue
            r = q.sort_values("lead").iloc[0]
            rows.append({"name": f["name"], "psa": f.psa, "date": f.discovered, "acres": int(f.acres),
                         "category": r.category, "trigger": None if pd.isna(r.trigger) else r.trigger, "lead": int(r.lead)})
        if rows:
            n = len(rows)
            out["fires"] = {"n": n, "fires": rows,
                            "low_or_higher": sum(1 for r in rows if r["category"] in ("yellow", "brown") or r["trigger"]),
                            "moderate_or_trigger": sum(1 for r in rows if r["category"] == "brown" or r["trigger"])}

    # ---- published 7-Day (SWCC) vs the automated forecast, both against what happened
    if not off.empty and not ol.empty and not po.empty and "erc" in po:
        o = po[["psa", "date", "erc"]].dropna().copy()
        o["obs_cat"] = [1 if (pc := erc_pct(cfg, p, e)) is None or pc < cfg["erc_low_pct"] else 2 if pc < cfg["erc_mod_pct"] else 3
                        for p, e in zip(o.psa, o.erc)]
        auto = ol.sort_values("run").drop_duplicates(["issued", "date", "psa"], keep="first")   # same-morning automated call
        x = off[(off.date >= cut)].merge(auto[["issued", "date", "psa", "category", "trigger"]],
                                         on=["issued", "date", "psa"], suffixes=("_pub", "_auto"))
        x = x.merge(o, on=["psa", "date"], how="left")
        lvl = lambda c: {"green": 1, "yellow": 2, "brown": 3, "high": 3}.get(c)
        x["pub"], x["aut"] = x.category_pub.map(lvl), x.category_auto.map(lvl)
        x = x.dropna(subset=["pub", "aut"])
        if len(x):
            tp = x.trigger_pub.fillna("").astype(str).str.len() > 0
            ta = x.trigger_auto.fillna("").astype(str).str.len() > 0
            v = x.dropna(subset=["obs_cat"])
            res = {"n": int(len(x)), "agree": round(float(((x.pub == x.aut) & (tp == ta)).mean() * 100)),
                   "raised": int(((x.pub > x.aut) | (tp & ~ta)).sum()), "lowered": int(((x.pub < x.aut) | (~tp & ta)).sum())}
            if len(v):
                res["verified_n"] = int(len(v))
                res["pub_exact"] = round(float((v.pub == v.obs_cat).mean() * 100))
                res["auto_exact"] = round(float((v.aut == v.obs_cat).mean() * 100))
                ch = v[v.pub != v.aut]
                if len(ch):
                    better = int(((ch.pub - ch.obs_cat).abs() < (ch.aut - ch.obs_cat).abs()).sum())
                    worse = int(((ch.pub - ch.obs_cat).abs() > (ch.aut - ch.obs_cat).abs()).sum())
                    res["changes"] = {"n": int(len(ch)), "better": better, "worse": worse, "same": int(len(ch)) - better - worse,
                                      "raised_better": int(((ch.pub > ch.aut) & ((ch.pub - ch.obs_cat).abs() < (ch.aut - ch.obs_cat).abs())).sum()),
                                      "raised_n": int((ch.pub > ch.aut).sum()),
                                      "lowered_better": int(((ch.pub < ch.aut) & ((ch.pub - ch.obs_cat).abs() < (ch.aut - ch.obs_cat).abs())).sum()),
                                      "lowered_n": int((ch.pub < ch.aut).sum())}
            # High Risk triggers against observed critical wind/RH (lead 0-2)
            if {"gust", "minrh"} <= set(obs.columns) or not wx.empty:
                ow = _wind_obs(obs, wx, cfg)
                t = x[x.lead <= 2].merge(ow, on=["psa", "date"])
                if len(t):
                    pw = t.trigger_pub.fillna("").astype(str).isin(["W", "H"])
                    aw = t.trigger_auto.fillna("").astype(str) == "W"
                    res["wind"] = {"observed": int(t.wcrit.sum()),
                                   "pub_hits": int((pw & t.wcrit).sum()), "pub_issued": int(pw.sum()),
                                   "auto_hits": int((aw & t.wcrit).sum()), "auto_issued": int(aw.sum())}
            # significant fires: what each forecast had out for the start day
            if not fi.empty:
                big = fi[fi.sig.astype(str).str.lower() == "true"].dropna(subset=["discovered"]).drop_duplicates("id")
                big = big[big.discovered >= cut]
                fx = big.merge(x[x.lead.between(1, 3)].sort_values("lead").drop_duplicates(["psa", "date"]),
                               left_on=["psa", "discovered"], right_on=["psa", "date"])
                if len(fx):
                    up = lambda c, t: (c >= 2) | (t.fillna("").astype(str).str.len() > 0)
                    res["fires"] = {"n": int(len(fx)), "pub_low_plus": int(up(fx.pub, fx.trigger_pub).sum()),
                                    "auto_low_plus": int(up(fx.aut, fx.trigger_auto).sum())}
            out["official"] = res

    # ---- station reporting
    if os.path.exists(a.discovered) and not obs.empty:
        st = json.load(open(a.discovered))
        ndays = obs.date.nunique()
        for p in SW_PSAS:
            for x in st.get(p, []):
                got = obs[(obs.station.astype(str) == x["id"]) & obs.erc.notna()].date.nunique() if "erc" in obs else 0
                out["stations"].setdefault(p, []).append({"id": x["id"], "name": x.get("name"),
                                                         "reporting": round(got / ndays * 100) if ndays else None})

    # ---- plain-language notes on what would make the forecast better
    V = out["vars"]
    if not V:
        notes.append("Verification starts once forecasts and station observations have been saved for a few days; "
                     "the first numbers show up after about a week.")
    for var, v in V.items():
        if var == "qpf":
            continue
        ms = {k: x for k, x in v["models"].items() if k != "BLEND" and x and x["n"] >= min_n}
        b = v["models"].get("BLEND")
        if len(ms) >= 2:
            best = min(ms, key=lambda k: ms[k]["mae"])
            worst = max(ms, key=lambda k: ms[k]["mae"])
            if best != worst and ms[worst]["mae"] >= 1.2 * ms[best]["mae"]:
                notes.append(f"{best} has handled {VAR_NAME[var]} best over the last {W} days and {worst} the worst; "
                             f"the blend now leans on the better performers.")
        if b and b["n"] >= min_n:
            step = {"tmax": 2, "minrh": 2, "wind": 2, "gust": 3, "td": 2}.get(var, 2)
            if abs(b["bias"]) >= step:
                d = "high" if b["bias"] > 0 else "low"
                notes.append(f"Blended {VAR_NAME[var]} at the stations have run {_rng(b['bias'], step)} {v['unit']} too {d} "
                             f"for days 1-3; each model's bias is now removed before blending.")
        worst_psa = sorted(((p, x) for p, x in v.get("psa_bias", {}).items() if x and x["n"] >= min_n),
                           key=lambda t: -abs(t[1]["bias"]))[:1]
        for p, x in worst_psa:
            if var in ("gust", "minrh") and abs(x["bias"]) >= {"gust": 6, "minrh": 5}[var]:
                notes.append(f"{VAR_NAME[var].capitalize()} in {p} are off the most ({'too high' if x['bias'] > 0 else 'too low'}). "
                             f"The stations there may sit in more or less sheltered spots than the model grid; "
                             f"local knowledge or an added station would help.")
    e = out["nfdrs"].get("erc") if out["nfdrs"] else None
    if e:
        late = [x for k, x in e.items() if int(k) >= 5 and x]
        if late and sum(x["n"] for x in late) >= min_n:
            bias = np.average([x["bias"] for x in late], weights=[x["n"] for x in late])
            if abs(bias) >= 2:
                notes.append(f"FEMS ERC forecasts for days 5-7 have run {_rng(bias, 2)} points too {'high' if bias > 0 else 'low'}, "
                             f"so late-period dryness is likely {'overstated' if bias > 0 else 'understated'}.")
    cat = out["categories"]
    if cat and cat["n"] >= min_n:
        if cat["too_low"] >= 20:
            notes.append(f"About {cat['too_low']}% of forecast colors came in lower than the observed fuel dryness; "
                         f"the ERC thresholds or the rain rules may be too generous.")
        elif cat["too_high"] >= 20:
            notes.append(f"About {cat['too_high']}% of forecast colors came in higher than the observed fuel dryness.")
    wt = out["wind_trigger"]
    if wt and wt.get("observed", 0) >= 3 and wt.get("pod") is not None and wt["pod"] < 50:
        notes.append("Fewer than half of the observed critical wind/RH days had a W trigger out 1-3 days ahead; "
                     "the gust or RH thresholds may be too strict for station winds.")
    fr = out["fires"]
    if fr and fr["n"] >= 3 and fr["low_or_higher"] / fr["n"] < 0.6:
        notes.append(f"Only {fr['low_or_higher']} of {fr['n']} significant fires started on days rated low risk or higher.")
    nw = out.get("network") or {}
    if nw.get("stations"):
        g = (out.get("area") or {}).get("gust", {}).get("blend", {}).get("1")
        r = (out.get("area") or {}).get("minrh", {}).get("blend", {}).get("1")
        txt = f"PSA-wide winds, humidity and temperatures are now also scored against {nw['stations']} stations ({nw['raws']} RAWS, {nw['asos']} ASOS/AWOS)"
        if g and r and g["n"] >= min_n:
            txt += (f"; day-1 PSA gusts have run {_rng(g['bias'], 3)} mph {'high' if g['bias'] > 0 else 'low'} and minimum RH "
                    f"{_rng(r['bias'], 3)}% {'high' if r['bias'] > 0 else 'low'} against them")
        notes.append(txt + ".")
    of = out.get("official") or {}
    if of.get("verified_n", 0) >= min_n:
        a_, b_ = of["pub_exact"], of["auto_exact"]
        notes.append(f"The published 7-Day matched observed fuel dryness {a_}% of the time and the automated forecast {b_}%"
                     + (" - your adjustments are adding skill." if a_ > b_ + 3 else
                        " - the automated forecast has been verifying better; check the ERC thresholds you work from."
                        if b_ > a_ + 3 else " - about even."))
        chg = of.get("changes")
        if chg and chg["n"] >= 5:
            if chg["raised_n"] >= 3:
                notes.append(f"When you raised the automated call, it verified better {chg['raised_better']} of "
                             f"{chg['raised_n']} times.")
            if chg["lowered_n"] >= 3:
                notes.append(f"When you lowered it, it verified better {chg['lowered_better']} of {chg['lowered_n']} times.")
    elif of.get("n"):
        notes.append(f"{of['n']} published 7-Day PSA-days are saved so far; the comparison with the automated forecast "
                     f"fills in once fuels have been observed for them.")
    for p, lst in out["stations"].items():
        for x in lst:
            if x["reporting"] is not None and x["reporting"] < 70:
                notes.append(f"{x['name']} ({p}) reported ERC on only {x['reporting']}% of days; a backup station would "
                             f"steady the {p} average.")
    for p in SW_PSAS:
        if len(out["stations"].get(p, [])) == 1:
            notes.append(f"{p} averages a single station, so one bad reading moves the whole PSA.")
    json.dump(out, open(a.out, "w"), indent=1, default=str)
    print(f"Wrote {a.out}: {len(V)} variables, {len(out['notes'])} notes")


def _weighted_median(vals, wts):
    o = np.argsort(vals)
    v, w = np.asarray(vals)[o], np.asarray(wts)[o]
    c = np.cumsum(w)
    return float(v[np.searchsorted(c, c[-1] / 2)])


def cmd_climo_check(a):
    """Decide whether the FEMS climatology must be rebuilt; writes run=1/why=... for GitHub Actions."""
    why = None
    if a.force:
        why = "rebuild requested"
    elif not os.path.exists(a.climo) or os.path.getsize(a.climo) == 0:
        why = "missing"
    else:
        d = json.load(open(a.climo))
        try:
            age = (datetime.now(timezone.utc).date() - datetime.fromisoformat(d.get("created", "2000-01-01")).date()).days
        except ValueError:
            age = 9999
        if age > 365:
            why = "older than a year"
        elif not any(isinstance(v, dict) and "normals" in v for v in d.values()):
            why = "no normals yet"
        elif d.get("psa_hash") != _station_cfg_hash(a):
            why = "PSA boundaries or station lists changed"
        elif not any(isinstance(v, dict) and "vpd" in (v.get("normals") or {}) for v in d.values()):
            why = "no VPD normals yet"
    print(f"Climatology: {'rebuild needed - ' + why if why else 'current'}")
    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a") as fh:
            fh.write(f"run={'1' if why else ''}\nwhy={why or 'current'}\n")


def cmd_blend(a):
    cfg = json.load(open(a.config))
    # Temperatures from the FEMS climatology fill any PSA you have not set by hand
    climo = json.load(open(a.climo)) if os.path.exists(a.climo) else {}
    for p in SW_PSAS:
        t = (climo.get(p) or {}).get("tmax") or {}
        pc = cfg["psas"].setdefault(p, {})
        if pc.get("hot_day_f") is None and t.get("hot_day"):
            pc["hot_day_f"] = t["hot_day"]
        if pc.get("peak_tmax_f") is None and t.get("much_above"):
            pc["peak_tmax_f"] = t["much_above"]
    parts = [pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.partials, "*.csv")))]
    now = datetime.now(timezone.utc)
    ver = json.load(open(a.verification)) if os.path.exists(a.verification) else {}
    method = "Median of available models per PSA-day; spread = model min/max."
    if parts:
        allm = pd.concat(parts, ignore_index=True)
        for f in FIELDS:
            if f not in allm:
                allm[f] = np.nan
        allm["date"] = pd.to_datetime(allm["date"]).dt.date
        days = [now.astimezone(MST).date() + timedelta(days=i) for i in range(7)]
        used = allm.groupby("model")["init"].first().reset_index().to_dict("records")
        # keep the uncorrected values for the verification archive (bias is measured on raw model output)
        ARCH = ["st_tmax", "st_minrh", "st_wind", "st_gust", "st_qpf", "st_td", "wind", "gust", "minrh", "tmax", "td", "qpf"]
        raw_arch = allm[["psa", "date", "model"] + [c for c in ARCH if c in allm]].copy()
        # remove each model's verified bias (per PSA) before blending
        corr = [v for v in cfg.get("verify_correct", ["tmax", "minrh", "wind", "gust", "td"])
                if v in ver.get("bias", {}) or v in ver.get("bias_area", {})]
        for var in corr:
            area = ver.get("bias_area", {}).get(var, {})
            for mdl, by in ver.get("bias", {}).get(var, {}).items():
                for p, b in by.items():
                    m = (allm.model == mdl) & (allm.psa == p)
                    for f in VERIFY_VARS[var][3]:
                        if f.startswith("st_") or not area:      # PSA-wide fields use the all-station bias when there is one
                            allm.loc[m, f] = allm.loc[m, f] - b
            for mdl, by in area.items():
                for p, b in by.items():
                    m = (allm.model == mdl) & (allm.psa == p)
                    allm.loc[m, var] = allm.loc[m, var] - b
            if var == "minrh":
                for f in ("minrh", "st_minrh"):
                    allm[f] = allm[f].clip(1, 100)
        allm["vpd"] = vpd_kpa(allm["st_tmax"], allm["st_minrh"])
        wts = {f: ver.get("weights", {}).get(var) for var, (_, _, _, fl) in VERIFY_VARS.items() for f in fl}
        if corr or any(wts.values()):
            method = ("Skill-weighted median of available models per PSA-day, after removing each model's recent bias "
                      "at the SIG stations; spread = model min/max.")
        r = lambda x, n=1: None if x is None or pd.isna(x) else round(float(x), n)
        psas = {}
        for psa in SW_PSAS:
            rec = {f: [] for f in FIELDS}
            rec["spread"] = {f: [] for f in FIELDS}
            rec["members"] = {}
            sub = allm[allm.psa == psa]
            for i, d in enumerate(days):
                day = sub[sub.date == d]
                for f in FIELDS:
                    dd = day[["model", f]].dropna()
                    v = dd[f]
                    nd = 2 if f in ("qpf", "qpf90", "st_qpf", "vpd") else 1
                    w = wts.get(f)
                    if len(v) and w:
                        val = _weighted_median(v.values, [w.get(mm, 1.0) for mm in dd.model])
                    else:
                        val = v.median() if len(v) else None
                    rec[f].append(r(val, nd) if len(v) else None)
                    rec["spread"][f].append([r(v.min(), nd), r(v.max(), nd)] if len(v) else None)
                for _, row in day.iterrows():
                    m = rec["members"].setdefault(row.model, {f: [None] * 7 for f in FIELDS})
                    for f in FIELDS:
                        m[f][i] = r(row[f], 2)
            psas[psa] = rec
        days = [d.isoformat() for d in days]
        # save every model's and the blend's station-point forecasts for verification
        issued, run = _run_tag(now)
        cols = [c for c in ARCH if c in raw_arch]
        arch = raw_arch
        bl = [{"psa": p, "date": datetime.fromisoformat(d).date(), "model": "BLEND",
               **{c: psas[p][c][i] for c in cols}} for p in SW_PSAS for i, d in enumerate(days)]
        arch = pd.concat([arch, pd.DataFrame(bl)], ignore_index=True)
        arch["date"] = arch["date"].astype(str)
        arch["lead"] = [(datetime.fromisoformat(d).date() - datetime.fromisoformat(issued).date()).days for d in arch.date]
        arch.insert(0, "run", run)
        arch.insert(0, "issued", issued)
        arch["file"] = f"{issued}_{run}"
        _write_daily("models", arch[arch.lead >= 0].round(2), "file")
    elif os.path.exists(a.reuse):
        prev = json.load(open(a.reuse))
        days, psas, used = prev["days"], prev["psas"], prev["run"]["models"]
        print("No partials; reusing previous model blend.")
    else:
        days = [(now.astimezone(MST).date() + timedelta(days=i)).isoformat() for i in range(7)]
        psas, used = {p: {} for p in SW_PSAS}, []

    # fuels + fire on the ground
    fuel_fields = (["erc", "bi", "bi_pct", "fires"] + [f for f in FEMS_FIELDS if f not in ("erc", "bi")]
                   + ["n_stations", "source", "fems_vpd", "obs_tmax", "obs_minrh", "obs_td", "obs_precip", "obs_wind", "obs_gust"])
    for p in SW_PSAS:
        for f in fuel_fields:
            psas[p][f] = [None] * 7
    hist = {p: {} for p in SW_PSAS}            # past observed station averages, for hot/dry and monsoon trends
    # 1) FEMS NFDRS (observed + forecast), 2) manual data/fuels.csv overrides it
    if os.path.exists(a.fems) and os.path.getsize(a.fems) > 0:
        fe = pd.read_csv(a.fems)
        if "vpd" in fe:
            fe = fe.rename(columns={"vpd": "fems_vpd"})
        for _, row in fe.iterrows():
            p, d = str(row["psa"]).upper(), str(row["date"])[:10]
            if p in hist:
                hist[p][d] = {k: (None if k not in row or pd.isna(row[k]) else float(row[k]))
                              for k in ("obs_tmax", "obs_minrh", "obs_td")}
            if p in psas and d in days:
                for f in fuel_fields:
                    if f in row and not pd.isna(row[f]):
                        psas[p][f][days.index(d)] = row[f] if f == "source" else round(float(row[f]), 2 if f == "fems_vpd" else 1)
        print(f"Merged FEMS NFDRS from {a.fems}")
    # VPD: FEMS station value where observed, otherwise the model forecast at the stations
    for p in SW_PSAS:
        mv = psas[p].get("vpd") or [None] * 7
        psas[p]["vpd_src"] = [None] * 7
        psas[p]["vpd"] = list(mv)
        for i in range(7):
            fv, src = psas[p]["fems_vpd"][i], psas[p]["source"][i]
            if fv is not None and src in ("obs", "mixed"):
                psas[p]["vpd"][i], psas[p]["vpd_src"][i] = fv, "FEMS obs"
            elif mv[i] is not None:
                psas[p]["vpd_src"][i] = "model"
            elif fv is not None:
                psas[p]["vpd"][i], psas[p]["vpd_src"][i] = fv, "FEMS fcst"
    if os.path.exists(a.fuels) and os.path.getsize(a.fuels) > 0:
        fu = pd.read_csv(a.fuels)
        for _, row in fu.iterrows():
            p, d = str(row["psa"]).upper(), str(row["date"])[:10]
            if p in psas and d in days:
                for f in ("erc", "bi_pct", "fires"):
                    if f in row and not pd.isna(row[f]):
                        psas[p][f][days.index(d)] = float(row[f])
                        if f == "erc":
                            psas[p]["source"][days.index(d)] = "manual"

    # FEMS normals for each PSA-day (average of all stations in the PSA, same calendar day, last 10 years)
    for p in SW_PSAS:
        nm = (climo.get(p) or {}).get("normals") or {}
        psas[p]["normal"] = {f: [nm[f][datetime.fromisoformat(d).timetuple().tm_yday - 1] for d in days]
                             for f in FEMS_FIELDS + ["vpd", "tmax", "minrh", "td"] if f in nm}

    # Fires on the ground (WFIGS): count every day; resource demand applies to the first few days
    fires = json.load(open(a.fires)) if os.path.exists(a.fires) else None
    nd = int(cfg.get("fires_raise_days", 3))
    for p in SW_PSAS:
        psas[p]["fire_demand"] = [None] * 7
    if fires:
        for p in SW_PSAS:
            dem = (fires.get("psa_activity") or {}).get(p, {}).get("demand")
            for i in range(7):
                if psas[p]["fires"][i] is None:
                    psas[p]["fires"][i] = fires["counts"].get(p, 0)
                if i < nd:
                    psas[p]["fire_demand"][i] = dem

    # Crews and teams (SWCC spreadsheets): a GACC-wide supporting signal on all 7 days
    resources = json.load(open(a.resources)) if os.path.exists(a.resources) else None
    if resources:
        tm = resources.get("teams") or {}
        g = (fires or {}).get("gacc") or {}
        active = bool(g.get("sig_fires") or tm.get("cimt_committed_sw") or tm.get("t3_committed_sw"))
        nr = int(cfg.get("res_raise_days", 7))
        for p in SW_PSAS:
            psas[p]["res_stress"] = [resources.get("stress", 0) if i < nr else None for i in range(7)]
            psas[p]["res_active"] = [active] * 7

    # Dry lightning potential level per PSA-day from the blended area coverage
    for p in SW_PSAS:
        dlp_psa_levels(psas[p], cfg, hist[p], days,
                       cfg["psas"].get(p, {}).get("hot_day_f") or cfg["hot_day_default_f"])

    for p in SW_PSAS:
        psas[p]["dates"] = list(days)
    if cfg.get("category_method", "chance") == "chance":
        learned = None
        if os.path.exists("docs/history.json"):
            try:
                learned = json.load(open("docs/history.json")).get("calibration")
            except Exception:
                learned = None
        prev = _previous_issuance(*_run_tag(now))
        out = {p: smooth_week([classify_chance(cfg, p, psas[p], i, learned) for i in range(7)], cfg, prev.get(p), days)
               for p in SW_PSAS}
    else:
        out = {p: [classify(cfg, p, psas[p], i) for i in range(7)] for p in SW_PSAS}

    # forecaster overrides win
    if os.path.exists(a.overrides) and os.path.getsize(a.overrides) > 0:
        ov = pd.read_csv(a.overrides, dtype=str).fillna("")
        for _, row in ov.iterrows():
            d = row["date"][:10]
            if d not in days:
                continue
            targets = SW_PSAS if row["psa"].upper() == "ALL" else [row["psa"].upper()]
            for p in targets:
                if p in out:
                    c = out[p][days.index(d)]
                    c["model_call"] = {"category": c["category"], "trigger": c["trigger"]}
                    c["category"] = row["category"] or c["category"]
                    c["trigger"] = row["trigger"] or None
                    c["why"].insert(0, f"Forecaster override: {row.get('note') or 'manual call'}.")
                    c["override"] = True

    issued, run = _run_tag(now)
    gv = lambda p, f, i: (lambda x: None if x is None or (isinstance(x, float) and np.isnan(x)) else
                          round(float(x), 2) if isinstance(x, (int, float, np.floating, np.integer)) else x)(
        (psas[p].get(f) or [None] * 7)[i] if isinstance(psas[p].get(f), list) else None)
    ol = pd.DataFrame([{"issued": issued, "run": run, "date": d, "psa": p, "category": out[p][i]["category"],
                        "trigger": out[p][i]["trigger"],
                        "lead": (datetime.fromisoformat(d).date() - datetime.fromisoformat(issued).date()).days,
                        "erc": gv(p, "erc", i), "erc_pct": out[p][i].get("erc_pct"), "bi_pct": gv(p, "bi_pct", i),
                        "gust": gv(p, "gust", i), "wind": gv(p, "wind", i), "minrh": gv(p, "minrh", i),
                        "tmax": gv(p, "tmax", i), "qpf": gv(p, "qpf", i), "thunder": gv(p, "thunder", i),
                        "dlp": gv(p, "dlp", i), "fire_demand": gv(p, "fire_demand", i), "res_stress": gv(p, "res_stress", i),
                        "override": bool(out[p][i].get("override")),
                        "p_fire": out[p][i].get("prob"), "p_raw": out[p][i].get("prob_raw"),
                        "smoothed": bool(out[p][i].get("smoothed")),
                        "erc_src": gv(p, "source", i), "n_st": gv(p, "n_stations", i), "bi": gv(p, "bi", i),
                        "hdwi": gv(p, "hdwi", i), "td": gv(p, "td", i), "qpf90": gv(p, "qpf90", i),
                        "fm100": gv(p, "fm100", i), "fm1000": gv(p, "fm1000", i), "vpd": gv(p, "vpd", i),
                        "factors": "|".join(f"{t}={m}" for t, m in (out[p][i].get("ev") or {}).get("factors", []))}
                       for p in SW_PSAS for i, d in enumerate(days)])
    ol["file"] = f"{issued}_{run}"
    _write_daily("outlook", ol, "file")

    disc_md = open(a.discussion).read() if os.path.exists(a.discussion) else ""
    meta = {"created": now.strftime("%Y-%m-%dT%H:%MZ"), "models": used, "method": method}
    pmeta = psa_meta(a)
    os.makedirs(a.out_dir, exist_ok=True)
    json.dump({"run": meta, "days": days, "psas": psas}, open(os.path.join(a.out_dir, "forecast.json"), "w"), default=str)
    json.dump({"run": meta, "days": days, "outlook": out, "discussion": disc_md,
               "auto_discussion": (load_regions(a.psa), auto_discussion(days, psas, out, fires, cfg, pmeta, climo))[1],
               "fires": (fires or {}).get("fires", []), "psa_meta": pmeta,
               "fire_activity": {k: (fires or {}).get(k) for k in ("psa_activity", "gacc", "trend", "created")},
               "official": json.load(open(a.official)) if os.path.exists(a.official) else None,
               "resources": ({k: v for k, v in resources.items()} if resources else None),
               "verification": ver,
               "thresholds": {k: v for k, v in cfg.items() if k not in ("psas", "_note")}},
              open(os.path.join(a.out_dir, "outlook.json"), "w"), default=str, indent=1)
    print(f"Wrote {a.out_dir}/forecast.json and outlook.json ({len(used)} models)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("fetch-psa"); s.add_argument("--out", default="docs/psa.geojson")
    s = sub.add_parser("model")
    s.add_argument("--model", required=True, choices=list(MODELS) + [m.lower() for m in MODELS])
    s.add_argument("--psa", default="docs/psa.geojson"); s.add_argument("--init")
    s.add_argument("--out"); s.add_argument("--config", default="config/thresholds.json")
    s.add_argument("--stations-file", default="docs/fems_stations.json")
    s = sub.add_parser("blend")
    s.add_argument("--partials", default="partials"); s.add_argument("--config", default="config/thresholds.json")
    s.add_argument("--fuels", default="data/fuels.csv"); s.add_argument("--overrides", default="data/overrides.csv")
    s.add_argument("--discussion", default="data/discussion.md"); s.add_argument("--reuse", default="docs/forecast.json")
    s.add_argument("--out-dir", default="docs"); s.add_argument("--fems", default="docs/fems.csv")
    s.add_argument("--fires", default="docs/fires.json"); s.add_argument("--climo", default="config/fems_climo.json")
    s.add_argument("--psa", default="docs/psa.geojson"); s.add_argument("--verification", default="docs/verification.json")
    s.add_argument("--official", default="docs/official.json")
    s.add_argument("--resources", default="docs/resources.json")
    s.add_argument("--stations", default="config/stations.json")
    s = sub.add_parser("maps")
    s.add_argument("--psa", default="docs/psa.geojson"); s.add_argument("--outlook", default="docs/outlook.json")
    s.add_argument("--partials", default="partials"); s.add_argument("--out-dir", default="docs/maps")
    s = sub.add_parser("fires")
    s.add_argument("--psa", default="docs/psa.geojson"); s.add_argument("--config", default="config/thresholds.json")
    s.add_argument("--stations", default="config/stations.json")
    s.add_argument("--out", default="docs/fires.json")
    for name in ("fems", "fems-climo", "stations"):
        s = sub.add_parser(name)
        s.add_argument("--psa", default="docs/psa.geojson")
        s.add_argument("--stations", default="config/stations.json", help="your PSA -> station id lists")
        s.add_argument("--discovered", default="docs/fems_stations.json")
        s.add_argument("--rediscover", action="store_true")
        s.add_argument("--fuel-model", default="Y")
        s.add_argument("--config", default="config/thresholds.json")
        s.add_argument("--climo", default="config/fems_climo.json")
    sub.choices["fems"].add_argument("--out", default="docs/fems.csv")
    sub.choices["fems"].add_argument("--past-days", type=int, default=10)
    sub.choices["fems"].add_argument("--stations-daily", default="docs/stations_daily.json")
    sub.choices["fems"].add_argument("--qc-overrides", default="data/qc_overrides.csv")
    s = sub.add_parser("history")
    s.add_argument("--config", default="config/thresholds.json"); s.add_argument("--out", default="docs/history.json")
    s.add_argument("--days", type=int, default=1100); s.add_argument("--table-days", type=int, default=60)
    s = sub.add_parser("resources")
    s.add_argument("--config", default="config/thresholds.json"); s.add_argument("--sources", default="config/resources.json")
    s.add_argument("--out", default="docs/resources.json")
    s = sub.add_parser("obs")
    s.add_argument("--config", default="config/thresholds.json"); s.add_argument("--psa", default="docs/psa.geojson")
    s.add_argument("--network", default="docs/obs_stations.json"); s.add_argument("--out", default="docs/obs_daily.json")
    s.add_argument("--qc-overrides", default="data/qc_overrides.csv"); s.add_argument("--past-days", type=int, default=10)
    s.add_argument("--refresh", action="store_true")
    s = sub.add_parser("official")
    s.add_argument("--config", default="config/thresholds.json"); s.add_argument("--out", default="docs/official.json")
    s = sub.add_parser("verify")
    s.add_argument("--config", default="config/thresholds.json"); s.add_argument("--out", default="docs/verification.json")
    s.add_argument("--window", type=int, default=30); s.add_argument("--min-n", type=int, default=10)
    s.add_argument("--discovered", default="docs/fems_stations.json")
    s = sub.add_parser("climo-check")
    s.add_argument("--climo", default="config/fems_climo.json"); s.add_argument("--psa", default="docs/psa.geojson")
    s.add_argument("--stations", default="config/stations.json")
    s.add_argument("--force", action="store_true")
    c = sub.choices["fems-climo"]
    c.add_argument("--out", default="config/fems_climo.json")
    c.add_argument("--start-year", type=int, default=2015); c.add_argument("--end-year", type=int, default=2024)
    c.add_argument("--start-month", type=int, default=1); c.add_argument("--end-month", type=int, default=12)
    a = ap.parse_args()
    if a.cmd == "model" and not a.out:
        a.out = f"partials/{a.model.upper()}.csv"
    {"fetch-psa": cmd_fetch_psa, "model": cmd_model, "blend": cmd_blend,
     "fems": cmd_fems, "fems-climo": cmd_fems_climo, "fires": cmd_fires, "maps": cmd_maps, "climo-check": cmd_climo_check,
     "stations": cmd_stations, "verify": cmd_verify,
     "official": cmd_official, "obs": cmd_obs, "resources": cmd_resources, "history": cmd_history}[a.cmd](a)


if __name__ == "__main__":
    main()
