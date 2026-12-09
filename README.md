# Southwest 7-Day Significant Fire Potential Map

A GitHub Pages map of the 15 current Southwest Predictive Service Areas (SW01–SW14N), colored for each of the next 7 days with the NWCG 7-Day categories:

| Color | Meaning |
|---|---|
| Gray | No data (no ERC for the PSA-day) |
| Green | Little or no risk for large fire |
| Yellow | Low risk of large fire in the absence of a High Risk event |
| Brown | Moderate risk of large fire in the absence of a High Risk event |
| Orange **W** | Wind: sustained ≥ 20 mph or gusts ≥ 35 mph with RH ≤ 15% |
| Red **L** | Lightning: scattered storms, RH < 20%, hot days before, dry or windy after |
| Orange **B** | Burn environment: temps much above peak-season max, RH ≤ 15%, unstable |

**It runs itself. You do not need to edit any files.** Twice a day (5:45 am and 11:30 pm MST; 6:45 am and 12:30 am in daylight time) GitHub Actions:

1. Runs 10 models (HRRR, RAP, RRFS, NBM, GFS, GEFS mean, ECMWF IFS and AIFS, and NOAA's AI models AIGFS and AIGEFS mean) and blends them for each PSA and day with a skill-weighted median, after removing each model's recent bias (see Verification).
2. Pulls FEMS daily values for the SWCC SIG stations: NFDRS (ERC, BI, IC, SC, 1/10/100/1000-hr fuel moisture, KBDI, herbaceous and woody fuel moisture, GSI) and weather (max temp, min RH, dewpoint, wind, gust, rain), and computes VPD.
3. Counts active wildfires (100+ acres, not fully contained) in each PSA from the NIFC WFIGS incident service.
4. Colors every PSA-day, writes a one- or two-paragraph discussion, draws maps (PSA outlook, minimum RH, peak gusts, precipitation) with PSA outlines, and publishes the site.

Each Forecast run starts by checking the FEMS climatology, before FEMS is pulled and the map is drawn. It rebuilds (about 5 minutes) only when it is missing, over a year old, or built for different PSA boundaries, using the last 10 years of FEMS data for each PSA: BI and ERC percentiles, day-of-year normals for every FEMS value (shown beside the current values on the map), and peak-season temperature references. To force a rebuild, run **Actions → Climatology**, which starts a Forecast run that rebuilds it.

## Set up (one time)

1. Create a new GitHub repository and upload everything in this folder (keep the `.github` folder).
2. **Settings → Pages**: Source = **GitHub Actions**. (The workflow publishes the site itself, so the twice-daily map images never pile up in the repository.)
3. **Settings → Actions → General → Workflow permissions**: choose *Read and write permissions*. Save.
4. **Actions → Forecast → Run workflow** to get the first map right away (20–40 minutes). Everything after that is automatic.
5. Open `https://<your-user>.github.io/<repo>/`.

The first Forecast run also builds the climatology, so it takes about 5 minutes longer than later runs.

## Data sources, all automatic

| Data | Source | Notes |
|---|---|---|
| Wind, gusts, RH, temperature, QPF, thunder, instability, HDWI | Herbie: 9 models | Median blend; the map shows the spread and each model |
| ERC, BI, IC, SC, fuel moistures, KBDI, GSI, VPD | FEMS public download service (daily summaries, fuel model Y) | Past 10 days observed + 7-day NFDRS forecast. Observed beats forecast for the same station and day. VPD = saturation vapor pressure at the max temperature x (1 - min RH); on forecast days it comes from the model at the stations. No account needed. |
| Stations in each PSA | `config/stations.json` | The SWCC SIG stations from 2026_FEMS_NFDRSy_Processing_v2. The PSA value is the plain average of the stations that reported. Coordinates come from the FEMS station API. |
| Observed weather, wider network | Every RAWS (FEMS) and ASOS/AWOS (Iowa Environmental Mesonet) in the PSAs | Data checks, PSA-wide verification and wind trigger verification |
| Fires on the ground | NIFC WFIGS current incidents | Wildfires not fully contained, with acres, 24-hour growth, containment, personnel and type. A snapshot is saved every run so growth can be tracked. |
| Published 7-Day | NWCG 7-Day Significant Fire Potential map service (Days 1-7) | Read every morning and saved, so the issued forecast can be scored against the automated one. The raw fields are logged to `docs/official_fields.txt`. |
| BI percentiles, FEMS normals, peak-season temperatures | FEMS history, checked at the start of every Forecast run | Rebuilt yearly or when boundaries change |
| ERC and BI percentiles | SWCC 8/25 breakpoints (10th-97th) | In `config/thresholds.json` |
| PSA boundaries | NWCG 7-Day Significant Fire Potential map service (current 15 PSAs) | Refreshed every run; the last good copy is kept if NWCG is down |

## Models

| Model | Grid | Length used | Notes |
|---|---|---|---|
| HRRR | 3 km | 48 h | |
| RAP | 13 km | 51 h | |
| RRFS | 3 km | 84 h | Replaced the NAM and NAM nest on Nov 3, 2026. Read straight from NCEP (AWS first, then NOMADS), because Herbie's RRFS template points at the old prototype files. |
| NBM | 2.5 km | 7 days | |
| GFS, GEFS mean | 0.25° / 0.5° | 7 days | |
| ECMWF IFS, AIFS | 0.25° | 7 days | |
| AIGFS, AIGEFS mean | 0.25° | 7 days | NOAA's AI models. They give temperature, 10 m wind and the 700-500 mb lapse rate only (no humidity or gusts), so they only vote on those. |

Each model votes only on the values it has. A model that fails one run is simply left out of that blend.

## Dry lightning potential

Storms need MUCAPE (or surface CAPE) of 150 J/kg or more. Each afternoon grid point (HRRR, RAP, RRFS, GFS, IFS, AIFS) then scores 0-10:

| Ingredient | Points |
|---|---|
| Precipitable water | 2 at 0.60 in or less, 1 at 0.80 in or less |
| Surface dewpoint 35-50 °F with a 40-50 °F dewpoint depression (high-based storms) | 2; a 30 °F+ depression alone gives 1 |
| 700 mb dewpoint depression | 2 at 15 °C+, 1 at 10 °C+ |
| 700-500 mb lapse rate | 1 at 8.0 °C/km+, 0.5 at 7.5+ |
| DCAPE | 2 at 1,200 J/kg+, 1 at 800+ |
| Storm motion (mean 700/500/300 mb wind) | 1 at 20 kt+, 0.5 at 15+ |

A score of 4+ is moderate and 6+ is high. A PSA is **High** when 15% of it scores high, **Moderate** when 15% scores moderate, **Low** at 5%. Then:

- **Dry storms after hot, dry days:** storms over 15%+ of the PSA where even the wettest 10% gets under 0.10 in of rain, after 2 of the previous 3 days were hot (above the PSA's hot-day temperature) or dry (min RH 15% or less), make it at least Moderate, or High if the grid score already says Moderate.
- **Monsoon onset/transition:** dewpoints at the stations climbing about 2 °F a day or more through the 40s toward 50-55 °F (observed days plus the forecast) raise it one level. This is the classic window for dry lightning.
- **Monsoon in place:** dewpoints at 52 °F or higher for 3 days lower it one level, since storms turn wetter.

High sets the **L** trigger when fuels are at least low risk. All settings are the `dlp_*` values in `config/thresholds.json`.

## Verification

Every run saves its forecasts to `data/verify/` (one small file per day; files older than 120 days are removed). Each run then scores the last 30 days:

- **Weather:** every model and the blend, pulled at the SIG station locations, against the stations' observed max temp, min RH, wind, gust, dewpoint and rain, by lead day.
- **Fuels:** FEMS NFDRS forecast ERC against the ERC that was later observed.
- **Calls:** the forecast color against the color the observed ERC percentile gives; W triggers against observed critical wind/RH at the stations; significant fires (the PSA's significant-fire size, from the workbook) against the risk forecast 1-3 days ahead.

The results drive the blend. A model with smaller recent errors gets more weight, and each model's average miss for each PSA is removed before blending. Both need at least 10 verified days. The page's **How the forecast is doing** section shows the scores and plain-language notes on what would improve the forecast, such as a model that has run warm, a station that keeps missing reports, or late-period ERC forecasts that run low.

## The wider observing network (all RAWS + ASOS/AWOS)

Besides the SIG stations, every run pulls the observed weather from every active RAWS (FEMS) and every ASOS/AWOS airport site (Iowa Environmental Mesonet daily summaries, local calendar day) inside the 15 PSAs. The station list is rebuilt weekly and saved to `docs/obs_stations.json`. No account or key is needed.

These are used for:

- **Data checks:** every reading, SIG or not, is compared with its closest stations from the whole network (up to 8 within 160 km, temperatures adjusted for elevation), which catches far more bad readings than 42 stations could.
- **PSA-wide verification:** the model's PSA values (90th percentile gust, wind and high temperature, 10th percentile minimum RH, median dewpoint) are scored against the same statistic across every station in the PSA. Each model's PSA-wide bias from this is removed before blending. The SIG station comparison still corrects the station-point values.
- **Wind trigger verification:** a PSA-day counts as observed critical when at least 2 stations (1 if fewer than 4 report) had gusts of 35+ mph or sustained 20+ mph with min RH of 15% or less (`obs_crit_stations` in `config/thresholds.json`).
- **The page:** under each weather value, the station table now also shows the PSA-wide observed value, how many stations reported and how many were at critical wind and RH, with every station listed below (tagged RAWS or ASOS/AWOS).

Fuels (ERC, BI, percentiles, normals) still come only from the SIG stations, matching SWCC's workbook. ASOS winds are 2-minute averages at 10 m and RAWS winds are 10-minute averages at 6 m, so ASOS sustained winds read a little higher; the PSA-wide bias correction absorbs that difference.

## Data checks (bad observations)

Every observed station reading from FEMS is checked before it is averaged into a PSA, compared with normals, used in the dry lightning dewpoint trend, or used to score the forecast. A reading is left out when it:

| Check | Example |
|---|---|
| Is outside what a Southwest RAWS can report | 140 °F, 0% RH, a 120 mph gust |
| Doesn't fit the station's own other readings | gust below the sustained wind; a 100 mph gust with 15 mph sustained (debris or a bird on the sensor); dewpoint above the max temperature |
| Disagrees with nearby stations (within 160 km) the same day | 95 °F when neighbors are in the 70s; a 60 mph gust when neighbors peak at 25 |
| Jumps away from the station's own recent days, when it has no close neighbors | |
| Repeats exactly, day after day | 6+ days of the same temp/RH/dewpoint, 7+ days of the same wind, or 6+ days of 0 mph, while nearby stations changed (stuck or iced sensor) |
| Is a lone heavy rain day | 2"+ with every neighbor dry |
| Jumps in ERC or BI when nearby stations didn't | |

A bad wind reading also drops that day's BI and SC for the station, since they are calculated from it. As a final step before scoring, a reading far outside every model's forecast, at a station with no close neighbors, is not scored.

Flagged readings stay visible: they are struck through in the station tables on the page (hover for the reason), and listed in the **Data checks** section with any sensor that keeps failing. Everything is also saved to `docs/qc.json`. Nothing needs to be done. If a flagged reading was real, add `station,date,var,keep` to `data/qc_overrides.csv` (or `reject` to remove one the checks missed). The limits are the `qc_*` settings (see `QC_DEFAULTS` in the script); add any of them to `config/thresholds.json` to change it.

## Fire on the ground and resource demand

Every run compares the current WFIGS fires with the last saved snapshot. A fire counts as significant once it reaches its PSA's significant-fire size (from the workbook). Each PSA gets a resource-demand level:

| Demand | When |
|---|---|
| Low | 1 significant fire |
| Moderate | 2+ significant fires, a fire that grew 1,000+ acres or 20%+ in 24 hours, or a newly significant fire |
| High | a Type 1 or 2 (or complex) incident, a fire with 300+ personnel, 5,000+ acres of growth in 24 hours, or 2+ growing or newly significant fires |

The GACC level is the highest PSA level, or one higher when 3+ PSAs are moderate or above. The trend compares total significant-fire acres and personnel with the last few days. When a PSA's demand is moderate or higher, days 1-3 are raised one level, since new starts will compete for resources already committed. The page's **Fire on the ground** section shows the GACC demand, a 14-day acres chart, each PSA's demand and every significant fire. All settings are the `fires_*` values in `config/thresholds.json`.

## History & skill page

`history.html` (linked at the top of the map) shows, for the last 3 years:

- **Do the human adjustments add skill?** The published 7-Day and the automated forecast from the same morning, both scored against what the fuels did (observed PSA-average ERC through the SWCC breakpoints), days 1-3 ahead: percent right, Heidke skill score, the points the published forecast adds or loses, a 30-day running chart, and every day the forecaster changed the automated call (raised or lowered, and whether it ended up closer to what happened). Wind triggers are scored against observed critical wind and RH.
- **By lead day and by PSA**, the same scores.
- **How each day's forecast changed:** for each PSA, every day's automated call issued 6, 5, ... 0 days before, the published call at the same leads, and what happened. Click a day for the ERC, gusts, RH, rain and dry lightning behind each call, and a chart of the ERC forecast closing in on the observed value.

The archive behind it (`data/verify/outlook`, `official`, `obs`, `nfdrs`, `fires`) is kept 3 years; it is small (a few MB a year). Bulky model and full-network files are kept 150-400 days. "Happened" is fuels-based (the ERC category), plus observed critical wind and significant fire starts; it does not judge High Risk triggers other than wind.

## Crews and teams

Every run reads SWCC's crew and team spreadsheets on FireNet SharePoint (links in `config/resources.json`; they must stay "anyone with the link can view"). What it read is logged to `docs/resources_read.txt`.

**Crews** (SWA Type 1 IHC, SWA Type 2IA and OOA Type 1 IHC), using the PL dashboard's status codes:

- Available: A, AG, AD, and prepositioned at SWCC. Committed: C, TI, R.
- SWA crews out of area (C-O, or committed to another GACC) leave both the count and the total: if 5 of 20 go out, availability is figured from 15/15, not 15/20.
- OOA crews working in the Southwest add to both.
- End-of-season crews (UE) aren't counted, and with fewer than 4 crews in season there is no signal (winter).
- Levels as on the PL dashboard: above 60% High, 40-60% Moderate, below 40% Low (slim), below 20% Minimum.

**Teams** follow fire activity: each CIMT committed in the Southwest (SWA or OOA team) counts 1, each committed Type 3 team 0.5, and each SWA team committed out of area 0.25. A load under 0.5 is none, under 2 moderate, under 3 high (slim), 3 or more maximum.

**How it enters the forecast.** Weather and fuels are the main driver. When crews are Low or teams are High (slim) and fires are going (a significant fire on the ground, or a team committed in the Southwest), PSA-days that weather and fuels already put at low risk go up to moderate, on all 7 days. Fires on the ground and resources together never add more than one level, and never raise a little/no risk day. A spreadsheet more than 3 days old is not used. Settings are the `res_*` values in `config/thresholds.json`; `res_team_ooa_weight` (0.25) is the weight for teams out of area.

## Published 7-Day vs automated

Each morning the issued NWCG 7-Day is read and saved next to the automated forecast from the same morning. Both are scored against what happened (observed ERC category, observed critical wind/RH, significant fire starts). The verification section then shows:

- how often each matched the observed fuel dryness
- how many critical wind days each had a trigger out for, and how many triggers each issued
- how many significant fires started on low-or-higher days for each
- every day the published call differed from the automated one: raised or lowered, and whether the change moved closer to or further from what was observed

This answers whether the forecaster adjustments are adding skill. The 7-Day grid marks days where the published call differs with a dark corner, and the side panel shows the published call. If the NWCG service ever changes its field names and the levels stop reading, map the numeric codes with `official_codes` in `config/thresholds.json` (default 1 = little or no risk, 2 = low, 3 = moderate, 4 = high risk).

## Optional adjustments

Nothing here is required. Edit on github.com with the pencil icon; committing starts a fresh run and the site updates about 5-10 minutes later.

| File | Use it to |
|---|---|
| `data/overrides.csv` | Make a final call that replaces the automatic one: `psa,date,category,trigger,note`. `psa` can be `ALL`; category `green`/`yellow`/`brown`/`nodata`; trigger `W`/`L`/`B` or blank. Old dates are ignored. |
| `data/discussion.md` | Add forecaster notes above the automatic discussion. Leave it empty to show only the automatic one. |
| `data/qc_overrides.csv` | Keep a real extreme the data checks flagged, or reject a bad reading they missed: `station,date,var,action,note` with action `keep` or `reject`. |
| `data/fuels.csv` | Override FEMS ERC or BI percentile, or the fire count, for a PSA and day. |
| `config/stations.json` | The SIG stations per PSA (id and name), the PSA description and significant-fire acres. Change a list to change the stations; the climatology rebuilds itself. |
| `config/thresholds.json` | Change any threshold. `erc_smoothing_days: 2` uses a 2-day moving average like SWCC's charts. |

## How a PSA-day is colored

1. ERC → percentile from the PSA's SWCC breakpoints. Below 60th = green, 60th–89th = yellow, 90th and up = brown.
2. Up one level if BI ≥ 90th percentile or HDWI ≥ threshold; on days 1-3, also up one level when the PSA's fire resource demand is moderate or higher.
3. ≥ 0.25" QPF that day or the day before → green. ≥ 0.10" → down one level.
4. If yellow or brown, check the W, L and B triggers with the blended model weather. L shows first, then W, then B.
5. Rows in `overrides.csv`, if any, replace the result.

Weather per PSA-day (local MST, afternoon 11 am–6 pm): 90th percentile of grid points for wind, gust, max temp and HDWI; 10th percentile for min RH (the driest part of the PSA); median for QPF; % of the PSA with CAPE ≥ 250 J/kg and rain for thunder coverage; mean 700–500 mb lapse rate for instability. HDWI is a near-surface proxy (VPD × wind), not the full lowest-500 m calculation.

## Run locally

```
pip install -r requirements.txt
python scripts/psa_pipeline.py fetch-psa
python scripts/psa_pipeline.py model --model GFS
python scripts/psa_pipeline.py fems
python scripts/psa_pipeline.py fires
python scripts/psa_pipeline.py blend
python -m http.server -d docs
```

## Sources

- ERC breakpoints: SWCC, 2015–2024, Fuel Model Y (CY2025, current PSAs).
- PSA boundaries: NIFC Open Data, National Predictive Service Areas (PSA) Boundaries.
- Fires: NIFC WFIGS Incident Locations (Current).
- Fuels: FEMS (Fire Environment Mapping System) public download and climatology services.
- Official product: https://fsapps.nwcg.gov/psp/npsg/forecast/#/outlooks?state=map&gaccId=10
