# crossr

Builds HEC-RAS 7 SA/2D connection structures (bridges and culverts) from the TxDOT bridge
inventory and writes them straight into a RAS geometry file (`.g##`).

- **Bridges** → 2D bridge connections (`Conn Routing Type= 33`, pressure/overtopping), with
  deck, piers, bridge and approach sections.
- **Culverts** → SA/2D connections (`Conn Routing Type= 1`) with one culvert record per barrel.
- Overflow on every connection uses the weir equation (`Conn OverFlow Method 2D=False`).

Every intermediate result is written to a review GeoPackage, so each step can be checked in
QGIS before anything reaches RAS.

---

## Running

Copy `main_crossr.example.py` to `main_crossr.py` and set your paths and sources in the copy; git
ignores it. Then open the repo in VS Code and press **F5**. `.vscode/launch.json` passes one command to
`main_crossr.py`:

| Command | Does |
|---|---|
| `all` | every stage below, front to back (default) |
| `select` | waterway structures in the AOI |
| `crossings` | places each structure on its road; road × NHD crossings for flow direction |
| `lines` | draft connection lines |
| `lidar` | deck top / road surface from the lidar point cloud |
| `structs` | RAS structure database (deck, piers, barrels, inverts) |
| `write` | writes the structures into the RAS geometry |

**Preflight** (`src/preflight.py`) runs once before the first stage of any command, and checks
only what that command needs. Each stage reads the previous stage's layers from the review
GeoPackage, so one stage can be rerun on its own while tuning its settings.

---

## Requirements

- OSGeo4W Python with geopandas, pyogrio, rasterio, pyproj, shapely 2, psycopg2
- `laspy` with a LAZ backend, for the `lidar` stage: `pip install "laspy[lazrs]"`
- A project config: `zrdcfg.py` with a `ProjectCfg` class, in the folder set as `ZRDBASE_PATH`.
  ZRD's own (zrdbase) is not public. To use crossr without it, write a `ProjectCfg` that sets
  `path_proj` (project folder), `proj_crs` (project CRS) and `gdf_proj` (project polygon, used
  when no AOI file is given), then calls `self.build_paths()`
- PostGIS connections use libpq env vars (`PGHOST`, `PGPORT`, `PGUSER`, `PGPASSWORD`)

Two inputs need care:

- **DEM**: in the project CRS, elevations in feet, with the vertical units declared. crossr
  reads them from the TIFF header (compound vertical CRS, or the band unit type), else from a
  sidecar FGDC/FEMA `.xml` (`spref/vertdef/altsys/altunits`). If none declares them, it stops.
  It never converts units. DEMs from `dem_fetch.merge_and_mask_dem` are tagged this way.
- **RAS geometry**: must already hold the 2D flow area named in `RAS_2D_AREA`.

---

## Settings

All settings are at the top of `main_crossr.py`. The coordinate system is never set in
crossr: it comes from the project config, and each source's own CRS is read from the data.

| Group | Settings |
|---|---|
| Paths | `REL_PATHS`: AOI, review gpkg, DEM, RAS folder, lidar folder, relative to the project folder |
| Sources | `SRC_STRUCT` (TxDOT SNBI gpkg or PostGIS), `SRC_ROADS` (TxDOT Roadways), `SRC_FLOW` (NHDPlus HR flowlines, one or more VPUs) |
| select | `SERVICE_UNDER`, `STRUC_FUNC` |
| crossings | `FTYPES_KEEP`, `SNAP_DIST_FT`, `SNAP_DIST_ONLY_FT`, `AOI_PAD_FT` |
| lines | `CONN_EXTRA_BRIDGE_FT`, `CONN_EXTRA_CULVERT_FT`, `MIN_OPEN_FT`, `CULVERT_LEN_RANGE_FT`, `STEP_FT`, `DEM_ELEV_RANGE_FT` |
| lidar | `LIDAR_TILE_INDEX`, `LIDAR_QQ_INDEX`, `LIDAR_URL`, classes, search widths, `LIDAR_ALIGN_MIN_FT`, `LIDAR_ROAD_PCT`, `LIDAR_MIN_PTS` |
| structs | 2D area, deck/pier/culvert parameters, `CULV_COVER_FT`, `CULV_SLOPE`, road-profile settings |
| write | `RAS_GEOM_IN`, `RAS_GEOM_OUT`, `REPLACE_EXISTING` |

---

## What each stage does

### select → `nbi_sel`
Reads structures in the AOI and keeps waterway crossings that carry a route. Each record
becomes `bridge` or `culvert`, with dimensions and codes from the record. Box span, rise and
length are parsed from the description text when given.

### crossings → `roads`, `flowlines`, `crossings`, `structures`
- **Placement** (`match.place`). Each structure is snapped to its **own road**: route match,
  then facility text within `SNAP_DIST_FT`, then nearest road within `SNAP_DIST_ONLY_FT`. Its
  position is the structure point projected onto that road. No structure is skipped. With no
  road in range, it stays at its own point (`NO_ROAD`).
- **NHD gives flow direction only**, from the nearest road × flowline crossing. It's never
  used for position.
- `roads` are TxDOT segments as delivered: no merging and no roadbed filtering.
- `crossings` holds all road × NHD intersections, for flow direction and review.

### lines → `conn_lines`
Connection line along the road, centered on the placed point:
- bridges: Item 49 long
- culverts: Item 49 + `CONN_EXTRA_CULVERT_FT`

Where a line runs past a TxDOT segment end, it continues onto the touching segment of the same
route and roadbed. It stops (`END_ROAD`) only at a real road end.

### lidar → `lidar_conn`, `lidar_profile`
- **Tiles.** Tiles under each line come from the tile index. The quarter-quad zip that holds
  each tile comes from the StratMap index. Only the needed `.laz` files are pulled out of each
  zip by HTTP range reads; the zips are about 3 GB each. Tiles are cached in the lidar folder,
  and a zip placed there by hand is used first.
- **CRS.** Points are transformed from the LAZ header's declared CRS (horizontal and vertical)
  to the project CRS plus the DEM's vertical CRS.
- **Bridges** use deck points (class 17). Each point belongs only to its nearest bridge line,
  so twin structures don't share points. The deck line is Item 49 long, centered on the deck
  points:
  - decks over `LIDAR_ALIGN_MIN_FT`: direction from the deck outline's long (min-width) edge,
    so skewed decks follow their road-parallel edges (`align = axis`)
  - shorter decks: midpoint from the points, direction from the roadway (`align = midpoint`)

  Deck top is the median elevation per `STEP_FT` along that line.
- **Culverts.** Road surface over the culvert is the low-side percentile of unclassified and
  ground points. Where the road was flown as bridge deck, the deck points are used instead.

### structs → `ras_bridges`, `ras_piers`, `ras_culverts`, `ras_barrels`
- **Bridges.**
  - Connection = the lidar deck line when found (`MOVED_TO_LIDAR_DECK`, `move_ft`,
    `move_dir`).
  - High chord = lidar deck profile, else DEM road grade just beyond each end.
  - Low chord = high chord − deck thickness.
  - Piers from the span layout.
  - Line runs left → right looking downstream.
- **Culverts.**
  - Barrels square to the road unless the record gives a skew. Spacing = span +
    `CULV_WALL_FT`.
  - Inverts are worked **top down**: road elevation at the culvert centerline − `CULV_COVER_FT`
    − rise, sloped `CULV_SLOPE` (upstream higher).
  - Road elevation comes from the lidar, else the DEM road profile (`src/roadprofile.py`).
  - DEM lows at the barrel ends are kept as review fields only.

### write → RAS geometry
Writes or replaces `Connection=` blocks in `RAS_GEOM_IN`, or `RAS_GEOM_OUT`.
- Record layout matches what RAS 7.01 saves.
- Line endings are preserved.
- A `.bak` is kept, and a stale `.g##.hdf` is renamed so RAS rebuilds it.
- A `<geom>_crossr_write.csv` log lists what was written or skipped.

Bridge and approach sections are cut from the DEM. Re-cut the culvert weir profiles in RAS
(Cut Profile from Terrain) and save.

---

## Review GeoPackage

Every stage writes its layers to `REL_PATHS['gpkg']`. Preflight notes any layers a run will
overwrite, and any non-crossr layers, which are left untouched. `ras_bridges`, `ras_culverts`
and `ras_barrels` open styled in QGIS: grey bands at their real width, 50% opacity, labelled.
The styles are stored in the gpkg's `layer_styles` table.

Each row carries a `flags` field. Common flags:

| Flag | Meaning |
|---|---|
| `DIST_ONLY`, `NO_ROAD`, `NO_FLOW_DIR` | placement by distance only / no road in range / no flow direction |
| `STREAM_NAME_MISS`, `SKEW_DIFF>20` | record stream name or skew disagrees with NHD |
| `END_ROAD`, `SPANS_OTHER_XING`, `CROSSES_CONN` | connection line stops at a road end / covers more than one NHD crossing / crosses another connection |
| `MOVED_TO_LIDAR_DECK`, `NO_LIDAR_DECK`, `NO_LIDAR_ROAD`, `LIDAR_STALE` | lidar results; stale = lidar built from an older `lines` run, ignored |
| `LOW_CHORD_BELOW_INVERT`, `CLEARANCE_LT_x` | deck too low against the DEM |
| `NO_RISE`, `ITEM49_MISMATCH`, `LEN_FROM_DECK_WIDTH` | culvert dimension gaps / fallbacks |
| `REACH_SHORT_A/B`, `NO_INVERT` | road profile couldn't find the roadway / no road elevation |

---

## Separate review tools (`src/burn/`)

Not wired to `main_crossr.py`; run from a console or script.

- `CulvertCandidates`: road × stream crossings with no inventory structure. Groundwork for an
  automatic culvert terrain burner.
- `CrossingCheck`: DEM road profile across each structure. It finds the opening, burned or
  not, and checks it against placement and against the culvert top-down invert. Writes layer
  `xing_check`.

```python
from src.burn import CrossingCheck
c = CrossingCheck.from_gpkg(gpkg_path, dem_path)
c.run(); c.write(gpkg_path)
```

---

## Layout

```
main_crossr.example.py  entry point + settings; copy to main_crossr.py
update_crossr.py      applies a downloaded crossr*.zip to the repo
src/
  cfg.py              CrossrCfg (ProjectCfg + REL_PATHS)
  preflight.py        all checks, once, before any stage
  stages.py           stage runners + review gpkg read/write
  db.py               PostGIS reads clipped to the AOI
  nbi.py              structure record prep
  match.py            road prep, road x NHD crossings, structure placement
  lines.py            connection lines
  lidar.py            tile fetch, point read, deck / road profiles, deck fit
  roadprofile.py      DEM road profile, roadway edges, gap
  structs.py          RAS structure database
  rasgeom.py          RAS .g## writer
  style.py            QGIS styles in the review gpkg
  burn/               crossing review tools (not in the pipeline)
```

---

## License and HEC-RAS notice

crossr is released under the [MIT License](LICENSE). That license covers crossr only.

HEC-RAS is developed by the U.S. Army Corps of Engineers, Hydrologic Engineering Center (HEC),
and is subject to HEC's own
[terms and conditions of use](https://www.hec.usace.army.mil/software/terms_and_conditions.aspx).
Get it from [HEC](https://www.hec.usace.army.mil/software/hec-ras/).

- crossr is an independent tool. It is not affiliated with, endorsed by, or supported by HEC or
  USACE. The name HEC-RAS is used only to say which files crossr works with.
- crossr contains no HEC-RAS code or binaries, and does not run or modify HEC-RAS. It reads and
  writes plain-text geometry files, with a record layout based on files saved by HEC-RAS.
- Generated geometry is a starting point. Review it in HEC-RAS before using any results.
