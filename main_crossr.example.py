"""
main_crossr.example.py
======================
Copy to main_crossr.py and edit the copy; git ignores it.

TxDOT bridge inventory (bridges/culverts) -> HEC-RAS SA/2D connections.

Run with F5; launch.json passes one command ('all' runs every stage in order):
    select     waterway structures in the AOI                -> nbi_sel
    crossings  structures placed on their roads; road x NHD crossings (flow direction only)
                                                              -> roads, flowlines, crossings, structures
    lines      connection lines (Item 49; culverts + 100 ft) -> conn_lines
    lidar      deck top / road surface from the lidar tiles    -> lidar_conn, lidar_profile
    structs    RAS structure database                         -> ras_bridges, ras_piers,
                                                                  ras_culverts, ras_barrels
    write      structures into the RAS geometry            -> RAS_GEOM_IN (or _OUT)

Preflight (src/preflight.py) runs every check once before the first stage.
Each stage reads the previous stage's layers from the review GeoPackage, so a stage can be
re-run on its own while tuning its settings.
"""
import os
import sys
from types import SimpleNamespace

# PostgreSQL's PROJ_LIB (machine-level) points at an older proj.db that breaks pyproj
if 'postgres' in os.environ.get('PROJ_LIB', '').lower():
    os.environ.pop('PROJ_LIB')

# folder holding zrdcfg.py (project config: project folder, polygon and CRS; see README)
ZRDBASE_PATH = r'C:\path\to\zrdbase\src'
if ZRDBASE_PATH not in sys.path:
    sys.path.append(ZRDBASE_PATH)            # after crossr, so crossr's src always wins

from src import preflight, stages
from src.cfg import CrossrCfg

# ========================================================================================
# SETTINGS
# ========================================================================================
# ---- project paths, relative to cfg.path_proj (blank = not used) ----
REL_PATHS = {
    'aoi':  r'\GIS\AOI.shp',                        # blank -> cfg.gdf_proj (project polygon)
    'gpkg': r'\GIS\crossr_review.gpkg',
    'dem':  r'\GIS\DEM.tif',
    'ras':  r'\HECRAS',                             # folder holding the RAS geometry
    'lidar': r'\GIS\LIDAR',                         # lidar tiles (.laz) pulled from the zips
}

# ---- sources: PostGIS (db, schema, table, geometry column) or a file path (gpkg/shp) ----
# PostGIS connections use libpq env vars (PGHOST, PGPORT, PGUSER, PGPASSWORD)
SRC_STRUCT = r'C:\path\to\TxDOT_SNBI.gpkg'   # or ('your_db', 'TX', 'TxDOT_SNBI', 'geom')
SRC_ROADS = ('your_db', 'TX', 'TxDOT_Roadways', 'geom')
SRC_FLOW  = [('your_db', 'NHDPLUS_H_1114', 'NHDFlowline', 'geom')]   # list: AOI may span VPUs

# ---- select ----
SERVICE_UNDER = {'5', '6', '7', '8', '9'}      # Item 42 2nd digit: waterway crossings
STRUC_FUNC = '1'                               # Item 5.1: route carried ON the structure

# ---- crossings / placement (NHD gives flow direction only) ----
FTYPES_KEEP = {460, 558, 336}                  # StreamRiver, ArtificialPath, CanalDitch
SNAP_DIST_FT = 500.0                           # route / name matches: structure point -> road
SNAP_DIST_ONLY_FT = 200.0                      # distance-only matches (no route/name agreement)
AOI_PAD_FT = 3000.0                            # roads/flowlines pulled this far past the AOI

# ---- lines ----
CONN_EXTRA_BRIDGE_FT = 0.0                     # bridges: deck/opening only (2D pressure/overtopping)
CONN_EXTRA_CULVERT_FT = 100.0                  # culverts: Item 49 + this, split both sides
MIN_OPEN_FT = 20.0                             # opening when Item 49 is missing
CULVERT_LEN_RANGE_FT = (10.0, 100.0)           # flag culvert openings outside this width
STEP_FT = 10.0                                 # DEM sample spacing along lines (cell size)
DEM_ELEV_RANGE_FT = None                       # e.g. (300, 700): stop if DEM median is outside

# ---- lidar (deck top / road surface) ----
LIDAR_TILE_INDEX = ''   # tile polygons with TileID (file or PostGIS); blank = skip the lidar stage
LIDAR_QQ_INDEX = ''     # StratMap quarter-quad polygons (file or PostGIS); blank = skip
LIDAR_TILE_FIELD = 'TileID'
LIDAR_QQ_FIELD = 'stratmap_I'
LIDAR_URL = ('https://data.geographic.texas.gov/ff2f83a7-37e7-46a8-ba6c-d3208a51c778/'
             'resources/usgs17-70cm-red-river_{qq}_lpc.zip')
LIDAR_DECK_CLASS = 17                          # ASPRS bridge deck
LIDAR_ROAD_CLASSES = (1, 2)                    # unclassified + ground (road over culverts)
LIDAR_HALF_WIDTH_FT = 15.0                     # points within this of the connection line
LIDAR_DECK_SEARCH_FT = 40.0                    # bridge deck points searched this far off the line
LIDAR_ALIGN_MIN_FT = 100.0                     # decks this long or shorter: midpoint from lidar,
                                               #   direction from the roadway line
LIDAR_ROAD_PCT = 25                            # road z per bin: low-side percentile
LIDAR_MIN_PTS = 10                             # fewer points -> no lidar value

# ---- structs (RAS structure database) ----
RAS_2D_AREA = 'Perimeter 1'                    # 2D flow area the connections sit inside
DECK_DIST_FT = 20.0                            # deck face -> outside XS distance (RAS 'Dist')
WEIR_COEF = 2.6                                # roadway overtopping
BRIDGE_SECTION_N = 0.045                       # Manning's n on bridge / approach sections
ABUT_PAD_FT = 10.0                             # road grade sampled this far beyond each deck end
MIN_CLEARANCE_FT = 2.0                         # flag low chord this close to the DEM invert
DECK_THICK_FT = {                              # deck depth by Item 43.1 member type (ft)
    '25': 2.0,                                 #   concrete pan girder
    '26': 1.5, '36': 1.5, '37': 1.5,           #   flat slab / PS slab
    'default': 2.5,
}
DECK_SPAN_RATIO = 20.0                         # other members: max span / ratio + slab
DECK_SLAB_FT = 0.7
PIER_WIDTH_FT = {                              # pier width by Item 44 bent type, 1st digit (ft)
    '1': 1.5,                                  #   pile bent
    '2': 3.0,                                  #   single column bent
    '3': 2.5, '4': 2.5,                        #   multiple column / column with tie beam
    '5': 2.0,                                  #   column bent wall
    '6': 4.0, '7': 4.0,                        #   concrete / masonry pier
    '8': 1.5,                                  #   trestle
    'default': 2.0,
}
PIER_BELOW_INVERT_FT = 5.0                     # pier bottom below the DEM invert
CULV_N = 0.013
CULV_ENT_LOSS = 0.5
CULV_EXIT_LOSS = 1.0
CULV_CHART = 8                                 # FHWA chart/scale for concrete box
CULV_SCALE = 1
CULV_WALL_FT = 1.0                             # interior wall: barrel spacing = span + this
CULV_COVER_FT = 2.0                            # culvert top below road surface
CULV_SLOPE = 0.005                             # barrel slope (ft/ft), upstream end higher
ROAD_REACH_FT = (200.0, 400.0)                 # road profile past each line end; retried at the
                                               #   next when no roadway edge is found
ROAD_MAX_GRADE = 0.06                          # steepest local road grade (edge / sag test)
EDGE_RUN = 3                                   # DEM cells past an edge that stay at road grade
FLAT_TOL_FT = 0.1                              # DEM 'same elevation' tolerance

# ---- write (RAS geometry) ----
RAS_GEOM_IN = 'model.g01'                      # in REL_PATHS['ras']
RAS_GEOM_OUT = ''                              # blank = write into RAS_GEOM_IN (a .bak is kept)
REPLACE_EXISTING = True                        # re-running replaces connections of the same name

# ========================================================================================
S = SimpleNamespace(**{k: v for k, v in globals().items() if k.isupper()})

COMMANDS = {
    'select': stages.run_select,
    'crossings': stages.run_crossings,
    'lines': stages.run_lines,
    'lidar': stages.run_lidar,
    'structs': stages.run_structs,
    'write': stages.run_write,
}
PIPELINE = ['select', 'crossings', 'lines', 'lidar', 'structs', 'write']     # 'all' runs these in order

if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'all'
    steps = PIPELINE if cmd == 'all' else [cmd]
    bad = [c for c in steps if c not in COMMANDS]
    if bad:
        sys.exit(f'Unknown command {bad[0]!r}; use all or one of {list(COMMANDS)}')
    cfg = CrossrCfg(REL_PATHS)
    ctx = preflight.run(cfg, S, steps)       # all checks, once; AOI and DEM opened once
    for c in steps:
        COMMANDS[c](cfg, S, ctx)
    if cmd == 'all':
        print(f'\n[all] done: {" -> ".join(steps)}')
