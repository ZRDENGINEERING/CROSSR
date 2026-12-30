"""Preflight: every check runs once, up front, before any stage does work.

Reads metadata only (file headers, PostGIS Find_SRID, gpkg layer list). Opens the AOI and the
DEM once and hands them to the stages in ctx, so no stage re-reads or re-checks them.

  AOI        CRS present; reprojected to the project CRS only if it differs
  sources    struct gpkg / PostGIS tables reachable, CRS reported (reprojected on read only
             if not the project CRS)
  gpkg       input layers from earlier stages exist and are in the project CRS; notice of layers
             this run overwrites
  DEM        horizontal CRS = project CRS; vertical units declared as ft (TIFF header vertical
             CRS -> band unit type -> sidecar .xml altunits), optional DEM_ELEV_RANGE_FT
  RAS        geometry file exists and holds RAS_2D_AREA
"""
import os
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pyogrio
import rasterio
from pyproj import CRS

from . import db

# layers each stage reads from / writes to the review gpkg
NEEDS = {
    'select': [],
    'crossings': ['nbi_sel'],
    'lines': ['structures', 'roads', 'crossings'],
    'lidar': ['conn_lines'],
    'structs': ['conn_lines', 'nbi_sel', 'structures', 'flowlines'],
    'write': ['ras_bridges', 'ras_piers', 'ras_culverts', 'ras_barrels'],
}
MAKES = {
    'select': ['nbi_sel'],
    'crossings': ['roads', 'flowlines', 'crossings', 'structures'],
    'lines': ['conn_lines'],
    'lidar': ['lidar_conn', 'lidar_profile'],
    'structs': ['ras_bridges', 'ras_piers', 'ras_culverts', 'ras_barrels'],
    'write': [],
}
USES_AOI = {'select', 'crossings', 'lidar'}
USES_DEM = {'lines', 'lidar', 'structs', 'write'}

_FT = ('foot', 'feet', 'ft', 'us survey foot', 'us-ft', 'foot_us')
_M = ('metre', 'meter', 'meters', 'metres', 'm')


def _lbl(crs):
    """Short CRS label as the data declares it (authority code if it has one, else name)."""
    c = CRS.from_user_input(crs)
    a = c.to_authority()
    return ':'.join(a) if a else c.name


def _note(crs, proj):
    """Source CRS, plus the conversion applied on read when it isn't the project CRS."""
    same = CRS.from_user_input(crs).equals(proj)
    return _lbl(crs) + ('' if same else f' -> {_lbl(proj)} on read')


# ---- AOI -----------------------------------------------------------------------------------
def _aoi(cfg, proj):
    if cfg.path_aoi:
        if not os.path.exists(cfg.path_aoi):
            raise SystemExit(f'AOI not found: {cfg.path_aoi}')
        g, name = gpd.read_file(cfg.path_aoi), os.path.basename(cfg.path_aoi)
    else:
        g, name = cfg.gdf_proj, 'ZRD.shp project polygon'
    if g.crs is None:
        raise SystemExit(f'AOI has no CRS (.prj): {cfg.path_aoi}')
    note = _note(g.crs, proj)
    if not CRS.from_user_input(g.crs).equals(proj):
        g = g.to_crs(proj)
    geom = g.geometry.union_all()
    print(f'  AOI      {name}  {note}  ({geom.area / 27878400:.1f} sq mi)')
    return geom


# ---- sources -------------------------------------------------------------------------------
def _src_file(label, path, proj):
    if not os.path.exists(path):
        raise SystemExit(f'{label} source not found: {path}')
    crs = pyogrio.read_info(path).get('crs')
    if not crs:
        raise SystemExit(f'{label} source has no CRS: {path}')
    print(f'  {label:<8} {os.path.basename(path)}  {_note(crs, proj)}')


def _src_pg(label, src, proj, conns):
    dbname, schema, table, gcol = src
    if dbname not in conns:
        try:
            conns[dbname] = db.connect(dbname)
        except Exception as e:
            raise SystemExit(f'PostGIS connection to {dbname!r} failed: {e}')
    try:
        srid = db.table_srid(conns[dbname], schema, table, gcol)
    except Exception as e:
        conns[dbname].rollback()
        raise SystemExit(f'{label} source {dbname} "{schema}"."{table}".{gcol}: {e}')
    if not srid:
        raise SystemExit(f'{label} source {schema}.{table} has no SRID')
    print(f'  {label:<8} {dbname} {schema}.{table}  {_note(srid, proj)}')
    return srid


def _sources(steps, S, proj):
    srid = {}
    conns = {}
    try:
        if 'select' in steps:
            if isinstance(S.SRC_STRUCT, (tuple, list)):
                srid[tuple(S.SRC_STRUCT)] = _src_pg('struct', S.SRC_STRUCT, proj, conns)
            else:
                _src_file('struct', S.SRC_STRUCT, proj)
        if 'crossings' in steps:
            srid[tuple(S.SRC_ROADS)] = _src_pg('roads', S.SRC_ROADS, proj, conns)
            for src in S.SRC_FLOW:
                srid[tuple(src)] = _src_pg('flow', src, proj, conns)
        if 'lidar' in steps and S.LIDAR_TILE_INDEX and S.LIDAR_QQ_INDEX:
            for label, src in (('tiles', S.LIDAR_TILE_INDEX), ('qquads', S.LIDAR_QQ_INDEX)):
                if isinstance(src, (tuple, list)):
                    srid[tuple(src)] = _src_pg(label, src, proj, conns)
                else:
                    _src_file(label, src, proj)
            try:
                import laspy
                ok = bool(laspy.LazBackend.detect_available())
            except ImportError:
                ok = False
            if not ok:
                raise SystemExit('lidar stage needs laspy with a LAZ backend: '
                                 'pip install "laspy[lazrs]"')
            print(f'  lidar    {S.LIDAR_URL.format(qq="{qq}")}')
    finally:
        for c in conns.values():
            c.close()
    return srid


# ---- review gpkg ---------------------------------------------------------------------------
def _gpkg(cfg, steps, proj):
    path = cfg.path_gpkg
    have = set(pyogrio.list_layers(path)[:, 0]) if os.path.exists(path) else set()
    made = set()
    for s in steps:
        for lyr in NEEDS[s]:
            if lyr in made:
                continue
            if lyr not in have:
                raise SystemExit(f'[{s}] needs layer {lyr!r}, not in {path} - run the earlier '
                                 f'stage first')
            crs = pyogrio.read_info(path, layer=lyr).get('crs')
            if not crs or not CRS.from_user_input(crs).equals(proj):
                raise SystemExit(f'layer {lyr!r} is {_lbl(crs) if crs else "no CRS"}, project is '
                                 f'{_lbl(proj)} - re-run the stage that makes it: {path}')
        made |= set(MAKES[s])
    over = [lyr for s in steps for lyr in MAKES[s] if lyr in have]
    print(f'  gpkg     {os.path.basename(path)}' + ('  (new)' if not have else ''))
    if over:
        print(f'  NOTICE   overwrites {len(over)} existing layer(s): {", ".join(over)}')
        print(f'           in {path}')
    other = sorted(have - {l for v in MAKES.values() for l in v})
    if other:
        print(f'  NOTICE   gpkg also holds non-crossr layers (left untouched): {", ".join(other)}')


# ---- DEM -----------------------------------------------------------------------------------
def dem_vert_units(path, ds):
    """Vertical units the DEM declares: TIFF header first (compound CRS vertical axis, then
    band unit type), else FGDC/FEMA sidecar XML (spref/vertdef/altsys/altunits).
    Returns (units, where) or (None, None)."""
    crs = CRS.from_wkt(ds.crs.to_wkt())
    if crs.is_compound and len(crs.sub_crs_list) > 1:
        return crs.sub_crs_list[1].axis_info[0].unit_name, 'header vertical CRS'
    if ds.units and ds.units[0]:
        return ds.units[0], 'header band unit type'
    p = Path(path)
    for x in (p.with_suffix('.xml'), p.with_name(p.name + '.xml')):
        if x.exists():
            el = ET.parse(x).getroot().find('.//spref/vertdef/altsys/altunits')
            if el is not None and (el.text or '').strip():
                return el.text.strip(), x.name
    return None, None


def _dem(cfg, S, proj):
    path = cfg.path_dem
    if not path or not os.path.exists(path):
        raise SystemExit(f'DEM not found: {path}')
    ds = rasterio.open(path)
    dcrs = CRS.from_wkt(ds.crs.to_wkt())
    horiz = dcrs.sub_crs_list[0] if dcrs.is_compound else dcrs
    if not horiz.equals(proj):
        raise SystemExit(f'DEM CRS {_lbl(horiz)} != project CRS {_lbl(proj)}: {path}')
    units, where = dem_vert_units(path, ds)
    if units is None:
        raise SystemExit(f'DEM vertical units not declared (no vertical CRS or unit type in the '
                         f'TIFF header, no altunits in a sidecar .xml): {path}')
    u = units.lower().strip()
    if u in _M or u.startswith('met'):
        raise SystemExit(f'DEM vertical units are {units} ({where}); crossr needs ft: {path}')
    if not (u in _FT or 'foot' in u or 'feet' in u):
        raise SystemExit(f'DEM vertical units {units!r} ({where}) not recognized as ft: {path}')
    msg = f'  DEM      {os.path.basename(path)}  {_lbl(horiz)}, Z {units} ({where})'
    if S.DEM_ELEV_RANGE_FT:
        ov = ds.overviews(1)
        f = ov[-1] if ov else max(1, int(max(ds.shape) / 1000))
        a = ds.read(1, out_shape=(max(1, ds.height // f), max(1, ds.width // f)), masked=True)
        med = float(np.ma.median(a))
        lo, hi = S.DEM_ELEV_RANGE_FT
        if not lo <= med <= hi:
            raise SystemExit(f'DEM median elevation {med:.1f} outside {S.DEM_ELEV_RANGE_FT}: '
                             f'{path}')
        msg += f', median {med:.1f}'
    print(msg)
    return ds


# ---- RAS -----------------------------------------------------------------------------------
def _ras(cfg, S):
    g = Path(cfg.path_ras) / S.RAS_GEOM_IN
    if not g.exists():
        raise SystemExit(f'RAS geometry not found: {g}')
    with open(g, encoding='utf-8', errors='replace') as f:
        areas = [l.split('=', 1)[1].split(',')[0].strip() for l in f
                 if l.startswith('Storage Area=')]
    if S.RAS_2D_AREA not in areas:
        raise SystemExit(f'2D area {S.RAS_2D_AREA!r} not in {g.name}; found {areas}')
    out = S.RAS_GEOM_OUT or S.RAS_GEOM_IN
    print(f'  RAS      {g.name} -> {out}  2D area {S.RAS_2D_AREA!r}')


# ---- entry ---------------------------------------------------------------------------------
def run(cfg, S, steps):
    print(f'\n[preflight] {" -> ".join(steps)}')
    proj = CRS.from_user_input(cfg.proj_crs)
    ctx = SimpleNamespace(aoi=None, dem=None, srid={})
    if USES_AOI & set(steps):
        ctx.aoi = _aoi(cfg, proj)
    ctx.srid = _sources(steps, S, proj)
    _gpkg(cfg, steps, proj)
    if USES_DEM & set(steps):
        ctx.dem = _dem(cfg, S, proj)
    if 'write' in steps:
        _ras(cfg, S)
    return ctx
