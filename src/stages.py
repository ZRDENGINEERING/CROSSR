"""Pipeline stages: each reads its inputs, writes its layers to the review GeoPackage."""
import os

import geopandas as gpd

from . import db, lidar, lines, match, nbi, structs, style


# ---- helpers -------------------------------------------------------------------------------
def write(gdf, cfg, layer):
    os.makedirs(os.path.dirname(cfg.path_gpkg), exist_ok=True)
    gdf.to_file(cfg.path_gpkg, layer=layer, driver='GPKG')
    style.apply(cfg.path_gpkg, layer)
    print(f'  -> {layer}: {len(gdf)} features  ({cfg.path_gpkg})')


def read(cfg, layer):
    try:
        return gpd.read_file(cfg.path_gpkg, layer=layer)
    except Exception as e:
        raise SystemExit(f'Missing layer {layer!r} in {cfg.path_gpkg} - run the earlier stage '
                         f'first ({e})')


def _key(src):
    return tuple(src) if isinstance(src, (tuple, list)) else src


def _geom(gdf):
    return gdf.rename_geometry('geom') if gdf.geometry.name != 'geom' else gdf


# ---- stages --------------------------------------------------------------------------------
def read_src(src, aoi_geom, proj_crs, srid=None):
    """PostGIS tuple or file path -> rows intersecting the AOI, geometry 'geom' in proj_crs."""
    if isinstance(src, (tuple, list)):
        return db.read_in_aoi(src, aoi_geom, proj_crs, proj_crs, srid=srid)
    mask = gpd.GeoSeries([aoi_geom], crs=proj_crs)
    g = gpd.read_file(src, mask=mask)
    if not g.crs.equals(proj_crs):
        g = g.to_crs(proj_crs)
    g = _geom(g)
    g = g[g.intersects(aoi_geom)]
    print(f'  {os.path.basename(src)}: {len(g)} rows in AOI')
    return g


def run_select(cfg, S, ctx):
    print('\n[select] waterway structures')
    raw = read_src(S.SRC_STRUCT, ctx.aoi, cfg.proj_crs, ctx.srid.get(_key(S.SRC_STRUCT)))
    write(nbi.prep(raw, S), cfg, 'nbi_sel')


def run_crossings(cfg, S, ctx):
    print('\n[crossings] structures placed on roads; NHD crossings for flow direction')
    a_pad = ctx.aoi.buffer(S.AOI_PAD_FT)
    sel = _geom(read(cfg, 'nbi_sel'))
    roads = db.read_in_aoi(S.SRC_ROADS, a_pad, cfg.proj_crs, cfg.proj_crs,
                           columns=['id'] + match.ROAD_COLS, srid=ctx.srid[_key(S.SRC_ROADS)])
    flow = gpd.pd.concat([db.read_in_aoi(src, a_pad, cfg.proj_crs, cfg.proj_crs,
                                         srid=ctx.srid[_key(src)])
                          for src in S.SRC_FLOW], ignore_index=True)
    flow = gpd.GeoDataFrame(flow, geometry='geom', crs=cfg.proj_crs)
    roads = match.prep_roads(roads)
    fl = match.prep_flowlines(flow, S)
    x = match.find_crossings(roads, fl)
    placed = match.place(sel, roads, x, fl, S)
    write(roads, cfg, 'roads')
    write(fl.rename_geometry('geom'), cfg, 'flowlines')
    write(x, cfg, 'crossings')
    write(placed, cfg, 'structures')


def run_lines(cfg, S, ctx):
    print('\n[lines] draft connection lines')
    placed = _geom(read(cfg, 'structures'))
    roads = _geom(read(cfg, 'roads'))
    x = _geom(read(cfg, 'crossings'))
    dem = lines.Dem(ctx.dem)
    write(lines.run(placed, roads, x, dem, S), cfg, 'conn_lines')


def run_lidar(cfg, S, ctx):
    print('\n[lidar] deck top / road surface points along connection lines')
    if not (S.LIDAR_TILE_INDEX and S.LIDAR_QQ_INDEX):
        print('  skipped: LIDAR_TILE_INDEX / LIDAR_QQ_INDEX not set')
        return
    conn = _geom(read(cfg, 'conn_lines'))
    a_pad = ctx.aoi.buffer(S.AOI_PAD_FT)
    tiles = read_src(S.LIDAR_TILE_INDEX, a_pad, cfg.proj_crs, ctx.srid.get(_key(S.LIDAR_TILE_INDEX)))
    qq = read_src(S.LIDAR_QQ_INDEX, a_pad, cfg.proj_crs, ctx.srid.get(_key(S.LIDAR_QQ_INDEX)))
    summ, prof = lidar.run(conn, tiles, qq, ctx.dem.crs, cfg.proj_crs, cfg.path_lidar, S)
    write(summ, cfg, 'lidar_conn')
    write(prof, cfg, 'lidar_profile')


def _optional(cfg, layer):
    import pyogrio
    if os.path.exists(cfg.path_gpkg) and layer in set(pyogrio.list_layers(cfg.path_gpkg)[:, 0]):
        return gpd.read_file(cfg.path_gpkg, layer=layer)
    return None


def run_structs(cfg, S, ctx):
    print('\n[structs] RAS structure database')
    conn = _geom(read(cfg, 'conn_lines'))
    sel = _geom(read(cfg, 'nbi_sel'))
    placed = _geom(read(cfg, 'structures'))
    fl = _geom(read(cfg, 'flowlines'))
    for c in ('memb_type', 'sub_main', 'desc_rise_ft'):
        if c not in sel.columns:
            raise SystemExit(f'nbi_sel is missing {c!r} - re-run select')
    for col in ('memb_type', 'appr_memb_type', 'sub_main', 'sub_appr', 'culv_shape', 'desc'):
        sel[col] = sel[col].fillna('').astype(str)
    dem = lines.Dem(ctx.dem)
    lid, lprof = _optional(cfg, 'lidar_conn'), _optional(cfg, 'lidar_profile')
    if lid is not None:
        lid = lid.set_index('conn_id', drop=False)
        print(f'  lidar: {len(lid)} connection(s) with lidar summaries')
    br, piers, cv, bars = structs.build(conn, sel, placed, fl, dem, S, lid, lprof)
    for gdf, name in ((br, 'ras_bridges'), (piers, 'ras_piers'), (cv, 'ras_culverts'),
                      (bars, 'ras_barrels')):
        write(gdf, cfg, name)


def run_write(cfg, S, ctx):
    print('\n[write] structures -> RAS geometry')
    from . import rasgeom
    br = _geom(read(cfg, 'ras_bridges'))
    pr = _geom(read(cfg, 'ras_piers'))
    cv = _geom(read(cfg, 'ras_culverts'))
    bars = _geom(read(cfg, 'ras_barrels'))
    dem = lines.Dem(ctx.dem)
    g_in = os.path.join(cfg.path_ras, S.RAS_GEOM_IN)
    g_out = os.path.join(cfg.path_ras, S.RAS_GEOM_OUT or S.RAS_GEOM_IN)
    log = rasgeom.write(g_in, g_out, br, pr, cv, bars, dem, S)
    log.to_csv(os.path.splitext(g_out)[0] + '_crossr_write.csv', index=False)
