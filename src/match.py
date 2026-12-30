"""Road x flowline crossings (flow direction / review) and inventory structure placement on roads."""
import numpy as np
import pandas as pd
import geopandas as gpd
import shapely
from shapely.geometry import Point

from .nbi import norm_label, norm_nbr, route_prefixes

RDBD_MAIN = {'Single Roadbed', 'Left Roadbed', 'Right Roadbed',
             'Left Supplemental Main Lane', 'Right Supplemental Main Lane',
             'Left Managed Lane', 'Right Managed Lane',
             'Left Supplemental Managed Lane', 'Right Supplemental Managed Lane'}
RDBD_FRONTAGE = {'Left Frontage', 'Right Frontage',
                 'Left Supplemental Frontage', 'Right Supplemental Frontage'}
ROAD_COLS = ['RTE_NM', 'RTE_PRFX', 'RTE_NBR', 'RTE_SFX', 'RDBD_TYPE', 'MAP_LBL']


# ---- geometry helpers --------------------------------------------------------------------
def tangent(line, s, d=5.0):
    """Unit tangent (dx, dy) of line at station s."""
    a = line.interpolate(max(s - d, 0.0))
    b = line.interpolate(min(s + d, line.length))
    v = np.array([b.x - a.x, b.y - a.y])
    n = np.hypot(*v)
    return v / n if n > 0 else np.array([1.0, 0.0])


def bearing_deg(v):
    """Azimuth (deg clockwise from north) of a direction vector."""
    return float(np.degrees(np.arctan2(v[0], v[1])) % 360.0)


def _col(df, name):
    """Case-insensitive column lookup."""
    for c in df.columns:
        if c.lower() == name.lower():
            return c
    return None


# ---- roads ---------------------------------------------------------------------------------
def rdbd_class(rdbd):
    if rdbd in RDBD_MAIN:
        return 'main'
    if rdbd in RDBD_FRONTAGE:
        return 'frontage'
    return 'other'


def prep_roads(roads):
    """TxDOT segments as read (no merge, attributes untouched). Multipart features are split
    into one row per part, each keeping its own attributes and TxDOT id. Adds lookup fields
    for matching: road_id (row position), rdbd_class, rte_nbr_n, lbl_n, nm_n, length_ft."""
    n0 = len(roads)
    out = roads.explode(index_parts=False).reset_index(drop=True)
    out = out[out.geometry.length > 0].reset_index(drop=True)
    out.insert(0, 'road_id', np.arange(len(out)))
    out['rdbd_class'] = out['RDBD_TYPE'].map(rdbd_class)
    out['rte_nbr_n'] = out['RTE_NBR'].map(norm_nbr)
    out['lbl_n'] = out['MAP_LBL'].map(norm_label)
    out['nm_n'] = out['RTE_NM'].map(norm_label)
    out['length_ft'] = out.geometry.length.round(1)
    split = f' ({len(out) - n0} more from multipart split)' if len(out) != n0 else ''
    print(f'  roads: {len(out)} segments{split}')
    return out


# ---- flowlines -----------------------------------------------------------------------------
def prep_flowlines(flow, S):
    fcol = _col(flow, 'ftype')
    if fcol is not None:
        ft = pd.to_numeric(flow[fcol], errors='coerce')
        flow = flow[ft.isin(S.FTYPES_KEEP)].copy()
    nm = _col(flow, 'gnis_name')
    idc = _col(flow, 'nhdplusid') or _col(flow, 'permanent_identifier') or _col(flow, 'gid')
    out = gpd.GeoDataFrame({
        'fl_id': flow[idc].astype('string') if idc else pd.Series(np.arange(len(flow))).astype('string'),
        'gnis_name': flow[nm].astype('string').fillna('') if nm else '',
        'ftype': pd.to_numeric(flow[fcol], errors='coerce') if fcol else np.nan,
    }, geometry=flow.geometry.values, crs=flow.crs)
    out = out.explode(index_parts=False).reset_index(drop=True)
    out = out[out.geometry.geom_type == 'LineString']
    out.insert(0, 'fl_idx', np.arange(len(out)))
    print(f'  flowlines kept: {len(out)} parts')
    return out


# ---- crossings -----------------------------------------------------------------------------
def find_crossings(roads, flow):
    """Every road x flowline intersection point, with bearings and crossing angle."""
    pairs = gpd.sjoin(roads[['road_id', 'geom']], flow[['fl_idx', 'geometry']].rename_geometry('geom'),
                      predicate='intersects', how='inner')
    rows = []
    for road_id, fl_idx in zip(pairs['road_id'].values, pairs['fl_idx'].values):
        r = roads.geometry.iloc[road_id]
        f = flow.geometry.iloc[fl_idx]
        inter = r.intersection(f)
        pts = [g if g.geom_type == 'Point' else g.representative_point()
               for g in shapely.get_parts(inter) if not g.is_empty]
        for p in pts:
            s_r = r.project(p)
            s_f = f.project(p)
            t_r = tangent(r, s_r)
            t_f = tangent(f, s_f)
            ang = float(np.degrees(np.arccos(min(1.0, abs(float(t_r @ t_f))))))
            rows.append({'road_id': int(road_id), 'fl_idx': int(fl_idx),
                         's_road': round(s_r, 2), 'road_brg': round(bearing_deg(t_r), 1),
                         'stream_brg': round(bearing_deg(t_f), 1),
                         'xing_angle': round(ang, 1), 'skew_est': round(90.0 - ang, 1),
                         'geom': p})
    x = gpd.GeoDataFrame(rows, geometry='geom', crs=roads.crs)
    x = x.drop_duplicates(subset=['road_id', 'fl_idx', 's_road']).reset_index(drop=True)
    x.insert(0, 'xing_id', np.arange(len(x)))
    x = x.merge(roads[['road_id', 'RTE_NM', 'RTE_PRFX', 'RTE_NBR', 'RDBD_TYPE', 'MAP_LBL',
                         'rdbd_class', 'rte_nbr_n', 'lbl_n', 'nm_n']], on='road_id', how='left')
    x = x.merge(flow[['fl_idx', 'fl_id', 'gnis_name', 'ftype']], on='fl_idx', how='left')
    print(f'  road x flowline crossings: {len(x)}')
    return x


# ---- matching ------------------------------------------------------------------------------
def _tier(n, x):
    """1 = route match, 2 = facility text match, 3 = distance only (None = not eligible)."""
    want = 'frontage' if n.svc_lvl == '8' else 'main'
    rd_ok = x.rdbd_class == want
    if rd_ok:
        if n.fac_prfx and n.fac_prfx == x.RTE_PRFX and n.fac_nbr == x.rte_nbr_n:
            return 1
        if (x.RTE_PRFX in route_prefixes(n.rte_sys)
                and n.rte_nbr and n.rte_nbr == x.rte_nbr_n):
            return 1
        fac = norm_label(n.facility)
        if fac and (fac in (x.lbl_n, x.nm_n) or (len(fac) > 3 and (fac in x.lbl_n or x.lbl_n in fac)
                                                  and x.lbl_n)):
            return 2
    return 3


def _name_hit(feature, gnis):
    f = str(feature or '').upper()
    g = str(gnis or '').upper().split()
    return bool(g) and g[0] in f


def place(nbi, roads, xings, flow, S):
    """One row per inventory structure, positioned on the structure's own point snapped to its
    road. NHD is used only for flow direction (nearest road x flowline crossing).

    road     route / facility-text match within SNAP_DIST_FT, else nearest road within
             SNAP_DIST_ONLY_FT; position = structure point projected onto that road
    no road  structure point itself, line direction from the record skew and flow direction
    flow     stream bearing at the nearest road x flowline crossing (flowlines are digitized
             downstream); nearest flowline if there are no crossings"""
    nb = nbi.copy()
    nb['place_id'] = np.arange(len(nb))
    buf = nb[['place_id', 'geom']].copy()
    buf['geom'] = buf.geometry.buffer(S.SNAP_DIST_FT)
    cand = gpd.sjoin(buf, roads[['road_id', 'geom']], predicate='intersects', how='inner')
    best = {}
    for pid, rid in zip(cand['place_id'].values, cand['road_id'].values):
        n, r = nb.iloc[pid], roads.iloc[rid]
        d = n.geom.distance(r.geom)
        t = _tier(n, r)
        if t == 3 and d > S.SNAP_DIST_ONLY_FT:
            continue
        k = (t, d)
        if pid not in best or k < best[pid][0]:
            best[pid] = (k, rid)

    by = {1: 'route', 2: 'text', 3: 'distance'}
    rows = []
    for pid in range(len(nb)):
        n = nb.iloc[pid]
        row = {'place_id': pid, 'nbi_id': n.nbi_id}
        if pid in best:
            (t, d), rid = best[pid]
            r = roads.iloc[rid]
            s0 = r.geom.project(n.geom)
            p = r.geom.interpolate(s0)
            row.update(source='road', match_by=by[t], snap_dist_ft=round(d, 1),
                       road_id=int(rid), s_road=round(s0, 2),
                       road_brg=round(bearing_deg(tangent(r.geom, s0)), 1),
                       **{c: r[c] for c in ('RTE_NM', 'RTE_PRFX', 'RTE_NBR', 'RDBD_TYPE',
                                             'MAP_LBL', 'rdbd_class')})
        else:
            p = n.geom
            row.update(source='no_road', match_by='none', snap_dist_ft=np.nan, road_id=np.nan,
                       s_road=np.nan, road_brg=np.nan)
        row.update(_flow(p, xings, flow))
        if row['source'] == 'no_road' and np.isfinite(row['stream_brg']):
            skew = n.skew_deg if pd.notna(n.skew_deg) else 0.0
            row['road_brg'] = round((row['stream_brg'] + 90.0 - skew) % 360.0, 1)
        if np.isfinite(row['road_brg']) and np.isfinite(row['stream_brg']):
            ang = abs((row['road_brg'] - row['stream_brg'] + 90.0) % 180.0 - 90.0)
            row['skew_est'] = round(90.0 - ang, 1)
        else:
            row['skew_est'] = np.nan
        row['stream_name_hit'] = _name_hit(n.feature, row['gnis_name'])
        row['geom'] = p
        rows.append(row)
    out = gpd.GeoDataFrame(rows, geometry='geom', crs=nbi.crs)

    attrs = ['nbi_id', 'struct_class', 'facility', 'feature', 'length_ft', 'skew_deg',
             'n_main_spans', 'n_appr_spans', 'max_span_ft', 'deck_width_ft', 'parallel_101',
             'culv_shape']
    out = out.merge(nb[attrs + ['place_id']].drop(columns='nbi_id'), on='place_id', how='left')
    out = gpd.GeoDataFrame(out, geometry='geom', crs=nbi.crs)
    out['flags'] = _flags(out)
    print(f'  structures placed: {len(out)} '
          f'({", ".join(f"{k}={v}" for k, v in out["match_by"].value_counts().items())})')
    return out


def _flow(p, xings, flow):
    """Flow direction at point p from the nearest road x flowline crossing (else the nearest
    flowline)."""
    out = {'flow_xing_id': np.nan, 'flow_dist_ft': np.nan, 'stream_brg': np.nan,
           'gnis_name': '', 'fl_id': ''}
    if len(xings):
        d = xings.geometry.distance(p)
        i = d.idxmin()
        x = xings.loc[i]
        out.update(flow_xing_id=int(x['xing_id']), flow_dist_ft=round(float(d[i]), 1),
                   stream_brg=float(x['stream_brg']), gnis_name=x['gnis_name'] or '',
                   fl_id=x['fl_id'])
    elif len(flow):
        d = flow.geometry.distance(p)
        i = d.idxmin()
        f = flow.loc[i]
        s = f.geometry.project(p)
        out.update(flow_dist_ft=round(float(d[i]), 1),
                   stream_brg=round(bearing_deg(tangent(f.geometry, s)), 1),
                   gnis_name=f['gnis_name'] or '', fl_id=f['fl_id'])
    return out


def _flags(x):
    f = pd.Series('', index=x.index, dtype=object)
    f[x['match_by'] == 'distance'] += 'DIST_ONLY;'
    f[x['source'] == 'no_road'] += 'NO_ROAD;SKEW_LINE;'
    f[x['stream_brg'].isna()] += 'NO_FLOW_DIR;'
    f[~x['stream_name_hit'].fillna(False).astype(bool)] += 'STREAM_NAME_MISS;'
    sk = pd.to_numeric(x['skew_deg'], errors='coerce')
    ok = (x['source'] == 'road') & sk.notna() & x['skew_est'].notna()
    f[ok & ((sk - x['skew_est']).abs() > 20)] += 'SKEW_DIFF>20;'
    return f.str.rstrip(';')
