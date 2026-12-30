"""Draft SA/2D connection lines along the road (or a skew line), centered on the crossing:
bridges = Item 49 deck length, culverts = Item 49 + CONN_EXTRA_CULVERT_FT. DEM sampled along
each line for review elevations."""
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import LineString, Point
from shapely.ops import substring


class Dem:
    """Sampler on a DEM dataset preflight already opened and checked."""
    def __init__(self, ds):
        self.src = ds
        self.nodata = ds.nodata

    def sample(self, xy):
        """Elevations at (x, y) points; nodata / off-raster -> nan."""
        out = np.full(len(xy), np.nan)
        for i, v in enumerate(self.src.sample(xy, masked=True)):
            if not np.ma.is_masked(v[0]):
                out[i] = float(v[0])
        return out


_TOUCH = 0.1        # segment endpoints closer than this (CRS units) are the same point


def _chain(roads, rid, s0, want):
    """Road line for one connection: the crossing's TxDOT segment, extended in memory onto
    the touching segment(s) of the same RTE_NM + RDBD_TYPE only where the connection runs
    past a segment end. Returns (line, s0 on that line, road_ids used)."""
    seg = roads.loc[rid]
    key = (seg['RTE_NM'], seg['RDBD_TYPE'])
    same = roads[(roads['RTE_NM'] == key[0]) & (roads['RDBD_TYPE'] == key[1])]
    coords = list(roads.geometry.loc[rid].coords)
    used = [rid]

    def nxt(pt):
        """Unused same-road segment touching pt, oriented to start at pt."""
        for i, g in same.geometry.items():
            if i in used:
                continue
            c = list(g.coords)
            if Point(c[0]).distance(Point(pt)) < _TOUCH:
                return i, c
            if Point(c[-1]).distance(Point(pt)) < _TOUCH:
                return i, c[::-1]
        return None, None

    while s0 - want < 0:                                   # extend back
        i, c = nxt(coords[0])
        if i is None:
            break
        add = LineString(c).length
        coords = c[::-1][:-1] + coords
        s0 += add
        used.append(i)
    while s0 + want > LineString(coords).length:           # extend ahead
        i, c = nxt(coords[-1])
        if i is None:
            break
        coords = coords + c[1:]
        used.append(i)
    return LineString(coords), s0, used


def build_line(dem, along, s0, s_lo, s_hi, open_len, extra, S):
    """Connection = opening length + extra, centered on the crossing.

    along(s) -> (x, y) for station s; valid stations [s_lo, s_hi] (road ends).
    Returns end stations/reasons plus DEM elevations for review."""
    half = open_len / 2.0
    want = half + extra / 2.0
    s_a, s_b = max(s_lo, s0 - want), min(s_hi, s0 + want)
    r_a = 'road_end' if s0 - want < s_lo else 'fixed'
    r_b = 'road_end' if s0 + want > s_hi else 'fixed'

    st = np.arange(s_a, s_b, S.STEP_FT)
    st = np.unique(np.clip(np.concatenate([st, [s_a, s_b, s0 - half, s0 + half]]), s_a, s_b))
    z = dem.sample([along(s) for s in st])

    def win(lo, hi, fn):
        m = (st >= lo) & (st <= hi) & np.isfinite(z)
        return float(fn(z[m])) if m.any() else np.nan

    z_l = win(s_a, s0 - half, np.max)            # approach crest, each side of the opening
    z_r = win(s0 + half, s_b, np.max)
    z_open = win(s0 - half, s0 + half, np.min)
    return {'s_a': float(s_a), 's_b': float(s_b), 'end_a': r_a, 'end_b': r_b,
            'z_end_a': float(z[0]), 'z_end_b': float(z[-1]),
            'z_abut_a': z_l, 'z_abut_b': z_r, 'z_open_min': z_open,
            'open_len_ft': round(2 * half, 1)}


def opening(x, S):
    """Opening width along the road = Item 49 structure length (culverts: between inside
    faces of exterior walls). Falls back to MIN_OPEN_FT."""
    v = x['length_ft']
    if pd.notna(v) and v > 0:
        return float(v), 'item_049'
    return S.MIN_OPEN_FT, 'default'


def run(structs, roads, xings, dem, S):
    """structs: placed structures (one per inventory record); xings: road x NHD crossings,
    used only to count NHD crossings each line covers."""
    m = structs
    roads = roads.set_index('road_id')
    rows = []
    for _, x in m.iterrows():
        open_len, open_src = opening(x, S)
        extra = S.CONN_EXTRA_CULVERT_FT if x['struct_class'] == 'culvert' else S.CONN_EXTRA_BRIDGE_FT
        if x['source'] != 'road' and not np.isfinite(x['road_brg']):
            print(f"  {x['nbi_id']}: no road and no flow direction - no line drawn")
            continue
        if x['source'] == 'road':
            want = open_len / 2.0 + extra / 2.0
            r, s0, used = _chain(roads, int(x['road_id']), float(x['s_road']), want)
            along = lambda s, r=r: (lambda p: (p.x, p.y))(r.interpolate(s))
            res = build_line(dem, along, s0, 0.0, r.length, open_len, extra, S)
            geom = substring(r, res['s_a'], res['s_b'])
            s_center = s0
            road_ids = ','.join(str(i) for i in used)
        else:
            th = np.radians(x['road_brg'])
            u = np.array([np.sin(th), np.cos(th)])
            p0 = np.array([x['geom'].x, x['geom'].y])
            along = lambda s, p0=p0, u=u: tuple(p0 + s * u)
            res = build_line(dem, along, 0.0, -1e9, 1e9, open_len, extra, S)
            geom = LineString([along(res['s_a']), along(res['s_b'])])
            s_center = 0.0
            road_ids = ''
        rows.append({'nbi_id': x['nbi_id'], 'place_id': int(x['place_id']), 'struct_class': x['struct_class'],
                     'n_barrels': x['n_main_spans'] if x['struct_class'] == 'culvert' else np.nan,
                     'facility': x['facility'], 'feature': x['feature'], 'gnis_name': x['gnis_name'],
                     'RTE_NM': x.get('RTE_NM'), 'RDBD_TYPE': x.get('RDBD_TYPE'),
                     'source': x['source'], 'match_by': x['match_by'], 'snap_dist_ft': x['snap_dist_ft'],
                     'road_id': x.get('road_id'), 'road_ids': road_ids, 's_center': s_center,
                     'open_src': open_src, 'length_ft': round(geom.length, 1), **{k: (round(v, 2) if isinstance(v, float)
                                                               else v) for k, v in res.items()},
                     'xing_flags': x['flags'], 'geom': geom})
    cl = gpd.GeoDataFrame(rows, geometry='geom', crs=structs.crs)
    cl.insert(0, 'conn_id', np.arange(len(cl)))
    cl['flags'] = _flags(cl, xings, S)
    print(f'  connection lines: {len(cl)}  ends: '
          f'{pd.concat([cl.end_a, cl.end_b]).value_counts().to_dict()}')
    return cl


def _flags(cl, xings, S):
    f = pd.Series('', index=cl.index, dtype=object)
    f[(cl.end_a == 'road_end') | (cl.end_b == 'road_end')] += 'END_ROAD;'
    f[cl[['z_abut_a', 'z_abut_b', 'z_open_min']].isna().any(axis=1)] += 'NO_DEM;'
    lo, hi = S.CULVERT_LEN_RANGE_FT
    culv = cl.struct_class == 'culvert'
    f[culv & ((cl.open_len_ft < lo) | (cl.open_len_ft > hi))] += f'CULV_LEN_OUTSIDE_{lo:g}-{hi:g};'

    # NHD road x flowline crossings on this line's road segments, inside its extent
    n_x = []
    for _, c in cl.iterrows():
        if c['source'] != 'road' or not len(xings):
            n_x.append(0)
            continue
        ids = [int(i) for i in c['road_ids'].split(',')]
        o = xings[xings.road_id.isin(ids) & (xings.distance(c.geom) < _TOUCH)]
        n_x.append(len(o))
    cl['n_nhd_xings'] = n_x
    f[cl['n_nhd_xings'] > 1] += 'SPANS_OTHER_XING;'

    # connection lines crossing each other
    hits = gpd.sjoin(cl[['conn_id', 'geom']], cl[['conn_id', 'geom']], predicate='crosses')
    hits = hits[hits.conn_id_left != hits.conn_id_right]
    f[cl.conn_id.isin(hits.conn_id_left)] += 'CROSSES_CONN;'
    out = (f + cl['xing_flags'].fillna('').map(lambda s: s + ';' if s else '')).str.rstrip(';')
    cl.drop(columns='xing_flags', inplace=True)
    return out
