"""RAS structure database: one row per SA/2D connection, built from conn_lines + nbi_sel + DEM.

Layers
  ras_bridges   connection line (left -> right looking downstream), deck, coefficients, checks
  ras_piers     one point per pier on the bridge line, with station and width
  ras_culverts  connection line, barrel group (shape/span/rise/length/count), inverts (road -
                cover - rise, sloped), checks
  ras_barrels   one line per barrel along the flow direction (future barrel centerlines)

Every derived value has a *_src column: snbi (record), desc (BRDG_DESC text), dem, default.
"""
import re

import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import LineString, Point
from shapely.ops import substring

from .roadprofile import RoadProfile

SHAPE_CODE = {'box': 2, 'pipe': 1}      # HEC-RAS culvert shape codes


# ---- helpers -------------------------------------------------------------------------------
def _num(v):
    try:
        v = float(v)
        return v if np.isfinite(v) else np.nan
    except (TypeError, ValueError):
        return np.nan


def _int(v):
    v = _num(v)
    return int(v) if np.isfinite(v) else 0


def _pos(v):
    v = _num(v)
    return v if v > 0 else np.nan


def orient(line, stream_brg):
    """Reverse the line if needed so it runs left -> right looking downstream.

    NHD flowlines are digitized downstream, so stream_brg is the flow direction."""
    th = np.radians(stream_brg)
    right = np.array([np.cos(th), -np.sin(th)])            # flow vector rotated clockwise
    (x0, y0), (x1, y1) = line.coords[0], line.coords[-1]
    if np.dot([x1 - x0, y1 - y0], right) < 0:
        return LineString(list(line.coords)[::-1]), True
    return line, False


def conn_names(df):
    """<facility><perm#>, max 16 chars, unique: 'FM1699_001'."""
    base = (df['facility'].str.replace(r'[^A-Za-z0-9]', '', regex=True).str.upper()
            + '_' + df['nbi_id'].str[-3:]).str[:16]
    seen, out = {}, []
    for b in base:
        n = seen.get(b, 0)
        seen[b] = n + 1
        out.append(b if n == 0 else f'{b[:13]}_{n}')
    return out


def skew_sign(desc):
    """+1 right-forward, -1 left-forward (TxDOT description text), 0 if not stated."""
    d = str(desc or '').upper()
    if re.search(r'\bR(IGHT)?\s*F(RWD|ORWARD)?\b|\bRFS\b', d):
        return 1
    if re.search(r'\bL(EFT)?\s*F(RWD|ORWARD)?\b|\bLFS\b', d):
        return -1
    return 0


def barrel_dir(line, r):
    """Unit flow direction for barrels: normal to the road line, rotated by Item 34 skew."""
    (x0, y0), (x1, y1) = line.coords[0], line.coords[-1]
    u = np.array([x1 - x0, y1 - y0])
    u = u / np.hypot(*u)
    f = np.array([-u[1], u[0]])                    # left->right looking downstream => f = u rotated +90
    skew = _num(r['skew_deg'])
    if not np.isfinite(skew) or skew == 0:
        return f, ''
    sign = skew_sign(r['desc'])
    if sign == 0:
        return f, 'SKEW_SIDE_UNKNOWN_SQUARE'
    a = -sign * np.radians(skew)                   # right-forward: rotate clockwise
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return rot @ f, 'SKEW_FROM_RECORD'


def deck_thickness(memb, max_span, S):
    """Deck depth (ft) from Item 43.1 member type; beams use span ratio + slab."""
    if memb in S.DECK_THICK_FT:
        return S.DECK_THICK_FT[memb], 'default_type'
    span = _pos(max_span)
    if np.isnan(span):
        return S.DECK_THICK_FT.get('default', 2.5), 'default'
    return round(span / S.DECK_SPAN_RATIO + S.DECK_SLAB_FT, 2), 'default_ratio'


def pier_layout(L, n_main, n_appr, max_span):
    """Pier stations (from the opening start) for main spans of max_span centered in the
    opening, approach spans splitting the remainder evenly on both sides."""
    n_main = _int(n_main)
    n_appr = _int(n_appr)
    n = n_main + n_appr
    if n <= 1 or np.isnan(L):
        return [], ''
    ms = _pos(max_span)
    main_len = n_main * ms if not np.isnan(ms) else np.nan
    flag = ''
    if np.isnan(main_len) or main_len > L + 1.0 or (n_appr == 0 and abs(main_len - L) > 2.0):
        spans = [L / n] * n                                  # inconsistent data: equal spans
        flag = 'PIER_LAYOUT_EQUAL'
    else:
        a = (L - main_len) / n_appr if n_appr else 0.0
        left = n_appr // 2
        spans = [a] * left + [ms] * n_main + [a] * (n_appr - left)
        spans = [s * L / sum(spans) for s in spans]           # absorb rounding
    return list(np.cumsum(spans)[:-1]), flag


# ---- build ---------------------------------------------------------------------------------
def build(conn, nbi, structs, flow, dem, S, lidar=None, lidar_prof=None):
    nb = nbi.drop(columns='geom').drop_duplicates('nbi_id').set_index('nbi_id')
    xi = structs.set_index('place_id')
    rp = RoadProfile(dem.sample, abs(dem.src.res[0]), S.ROAD_REACH_FT, S.ROAD_MAX_GRADE,
                     S.EDGE_RUN, S.FLAT_TOL_FT)
    fl = flow.set_index('fl_idx')
    conn = conn.copy()
    conn['conn_name'] = conn_names(conn.assign(facility=conn['facility'].fillna('')))
    br, piers, cv, barrels = [], [], [], []
    for _, c in conn.iterrows():
        r = nb.loc[c['nbi_id']]
        x = xi.loc[int(c['place_id'])]
        geom, lid, lid_flag = _lidar_for(c, lidar, lidar_prof)
        line, flipped = orient(geom, x['stream_brg'])
        L = line.length
        lid = _lidar_orient(lid, L, flipped)
        z = dem.sample(list(line.coords))
        base = {'conn_name': c['conn_name'], 'nbi_id': c['nbi_id'], 'facility': r['facility'],
                'feature': r['feature'], 'up_sa': S.RAS_2D_AREA, 'dn_sa': S.RAS_2D_AREA,
                'reversed': flipped, 'skew_deg': _num(r['skew_deg']),
                'skew_est': _num(x.get('skew_est')), 'conn_len_ft': round(L, 1)}
        if c['struct_class'] == 'bridge':
            row, pr = _bridge(line, r, dem, S, lid)
            rf = row.pop('_flags')
            br.append({**base, **row, 'flags': _join(c['flags'], lid_flag, rf),
                       'geom': line})
            for p in pr:
                piers.append({'conn_name': c['conn_name'], 'nbi_id': c['nbi_id'], **p})
        else:
            row, bl = _culvert(line, r, x, fl, dem, rp, S, lid)
            rf = row.pop('_flags')
            cv.append({**base, **row, 'flags': _join(c['flags'], lid_flag, rf),
                       'geom': line})
            for b in bl:
                barrels.append({'conn_name': c['conn_name'], 'nbi_id': c['nbi_id'], **b})
    crs = conn.crs
    gdf = lambda rows: gpd.GeoDataFrame(rows, geometry='geom', crs=crs) if rows else \
        gpd.GeoDataFrame({'geom': []}, geometry='geom', crs=crs)
    out = gdf(br), gdf(piers), gdf(cv), gdf(barrels)
    print(f'  bridges: {len(out[0])} ({len(out[1])} piers), culverts: {len(out[2])} '
          f'({len(out[3])} barrels)')
    return out


def _lidar_for(c, lidar, prof):
    """(line, lidar dict, flag). A bridge whose deck was found in the lidar gets its connection
    replaced by the deck line fit to the points (deck_line_wkt, x and y), with the deck profile
    stationed along it. Lidar is ignored (LIDAR_STALE) if built from another lines run."""
    from shapely import wkt
    g = c['geom']
    if lidar is None or c['conn_id'] not in lidar.index:
        return g, None, ''
    s = lidar.loc[c['conn_id']]
    if s['nbi_id'] != c['nbi_id'] or abs(float(s['line_len_ft']) - g.length) > 0.5:
        return g, None, 'LIDAR_STALE'
    p = prof[prof['conn_id'] == c['conn_id']] if prof is not None else None
    out = {'deck': [], 'road_z_center': s.get('road_z_center', np.nan)}
    shift, flag = 0.0, ''
    dl = s.get('deck_line_wkt')
    if c['struct_class'] == 'bridge' and isinstance(dl, str) and dl:
        g0, g = g, wkt.loads(dl)                 # deck profile is already in this line's frame
        m0 = np.asarray(g0.interpolate(0.5, normalized=True).coords[0])
        m1 = np.asarray(g.interpolate(0.5, normalized=True).coords[0])
        v = m1 - m0
        out['move_ft'] = round(float(np.hypot(*v)), 1)
        out['move_dir'] = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW'][
            int(((np.degrees(np.arctan2(v[0], v[1])) % 360) + 22.5) // 45) % 8]
        out['moved_a_ft'] = round(float(s['deck_s0']), 2)
        out['moved_b_ft'] = round(float(s['deck_s1']) - float(s['line_len_ft']), 2)
        flag = 'MOVED_TO_LIDAR_DECK'
    if p is not None and len(p):
        d = p[p['kind'] == 'deck']
        out['deck'] = [(float(a) - shift, float(b)) for a, b in zip(d['station'], d['z'])]
    return g, out, flag


def _lidar_orient(lid, L, flipped):
    """Flip lidar stations when the line was reversed to run left -> right downstream.
    moved_a_ft / moved_b_ft: how far each end moved along the final line, + toward end B."""
    if lid is None:
        return None
    out = dict(lid)
    if flipped:
        out['deck'] = [(L - a, b) for a, b in lid['deck']]
        if 'moved_a_ft' in lid:
            out['moved_a_ft'], out['moved_b_ft'] = -lid['moved_b_ft'], -lid['moved_a_ft']
    out['deck'] = sorted(out['deck'])
    return out


def _join(*flags):
    return ';'.join(f for f in flags if isinstance(f, str) and f)


def _bridge(line, r, dem, S, lid=None):
    """Deck top: lidar deck profile when available (src/lidar.py), else linear between the DEM
    road grade just outside each end (the bare-earth DEM has no deck). Low chord = deck top -
    deck thickness. Piers from the span layout."""
    L = line.length
    flags = []
    pad = S.ABUT_PAD_FT
    # sample the road grade just beyond each end of the opening, along the line direction
    (x0, y0), (x1, y1) = line.coords[0], line.coords[-1]
    u = np.array([x1 - x0, y1 - y0]) / max(L, 1e-9)
    za, zb = dem.sample([tuple(np.array([x0, y0]) - u * pad), tuple(np.array([x1, y1]) + u * pad)])
    st = np.arange(0, L + 0.01, S.STEP_FT)
    zg = dem.sample([(line.interpolate(s).x, line.interpolate(s).y) for s in st])
    z_inv = float(np.nanmin(zg)) if np.isfinite(zg).any() else np.nan
    if not (np.isfinite(za) and np.isfinite(zb)):
        flags.append('NO_DEM_DECK')
    thick, thick_src = deck_thickness(r['memb_type'], r['max_span_ft'], S)
    chord_src = 'dem_linear'
    deck_sta, deck_hc = [0.0, L], [za, zb]
    review = {}
    if lid and len(lid['deck']) >= 2:
        # deck top as flown: binned lidar deck points, interpolated to the line ends
        ds, dz = map(np.asarray, zip(*lid['deck']))
        inner = [(s_, z_) for s_, z_ in zip(ds, dz) if 0 < s_ < L]
        deck_sta = [0.0] + [s_ for s_, _ in inner] + [L]
        deck_hc = [float(np.interp(0.0, ds, dz))] + [z_ for _, z_ in inner] + \
                  [float(np.interp(L, ds, dz))]
        za, zb, chord_src = deck_hc[0], deck_hc[-1], 'lidar_deck'
        flags = [f for f in flags if f != 'NO_DEM_DECK']
    if lid and 'moved_a_ft' in lid:
        # deck moved to the lidar extent: how far each end moved from the record placement
        review = {'move_ft': lid['move_ft'], 'move_dir': lid['move_dir'],
                  'moved_a_ft': lid['moved_a_ft'], 'moved_b_ft': lid['moved_b_ft'],
                  'record_len_ft': r['length_ft']}
    hc_at = lambda s_: float(np.interp(s_, deck_sta, deck_hc))
    lc_a, lc_b = za - thick, zb - thick
    clear = min(deck_hc) - thick - z_inv
    if np.isfinite(clear) and clear <= 0:
        flags.append('LOW_CHORD_BELOW_INVERT')
    elif np.isfinite(clear) and clear < S.MIN_CLEARANCE_FT:
        flags.append(f'CLEARANCE_LT_{S.MIN_CLEARANCE_FT:g}')

    width = _pos(r['deck_width_ft'])
    w_src = 'snbi'
    if np.isnan(width):
        width, w_src = _pos(r['appr_width_ft']), 'snbi_appr'
        flags.append('DECK_WIDTH_FROM_APPROACH')

    stations, lay_flag = pier_layout(L, r['n_main_spans'], r['n_appr_spans'], r['max_span_ft'])
    if lay_flag:
        flags.append(lay_flag)
    piers = []
    n_main, n_appr = _int(r['n_main_spans']), _int(r['n_appr_spans'])
    main_half = n_main * _num(r['max_span_ft']) / 2 if n_appr else L
    for i, s in enumerate(stations):
        # approach-span bents use the approach substructure code when given
        in_main = not (abs(s - L / 2) > main_half + 0.5)
        code = r['sub_main'] if in_main or not r['sub_appr'] else r['sub_appr']
        w = S.PIER_WIDTH_FT.get(code, S.PIER_WIDTH_FT['default'])
        p = line.interpolate(s)
        hc = hc_at(s)
        piers.append({'pier_no': i + 1, 'station_ft': round(s, 2), 'width_ft': w,
                      'width_src': 'default_type' if code in S.PIER_WIDTH_FT else 'default',
                      'bent_type': code, 'z_bot': round(z_inv - S.PIER_BELOW_INVERT_FT, 2),
                      'z_top': round(hc, 2), 'geom': p})

    row = {'deck_width_ft': width, 'deck_width_src': w_src, 'deck_dist_ft': S.DECK_DIST_FT,
           'weir_coef': S.WEIR_COEF, 'deck_thick_ft': thick, 'deck_thick_src': thick_src,
           'memb_type': r['memb_type'], 'hc_a': round(za, 2), 'hc_b': round(zb, 2),
           'lc_a': round(lc_a, 2), 'lc_b': round(lc_b, 2), 'chord_src': chord_src,
           'deck_sta': ';'.join(f'{v:.2f}' for v in deck_sta),
           'deck_hc': ';'.join(f'{v:.2f}' for v in deck_hc), **review,
           'z_invert': round(z_inv, 2), 'clearance_ft': round(clear, 2),
           'n_spans': n_main + n_appr, 'n_piers': len(piers), 'max_span_ft': r['max_span_ft'],
           'open_len_ft': r['length_ft'], '_flags': ';'.join(flags)}
    return row, piers


def _culvert(line, r, x, fl, dem, rp, S, lid=None):
    """Barrel group from the record + description. Inverts top down from the road profile
    (src/roadprofile.py): road at the culvert centerline - CULV_COVER_FT - rise, sloped
    CULV_SLOPE over the barrel length. DEM lows at the barrel ends kept for review only."""
    flags = []
    L = line.length
    n = max(1, _int(r['n_main_spans']))
    span, span_src = _pos(r['desc_span_ft']), 'desc'
    if np.isnan(span):
        span, span_src = _pos(r['max_span_ft']), 'snbi'
    rise, rise_src = _pos(r['desc_rise_ft']), 'desc'
    if np.isnan(rise):
        rise, rise_src = np.nan, ''
        flags.append('NO_RISE')
    blen, len_src = _pos(r['desc_len_ft']), 'desc'
    if np.isnan(blen):
        blen, len_src = _pos(r['deck_width_ft']), 'snbi_deck'
        flags.append('LEN_FROM_DECK_WIDTH')
    if np.isnan(blen):
        blen, len_src = _pos(r['appr_width_ft']), 'snbi_appr'
        flags.append('LEN_FROM_APPROACH')

    # barrel centers at span + interior wall (CULV_WALL_FT); Item 49 is only a check
    wall = S.CULV_WALL_FT if n > 1 else 0.0
    open_len = n * span + (n - 1) * wall
    item49 = _pos(r['length_ft'])
    if np.isfinite(item49) and abs(item49 - open_len) > S.CULV_WALL_FT:
        flags.append('ITEM49_MISMATCH')

    # crest: high point of the DEM along the line within the opening (embankment is in the DEM)
    s_mid = L / 2
    st = np.arange(s_mid - open_len / 2, s_mid + open_len / 2 + 0.01, S.STEP_FT)
    zc = dem.sample([(line.interpolate(s).x, line.interpolate(s).y) for s in st])
    crest = float(np.nanmax(zc)) if np.isfinite(zc).any() else np.nan

    # barrels: square to the road unless the record gives a skew (NHD only says which side
    # is downstream; the line is already oriented left -> right looking downstream)
    fdir, skew_flag = barrel_dir(line, r)
    if skew_flag:
        flags.append(skew_flag)
    first = s_mid - open_len / 2 + span / 2
    bars = []
    for i in range(n):
        s = first + i * (span + wall)
        p = np.array(line.interpolate(s).coords[0])
        bars.append({'barrel_no': i + 1, 'station_ft': round(s, 2), 'span_ft': span, 'rise_ft': rise,
                     'geom': LineString([tuple(p - fdir * blen / 2), tuple(p + fdir * blen / 2)])})

    # inverts, top down: road at the culvert centerline - CULV_COVER_FT - rise, then
    # CULV_SLOPE across the barrel length (upstream end higher)
    road_z, burned, rp_flags = rp.road_z(line, s_mid)
    road_src = 'dem'
    if lid and pd.notna(lid.get('road_z_center', np.nan)):
        road_z, road_src = float(lid['road_z_center']), 'lidar'
    else:
        flags += rp_flags
    inv_mid = road_z - S.CULV_COVER_FT - rise
    inv_us = inv_mid + S.CULV_SLOPE * blen / 2
    inv_ds = inv_mid - S.CULV_SLOPE * blen / 2
    if not np.isfinite(inv_mid):
        flags.append('NO_INVERT')

    # review only: lowest DEM at the barrel inlet / outlet ends
    zu = dem.sample([b['geom'].coords[0] for b in bars])
    zd = dem.sample([b['geom'].coords[-1] for b in bars])
    dem_us = float(np.nanmin(zu)) if np.isfinite(zu).any() else np.nan
    dem_ds = float(np.nanmin(zd)) if np.isfinite(zd).any() else np.nan

    row = {'shape': r['culv_shape'] or 'box', 'shape_code': SHAPE_CODE.get(r['culv_shape'], 2),
           'n_barrels': n, 'span_ft': span, 'span_src': span_src, 'rise_ft': rise,
           'rise_src': rise_src, 'length_ft': blen, 'length_src': len_src,
           'open_len_ft': round(open_len, 1), 'wall_ft': round(wall, 2),
           'manning_n': S.CULV_N, 'ent_loss': S.CULV_ENT_LOSS, 'exit_loss': S.CULV_EXIT_LOSS,
           'chart': S.CULV_CHART, 'scale': S.CULV_SCALE,
           'road_z': round(road_z, 2), 'road_src': road_src, 'burned': burned,
           'inv_us': round(inv_us, 2), 'inv_ds': round(inv_ds, 2), 'inv_src': 'road_cover_slope',
           'inv_us_dem': round(dem_us, 2), 'inv_ds_dem': round(dem_ds, 2),
           'crest': round(crest, 2),
           'weir_profile': 'ras_cut', 'desc': r['desc'], '_flags': ';'.join(flags)}
    return row, bars
