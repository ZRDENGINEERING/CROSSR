"""Lidar point cloud along each connection line: bridge deck top and road surface over culverts.

Tiles     LIDAR_TILE_INDEX polygons (TileID) under each connection corridor -> the quarter-quad
          zip holding them (LIDAR_QQ_INDEX) -> LIDAR_URL. Only the needed .laz members are
          pulled out of each zip (HTTP range reads; whole-zip download if the server won't do
          ranges) into the lidar folder, and reused on later runs. A zip already in the
          lidar folder (downloaded by hand) is used instead of the server.
CRS       points are read in the CRS declared in the LAZ header and transformed to the project
          CRS + the DEM's vertical CRS (both declared); stops if the LAZ has no vertical CRS.
Corridor  the connection line extended ROAD_REACH_FT[0] past each end, +/- LIDAR_HALF_WIDTH_FT.
          Station = distance along the line from its start (negative before it).
bridges   LIDAR_DECK_CLASS points within LIDAR_DECK_SEARCH_FT of the line, each point kept
          only by its nearest bridge line (twin structures each have their own record): the
          connection is refit to them in x, y - long-edge (min-width) direction through the points, Item 49 long,
          centered on the lidar extent (approach slabs flown as deck fall outside); median z
          per STEP_FT bin along it = deck top. Decks <= LIDAR_ALIGN_MIN_FT long take only their
          midpoint from the points; direction stays the roadway line's (align = midpoint vs
          axis)
culverts  LIDAR_ROAD_CLASSES points (unclassified + ground): LIDAR_ROAD_PCT percentile per bin
          (low side, so vehicles / rails / signs don't lift it) = road surface. Where the road
          over the culvert was flown as bridge deck (class LIDAR_DECK_CLASS within a bin of the
          center), the deck median is the road surface instead (road_src = deck_class).

Layers    lidar_conn     one row per connection line (conn_id, nbi_id, line length for a
                         staleness check), point counts, deck ends, road z at the line center,
                         deck_line_wkt = bridge connection refit to the deck as flown
          lidar_profile  binned profile points (conn_id, kind, station, z, n)
"""
import io
import os
import urllib.error
import urllib.request
import zipfile

import numpy as np
import pandas as pd
import geopandas as gpd
import shapely
from pyproj import CRS, Transformer
from shapely.geometry import LineString
from shapely.ops import transform as shp_transform

from .roadprofile import RoadProfile


# ---- remote zip -----------------------------------------------------------------------------
# the TxGIO host refuses non-browser user agents (403); a full browser string gets 206
_UA = {'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 '
                     '(KHTML, like Gecko) Chrome/141.0 Safari/537.36'}


def _get(url, headers=None, timeout=300):
    return urllib.request.urlopen(urllib.request.Request(url, headers={**_UA, **(headers or {})}),
                                  timeout=timeout)


class _HttpFile(io.RawIOBase):
    """Seekable read-only file over HTTP range requests. Size and range support come from a
    1-byte ranged GET (some hosts refuse HEAD)."""

    def __init__(self, url):
        self.url, self.pos = url, 0
        with _get(url, {'Range': 'bytes=0-0'}, 60) as r:
            cr = r.headers.get('Content-Range', '')
            self.ranges = r.status == 206 and '/' in cr
            self.size = int(cr.rsplit('/', 1)[1]) if self.ranges else \
                int(r.headers.get('Content-Length') or 0)

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = {0: off, 1: self.pos + off, 2: self.size + off}[whence]
        return self.pos

    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0:
            return 0
        with _get(self.url, {'Range': f'bytes={self.pos}-{self.pos + n - 1}'}) as r:
            data = r.read()
        b[:len(data)] = data
        self.pos += len(data)
        return len(data)


def _open_zip(url, cache_dir):
    """ZipFile on a copy already in cache_dir (e.g. downloaded by hand), else on the remote zip
    (range reads), else on a full download. None if the server refuses the file."""
    local = os.path.join(cache_dir, os.path.basename(url))
    if os.path.exists(local):
        return zipfile.ZipFile(local)
    try:
        f = _HttpFile(url)
    except urllib.error.HTTPError as e:
        print(f'  {os.path.basename(url)}: HTTP {e.code} - skipped (put a browser-downloaded '
              f'copy in {cache_dir} to use it)')
        return None
    except Exception as e:
        raise SystemExit(f'lidar zip not reachable: {url} ({e})')
    if f.ranges:
        return zipfile.ZipFile(io.BufferedReader(f, buffer_size=8 << 20))
    if True:
        print(f'  server has no range reads; downloading {os.path.basename(url)}')
        with _get(url) as r, open(local, 'wb') as out:
            while True:
                buf = r.read(8 << 20)
                if not buf:
                    break
                out.write(buf)
    return zipfile.ZipFile(local)


def fetch(tile_ids, qq_ids, S, folder):
    """Local .laz paths for the tile ids, pulling missing ones from their quarter-quad zips."""
    os.makedirs(folder, exist_ok=True)
    have = {f.lower(): os.path.join(folder, f) for f in os.listdir(folder)
            if f.lower().endswith(('.laz', '.las'))}
    paths, missing = {}, set()
    for t in tile_ids:
        hit = [p for n, p in have.items() if t.lower() in n]
        if hit:
            paths[t] = hit[0]
        else:
            missing.add(t)
    for qq in sorted(qq_ids):
        need = [t for t in missing if t not in paths]
        if not need:
            break
        url = S.LIDAR_URL.format(qq=qq)
        z = _open_zip(url, folder)
        if z is None:
            continue
        names = [n for n in z.namelist() if n.lower().endswith(('.laz', '.las'))]
        got = 0
        for t in need:
            m = [n for n in names if t.lower() in os.path.basename(n).lower()]
            if not m:
                continue
            out = os.path.join(folder, os.path.basename(m[0]))
            print(f'  {os.path.basename(url)} -> {os.path.basename(out)}')
            with z.open(m[0]) as src, open(out, 'wb') as dst:
                while True:
                    buf = src.read(8 << 20)
                    if not buf:
                        break
                    dst.write(buf)
            paths[t] = out
            got += 1
        if not got and names:
            print(f'  {os.path.basename(url)}: no member names contain the tile ids; '
                  f'first members: {names[:5]}')
    left = sorted(set(tile_ids) - set(paths))
    if left:
        raise SystemExit(f'lidar tiles not found in the quarter-quad zips {sorted(qq_ids)}: {left}')
    return paths


# ---- points ---------------------------------------------------------------------------------
def _laz_crs(path):
    import laspy
    with laspy.open(path) as f:
        crs = f.header.parse_crs()
    if crs is None:
        raise SystemExit(f'LAZ has no CRS in its header: {path}')
    crs = CRS.from_user_input(crs)
    if not (crs.is_compound and len(crs.sub_crs_list) > 1):
        raise SystemExit(f'LAZ header has no vertical CRS: {path} ({crs.name})')
    return crs


def read_points(paths, corridors, proj_crs, target_crs, classes):
    """Points of the given classes inside the corridor polygons (project CRS), returned in
    target_crs (project horizontal + DEM vertical): x, y, z, cls arrays."""
    import laspy
    area = shapely.union_all(corridors)
    out = []
    for p in paths:
        lcrs = _laz_crs(p)
        horiz = lcrs.sub_crs_list[0]
        to_laz = Transformer.from_crs(proj_crs, horiz, always_xy=True)
        a_laz = shp_transform(to_laz.transform, area)
        x0, y0, x1, y1 = a_laz.bounds
        back = Transformer.from_crs(lcrs, target_crs, always_xy=True)
        with laspy.open(p) as f:
            for pts in f.chunk_iterator(5_000_000):
                cls = np.asarray(pts.classification)
                x, y = np.asarray(pts.x), np.asarray(pts.y)
                m = np.isin(cls, classes) & (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)
                if not m.any():
                    continue
                m[m] = shapely.contains_xy(a_laz, x[m], y[m])
                if not m.any():
                    continue
                tx, ty, tz = back.transform(x[m], y[m], np.asarray(pts.z)[m])
                out.append(np.column_stack([tx, ty, tz, cls[m]]))
    return np.vstack(out) if out else np.empty((0, 4))


# ---- profiles -------------------------------------------------------------------------------
def _bin(st, z, step, stat):
    if not len(st):
        return []
    k = np.floor(st / step).astype(int)
    rows = []
    for b in np.unique(k):
        m = k == b
        rows.append((round((b + 0.5) * step, 2), round(float(stat(z[m])), 2), int(m.sum())))
    return rows


def _long_edge_dir(xy):
    """Unit direction of the outline edge with the smallest perpendicular width: for a deck,
    its road-parallel edges, whatever the skew of its ends."""
    hull = np.asarray(shapely.convex_hull(shapely.multipoints(xy)).exterior.coords)
    best, d_best = np.inf, np.array([1.0, 0.0])
    for a, b in zip(hull[:-1], hull[1:]):
        e = b - a
        n = np.hypot(*e)
        if n < 1e-9:
            continue
        u = e / n
        width = np.ptp((hull - a) @ np.array([-u[1], u[0]]))
        if width < best:
            best, d_best = width, u
    return d_best


def _fit_deck(xy, direction, length=None, use_direction=False):
    """Deck centerline through the deck points: long-edge direction (min-width edge of the
    points' outline, so skewed parallelogram decks follow their road-parallel edges) through
    their centroid (same sense as direction), or the given direction itself when use_direction. Lidar extent = 0.1 / 99.9 percentile along it. The line is `length`
    long (record deck length) centered on that extent - which leaves approach slabs flown as
    deck outside it - or the full extent when no length is given.
    Returns (line, t, extent) with t = each point's station on the line."""
    c = xy.mean(axis=0)
    if use_direction:                            # keep the given (roadway) direction
        d = np.asarray(direction, float) / np.linalg.norm(direction)
    else:
        d = _long_edge_dir(xy)
        if d @ direction < 0:
            d = -d
    t = (xy - c) @ d
    t0, t1 = np.percentile(t, [0.1, 99.9])
    if length:
        mid = (t0 + t1) / 2
        t0, t1 = mid - length / 2, mid + length / 2
    return (LineString([tuple(c + d * t0), tuple(c + d * t1)]), t - t0,
            float(np.diff(np.percentile(t, [0.1, 99.9]))[0]))


def profiles(conn, pts, S):
    """Per connection line: binned deck / road profiles and summary row."""
    R = S.ROAD_REACH_FT[0]
    summ, prof = [], []
    exts = {}
    for (_, c), line in zip(conn.iterrows(), conn.geometry):
        f = RoadProfile.along(line)
        exts[int(c['conn_id'])] = LineString([f(-R), *line.coords[1:-1], f(line.length + R)])
    # each deck point belongs to the nearest bridge line, so twin structures (one record per
    # bridge) don't share points
    owner = np.full(len(pts), -1)
    bids = [int(i) for i, k in zip(conn['conn_id'], conn['struct_class']) if k == 'bridge']
    dk = pts[:, 3] == S.LIDAR_DECK_CLASS if len(pts) else np.zeros(0, bool)
    if bids and dk.any():
        gp = shapely.points(pts[dk, 0], pts[dk, 1])
        dd = np.column_stack([shapely.distance(exts[i], gp) for i in bids])
        owner[dk] = np.asarray(bids)[np.argmin(dd, axis=1)]
    for (_, c), line in zip(conn.iterrows(), conn.geometry):
        L = line.length
        f = RoadProfile.along(line)
        ext = LineString([f(-R), *line.coords[1:-1], f(L + R)])
        row = {'conn_id': int(c['conn_id']), 'nbi_id': c['nbi_id'],
               'struct_class': c['struct_class'], 'line_len_ft': round(L, 2)}
        flags = []
        g = shapely.points(pts[:, 0], pts[:, 1]) if len(pts) else np.empty(0, dtype=object)
        dist = shapely.distance(ext, g) if len(pts) else np.empty(0)
        near = dist <= S.LIDAR_HALF_WIDTH_FT
        st = shapely.line_locate_point(ext, g[near]) - R if near.any() else np.empty(0)
        z, cls = (pts[near, 2], pts[near, 3]) if near.any() else (np.empty(0), np.empty(0))
        if c['struct_class'] == 'bridge':
            # deck points searched wider than the road corridor: the deck may sit off the
            # TxDOT road line; the connection is refit to the deck as flown (x, y)
            d = (dist <= S.LIDAR_DECK_SEARCH_FT) & (owner == int(c['conn_id'])) \
                if len(pts) else np.zeros(0, bool)
            row['n_deck_pts'] = int(d.sum())
            if d.sum() >= S.LIDAR_MIN_PTS:
                c0, c1 = np.asarray(line.coords[0]), np.asarray(line.coords[-1])
                rec = float(c['open_len_ft']) if c.get('open_src') == 'item_049' else None
                # short decks: midpoint from the points, direction from the roadway line
                short = (rec or 0) and rec <= S.LIDAR_ALIGN_MIN_FT
                if not rec:
                    _, _, ext_len = _fit_deck(pts[d, :2], c1 - c0)
                    short = ext_len <= S.LIDAR_ALIGN_MIN_FT
                if short:
                    p_mid = shapely.line_locate_point(line, shapely.points(pts[d, :2].mean(axis=0)))
                    a_, b_ = (np.asarray(line.interpolate(max(p_mid - 5, 0)).coords[0]),
                              np.asarray(line.interpolate(min(p_mid + 5, L)).coords[0]))
                    dl, t, flown = _fit_deck(pts[d, :2], b_ - a_, rec, use_direction=True)
                else:
                    dl, t, flown = _fit_deck(pts[d, :2], c1 - c0, rec)
                row['align'] = 'midpoint' if short else 'axis'
                row['deck_line_wkt'] = dl.wkt
                row['deck_len_ft'] = round(dl.length, 2)
                row['deck_len_src'] = 'item_049' if rec else 'lidar'
                row['lidar_extent_ft'] = round(flown, 2)
                # where the deck ends fall along the original line (review)
                e = shapely.line_locate_point(ext, shapely.points(np.asarray(dl.coords))) - R
                row['deck_s0'], row['deck_s1'] = round(float(e[0]), 2), round(float(e[1]), 2)
                row['deck_diff_a_ft'] = row['deck_s0']
                row['deck_diff_b_ft'] = round(row['deck_s1'] - L, 2)
                row['deck_offset_ft'] = round(float(ext.distance(dl.interpolate(0.5, normalized=True))), 2)
                keep = (t >= 0) & (t <= dl.length)
                frame = dl
                for s, zz, n in _bin(t[keep], pts[d, 2][keep], S.STEP_FT, np.median):
                    prof.append({'conn_id': row['conn_id'], 'kind': 'deck', 'station': s,
                                 'z': zz, 'n': n, 'geom': frame.interpolate(s)})
            else:
                flags.append('NO_LIDAR_DECK')
        else:
            r = np.isin(cls, S.LIDAR_ROAD_CLASSES)
            row['n_road_pts'] = int(r.sum())
            near_c = np.abs(st - L / 2) <= S.STEP_FT
            deck = near_c & (cls == S.LIDAR_DECK_CLASS)
            mid = r & near_c
            if deck.sum() >= S.LIDAR_MIN_PTS:
                # road over the culvert flown as bridge deck: deck points are the road surface
                row['road_z_center'] = round(float(np.median(z[deck])), 2)
                row['road_src'] = 'deck_class'
            elif mid.sum() >= S.LIDAR_MIN_PTS:
                row['road_z_center'] = round(float(np.percentile(z[mid], S.LIDAR_ROAD_PCT)), 2)
                row['road_src'] = 'road_classes'
            else:
                flags.append('NO_LIDAR_ROAD')
            for s, zz, n in _bin(st[r], z[r], S.STEP_FT,
                                 lambda a: np.percentile(a, S.LIDAR_ROAD_PCT)):
                prof.append({'conn_id': row['conn_id'], 'kind': 'road', 'station': s,
                             'z': zz, 'n': n, 'geom': line.interpolate(min(max(s, 0), L))})
            dk = cls == S.LIDAR_DECK_CLASS
            for s, zz, n in _bin(st[dk], z[dk], S.STEP_FT, np.median):
                prof.append({'conn_id': row['conn_id'], 'kind': 'deck', 'station': s,
                             'z': zz, 'n': n, 'geom': line.interpolate(min(max(s, 0), L))})
        row['flags'] = ';'.join(flags)
        row['geom'] = line
        summ.append(row)
    crs = conn.crs
    s = gpd.GeoDataFrame(summ, geometry='geom', crs=crs)
    p = (gpd.GeoDataFrame(prof, geometry='geom', crs=crs) if prof else
         gpd.GeoDataFrame({'conn_id': [], 'kind': [], 'station': [], 'z': [], 'n': []},
                          geometry=gpd.GeoSeries([], crs=crs)))
    return s, p


def run(conn, tiles, qq, dem_crs, proj_crs, folder, S):
    """conn_lines -> (lidar_conn, lidar_profile)."""
    R = S.ROAD_REACH_FT[0]
    corr = []
    for line, kind in zip(conn.geometry, conn['struct_class']):
        f = RoadProfile.along(line)
        ext = LineString([f(-R), *line.coords[1:-1], f(line.length + R)])
        w = max(S.LIDAR_HALF_WIDTH_FT, S.LIDAR_DECK_SEARCH_FT) if kind == 'bridge' \
            else S.LIDAR_HALF_WIDTH_FT
        corr.append(ext.buffer(w, cap_style='flat'))
    cg = gpd.GeoSeries(corr, crs=conn.crs)
    t = gpd.sjoin(tiles, gpd.GeoDataFrame(geometry=cg), predicate='intersects', how='inner')
    tile_ids = sorted(set(t[S.LIDAR_TILE_FIELD].astype(str)))
    q = gpd.sjoin(qq, tiles[tiles[S.LIDAR_TILE_FIELD].astype(str).isin(tile_ids)]
                  [[tiles.geometry.name]], predicate='intersects', how='inner')
    qq_ids = sorted(set(q[S.LIDAR_QQ_FIELD].astype(str)))
    print(f'  tiles: {len(tile_ids)} in {len(qq_ids)} quarter-quad zip(s)')
    paths = fetch(tile_ids, qq_ids, S, folder)

    dcrs = CRS.from_wkt(dem_crs.to_wkt())
    if not (dcrs.is_compound and len(dcrs.sub_crs_list) > 1):
        raise SystemExit('DEM has no vertical CRS in its header; lidar z needs a declared '
                         'target vertical CRS')
    target = dcrs
    classes = [S.LIDAR_DECK_CLASS, *S.LIDAR_ROAD_CLASSES]
    pts = read_points(sorted(set(paths.values())), corr, proj_crs, target, classes)
    print(f'  points in corridors: {len(pts)}')
    return profiles(conn, pts, S)
