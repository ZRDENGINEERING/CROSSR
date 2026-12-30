"""Crossing check: the DEM road profile across each structure, compared to how it was placed.

Not wired to main_crossr.py. Reads the RAS structure layers from a crossr review gpkg and the
DEM; returns one row per structure (layer 'xing_check' if written).

Road profile (bridges and culverts)
  The connection line, extended straight 200 ft past each end (ROAD_REACH_FT), sampled at the
  DEM cell size; retried at 400 ft when a roadway edge isn't found within the reach.

Gap
  From the lowest point on the connection line, walk outward each way: up the steep rise
  (steeper than ROAD_MAX_GRADE), then the roadway edge is the first cell whose next EDGE_RUN
  cells stay within road grade of it. Grade line = straight between the two edges. Kept as a
  gap only if the low is deeper below the grade line than gap_tol = ROAD_MAX_GRADE *
  (edge spacing) / 4, the most a sag vertical curve between +/- ROAD_MAX_GRADE can drop below
  its chord, so a road sagging down to the stream never reads as a gap. Edges are reported to
  the DEM cell (+/- half a cell).
  bridges   gap edges vs the deck ends -> GAP_EDGE_A / GAP_EDGE_B when off by more than a cell
  culverts  gap found = burned in the DEM; none = not burned (NOT_BURNED)

Culverts (top down)
  road_z      burned: grade line at the culvert center; not burned: DEM profile there
  baseline    road_z - COVER_FT - rise
  water       lowest DEM on a section parallel to the road through the barrel inlet ends
              (upstream) and outlet ends (downstream); top width = contiguous cells within
              FLAT_TOL_FT of that low (DEMs are hydro-flattened)
  depth       water - baseline; BASELINE_ABOVE_WS_US/DS if < 0, DEPTH_GT_HALF_TOPW_US/DS if
              > half the water top width

End A / B = start / end of the line, which runs left -> right looking downstream; end_a_dir /
end_b_dir give the compass side.
"""
import os

import geopandas as gpd
import numpy as np
import rasterio
from pyproj import CRS
from shapely.geometry import LineString
from shapely.affinity import translate

from ..preflight import dem_vert_units
from ..roadprofile import RoadProfile

_DIRS = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW']


class CrossingCheck:
    ROAD_REACH_FT = (200.0, 400.0)  # profile past each line end: first try, then retry if no
                                    # gap or a side's high point is at the reach end
    WS_REACH_FT = 50.0         # water section: this far past each side of the opening
    ROAD_MAX_GRADE = 0.06      # steepest roadway grade expected locally (sets gap_tol)
    COVER_FT = 2.0             # culvert top below road surface
    FLAT_TOL_FT = 0.1          # DEM 'same elevation' (hydro-flattened water, flat road)
    EDGE_RUN = 3               # cells past an edge that must stay within road grade

    def __init__(self, bridges, culverts, barrels, dem):
        self.bridges, self.culverts, self.barrels = bridges, culverts, barrels
        self.dem = dem
        self.cell = abs(dem.res[0])
        self.rp = RoadProfile(self._z, self.cell, self.ROAD_REACH_FT, self.ROAD_MAX_GRADE,
                              self.EDGE_RUN, self.FLAT_TOL_FT)
        self.result = None

    @classmethod
    def from_gpkg(cls, path, dem_path):
        lyr = {n: gpd.read_file(path, layer=n) for n in
               ('ras_bridges', 'ras_culverts', 'ras_barrels')}
        dem = rasterio.open(dem_path)
        dcrs = CRS.from_wkt(dem.crs.to_wkt())
        horiz = dcrs.sub_crs_list[0] if dcrs.is_compound else dcrs
        if not horiz.equals(lyr['ras_bridges'].crs):
            raise SystemExit(f'DEM CRS {horiz.name} != review layers CRS '
                             f'{lyr["ras_bridges"].crs.name}')
        units, where = dem_vert_units(dem_path, dem)
        if units is None or not any(k in units.lower() for k in ('foot', 'feet', 'ft')):
            raise SystemExit(f'DEM vertical units {units!r} ({where}); need ft: {dem_path}')
        return cls(lyr['ras_bridges'], lyr['ras_culverts'], lyr['ras_barrels'], dem)

    # ---- sampling ------------------------------------------------------------------------
    def _z(self, xy):
        out = np.full(len(xy), np.nan)
        for i, v in enumerate(self.dem.sample(xy, masked=True)):
            if not np.ma.is_masked(v[0]):
                out[i] = float(v[0])
        return out

    def _along(self, line):
        return self.rp.along(line)

    def _profile(self, line, R):
        return self.rp.profile(line, R)

    @staticmethod
    def _compass(line, end):
        c = np.asarray(line.coords)
        mid = np.asarray(line.interpolate(0.5, normalized=True).coords[0])
        v = (c[0] if end == 'a' else c[-1]) - mid
        return _DIRS[int(((np.degrees(np.arctan2(v[0], v[1])) % 360) + 22.5) // 45) % 8]

    # ---- road profile + gap (src/roadprofile.py) -----------------------------------------
    def _gap(self, st, z, L):
        return self.rp.gap(st, z, L)

    # ---- culvert water -------------------------------------------------------------------
    def _water(self, line, offset, a, b):
        """Low and top width on the road-parallel section shifted by offset (dx, dy)."""
        sec = translate(line, *offset)
        st = np.arange(a - self.WS_REACH_FT, b + self.WS_REACH_FT + 0.01, self.cell)
        f = self._along(sec)
        z = self._z([f(s) for s in st])
        if not np.isfinite(z).any():
            return np.nan, np.nan
        k = int(np.nanargmin(z))
        low = z[k]
        wet = np.isfinite(z) & (z <= low + self.FLAT_TOL_FT)
        i0, i1 = k, k
        while i0 - 1 >= 0 and wet[i0 - 1]:
            i0 -= 1
        while i1 + 1 < len(z) and wet[i1 + 1]:
            i1 += 1
        return float(low), (i1 - i0 + 1) * self.cell

    # ---- run -----------------------------------------------------------------------------
    def _base(self, r, kind, line, a, b, st, z, prof):
        g = self._gap(st, z, line.length)
        flags = list(g.pop('_flags'))
        grade = g.pop('_grade')
        placed_c = (a + b) / 2
        row = {'conn_name': r['conn_name'], 'nbi_id': r['nbi_id'], 'kind': kind,
               'end_a_dir': self._compass(line, 'a'), 'end_b_dir': self._compass(line, 'b'),
               'placed_a': a, 'placed_b': b, 'placed_width_ft': b - a, **g}
        if np.isfinite(g['gap_a']):
            row['gap_offset_ft'] = (g['gap_a'] + g['gap_b']) / 2 - placed_c
            row['edge_diff_a_ft'] = g['gap_a'] - a
            row['edge_diff_b_ft'] = g['gap_b'] - b
        else:
            row['gap_offset_ft'] = row['edge_diff_a_ft'] = row['edge_diff_b_ft'] = np.nan
        return row, flags, grade

    def _road(self, r, kind, line, a, b):
        """Profile at the first reach; retry at the next if no gap or a reach is short."""
        for R in self.ROAD_REACH_FT:
            st, z, prof = self._profile(line, R)
            row, flags, grade = self._base(r, kind, line, a, b, st, z, prof)
            if not any(f.startswith('REACH_SHORT') for f in flags):
                break
        row['reach_ft'] = R
        return row, flags, grade, prof, st, z

    def run(self):
        rows = []
        for _, r in self.bridges.iterrows():
            line = r.geometry
            row, flags, _, prof, _, _ = self._road(r, 'bridge', line, 0.0, line.length)
            if np.isnan(row['gap_a']):
                flags.append('NO_GAP')
            else:
                if abs(row['edge_diff_a_ft']) > self.cell:
                    flags.append('GAP_EDGE_A')
                if abs(row['edge_diff_b_ft']) > self.cell:
                    flags.append('GAP_EDGE_B')
            rows.append({**row, 'flags': ';'.join(flags), 'geom': prof})

        bars = self.barrels
        for _, r in self.culverts.iterrows():
            line = r.geometry
            L = line.length
            half = float(r['open_len_ft']) / 2
            a, b = L / 2 - half, L / 2 + half
            row, flags, grade, prof, st, z = self._road(r, 'culvert', line, a, b)
            row['burned'] = bool(np.isfinite(row['gap_a']))
            if not row['burned']:
                flags.append('NOT_BURNED')
            rise = float(r['rise_ft']) if r['rise_ft'] is not None else np.nan
            if grade:                                     # burned: grade line at center
                road_z = grade(L / 2)
            else:                                         # fill in the DEM: profile at center
                ok = np.isfinite(z)
                road_z = float(np.interp(L / 2, st[ok], z[ok])) if ok.any() else np.nan
            base_inv = road_z - self.COVER_FT - rise
            row.update(road_z=road_z, rise_ft=rise, baseline_inv=base_inv,
                       inv_us_dem=r['inv_us'], inv_ds_dem=r['inv_ds'])
            b_ = bars[bars['conn_name'] == r['conn_name']]
            if len(b_):
                mid = np.array([np.asarray(g.interpolate(0.5, normalized=True).coords[0])
                                for g in b_.geometry]).mean(axis=0)
                for side, end in (('us', 0), ('ds', -1)):
                    p = np.array([g.coords[end] for g in b_.geometry]).mean(axis=0)
                    ws, topw = self._water(line, tuple(p - mid), a, b)
                    depth = ws - base_inv
                    row.update({f'ws_{side}': ws, f'topw_{side}_ft': topw,
                                f'depth_{side}_ft': depth})
                    if np.isfinite(depth) and depth < 0:
                        flags.append(f'BASELINE_ABOVE_WS_{side.upper()}')
                    if np.isfinite(depth) and np.isfinite(topw) and depth > topw / 2:
                        flags.append(f'DEPTH_GT_HALF_TOPW_{side.upper()}')
            rows.append({**row, 'flags': ';'.join(flags), 'geom': prof})

        crs = self.bridges.crs if len(self.bridges) else self.culverts.crs
        out = gpd.GeoDataFrame(rows, geometry='geom', crs=crs)
        num = out.select_dtypes('number').columns
        out[num] = out[num].round(2)
        self.result = out
        print(f'  xing_check: {len(out)} structures, '
              f'{(out["flags"].str.len() > 0).sum()} flagged')
        return out

    def write(self, path, layer='xing_check'):
        self.result.to_file(path, layer=layer, driver='GPKG')
        print(f'  -> {layer}: {len(self.result)} features  ({os.path.basename(path)})')
