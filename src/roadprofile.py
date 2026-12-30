"""DEM road profile across a crossing: roadway edges, gap (opening burned into the DEM) and road
elevation at a station. Shared by structs (culvert inverts) and burn.check (review).

Profile   the connection line extended straight past each end by reach (first entry of
          reaches; the next is tried when a roadway edge isn't found within it), sampled at the
          DEM cell size.
Edges     from the lowest point on the connection line, walk outward each way: up the steep
          rise (steeper than max_grade), then the roadway edge is the first cell whose next
          edge_run cells stay within road grade of it.
Gap       cells between the two edges, kept only if the low is deeper below the straight grade
          line between the edges than gap_tol = max_grade * (edge spacing) / 4 (the most a sag
          vertical curve between +/- max_grade drops below its chord).
Road z    gap found: grade line between the edges; no gap (fill is in the DEM): the profile.
"""
import numpy as np
from shapely.geometry import LineString


class RoadProfile:
    def __init__(self, zfn, cell, reaches=(200.0, 400.0), max_grade=0.06, edge_run=3,
                 flat_tol=0.1):
        self.z, self.cell = zfn, cell
        self.reaches, self.max_grade = reaches, max_grade
        self.edge_run, self.flat_tol = edge_run, flat_tol

    @staticmethod
    def along(line):
        """xy(s) on the line, extended straight past either end."""
        c = np.asarray(line.coords)
        u0 = (c[0] - c[1]) / np.linalg.norm(c[0] - c[1])
        u1 = (c[-1] - c[-2]) / np.linalg.norm(c[-1] - c[-2])
        L = line.length

        def f(s):
            if s < 0:
                return tuple(c[0] + (-s) * u0)
            if s > L:
                return tuple(c[-1] + (s - L) * u1)
            p = line.interpolate(s)
            return (p.x, p.y)
        return f

    def profile(self, line, R):
        st = np.arange(-R, line.length + R + 0.01, self.cell)
        f = self.along(line)
        xy = [f(s) for s in st]
        return st, self.z(xy), LineString(xy)

    def edge(self, z, k, step):
        """Walk from the low k outward (step -1 / +1). Returns (edge index or None, rose)."""
        g, n = self.max_grade, len(z)
        rose, i = False, k
        while 0 <= i + step < n and np.isfinite(z[i + step]):
            j = i + step
            if (z[j] - z[i]) / self.cell > g:
                rose = True
            elif rose:
                run = [i + step * m for m in range(1, self.edge_run + 1)]
                if run[-1] < 0 or run[-1] >= n:
                    return None, rose                      # ran out of profile
                if all(np.isfinite(z[q]) and abs(z[q] - z[i]) <= g * abs(q - i) * self.cell
                       + self.flat_tol for q in run):
                    return i, rose
            i = j
        return None, rose

    def gap(self, st, z, L):
        out = {'road_z_a': np.nan, 'road_z_b': np.nan, 's_edge_a': np.nan, 's_edge_b': np.nan,
               'gap_tol_ft': np.nan, 'gap_a': np.nan, 'gap_b': np.nan, 'gap_width_ft': np.nan,
               'gap_low_z': np.nan, 'gap_depth_ft': np.nan, '_grade': None, '_flags': []}
        on = np.isfinite(z) & (st >= 0) & (st <= L)
        if not on.any():
            out['_flags'].append('NO_DEM_PROFILE')
            return out
        k = np.flatnonzero(on)[np.argmin(z[on])]
        ea, rose_a = self.edge(z, k, -1)
        eb, rose_b = self.edge(z, k, +1)
        if ea is None and rose_a:
            out['_flags'].append('REACH_SHORT_A')
        if eb is None and rose_b:
            out['_flags'].append('REACH_SHORT_B')
        if ea is None or eb is None:
            return out
        sa, sb = st[ea], st[eb]
        grade = lambda s: z[ea] + (z[eb] - z[ea]) * (s - sa) / (sb - sa)
        tol = self.max_grade * (sb - sa) / 4.0
        depth = float(grade(st[k]) - z[k])
        out.update(road_z_a=z[ea], road_z_b=z[eb], s_edge_a=sa, s_edge_b=sb, gap_tol_ft=tol,
                   gap_depth_ft=depth)
        if depth <= tol:
            return out                                     # just road sag
        h = self.cell / 2                                  # gap = cells between the edges
        out.update(gap_a=sa + h, gap_b=sb - h, gap_width_ft=sb - sa - self.cell,
                   gap_low_z=float(z[k]), _grade=grade)
        return out

    def run(self, line):
        """Profile + gap, retrying at the next reach when an edge runs out of profile.
        Returns (gap dict, st, z, profile line, reach used)."""
        for R in self.reaches:
            st, z, prof = self.profile(line, R)
            g = self.gap(st, z, line.length)
            if not any(f.startswith('REACH_SHORT') for f in g['_flags']):
                break
        return g, st, z, prof, R

    def road_z(self, line, s):
        """Road elevation at station s: grade line if a gap is burned in, else the profile.
        Returns (z, burned, flags)."""
        g, st, z, _, _ = self.run(line)
        if g['_grade'] is not None:
            return float(g['_grade'](s)), True, g['_flags']
        ok = np.isfinite(z)
        return (float(np.interp(s, st[ok], z[ok])) if ok.any() else np.nan), False, g['_flags']
