"""Road x stream crossings that have no inventory structure: candidate culvert locations for
terrain burning. Separate from the select -> write workflow; reuses its road and flowline
prep and crossing geometry, writes nothing on its own.

Two ways in:
    CulvertCandidates.from_gpkg(path)        crossr review gpkg after 'lines' has run
    CulvertCandidates(roads, flowlines, inventory).run()
        roads       match.prep_roads output (needs road_id, RTE_NM, RDBD_TYPE, ...)
        flowlines   match.prep_flowlines output (needs fl_idx, fl_id, gnis_name, ftype)
        inventory   optional; inventory structure footprints (connection lines, or any
                    geometry); crossings within MATCH_TOL of one are already covered
"""
import geopandas as gpd

from .. import match


class CulvertCandidates:
    MATCH_TOL = 1.0          # CRS units: crossing this close to a structure footprint = covered

    def __init__(self, roads, flowlines, inventory=None):
        self.roads = roads
        self.flowlines = flowlines
        self.inventory = inventory
        self.candidates = None

    @classmethod
    def from_gpkg(cls, path):
        """Candidates from a crossr review gpkg: 'crossings' not covered by a 'conn_lines'
        footprint."""
        obj = cls(gpd.read_file(path, layer='roads'), gpd.read_file(path, layer='flowlines'),
                  gpd.read_file(path, layer='conn_lines'))
        x = gpd.read_file(path, layer='crossings')
        obj.candidates = obj._uncovered(x)
        return obj

    def _uncovered(self, x):
        if self.inventory is None or not len(self.inventory) or not len(x):
            return x.reset_index(drop=True)
        near = gpd.sjoin_nearest(x[['xing_id', x.geometry.name]],
                                 self.inventory[[self.inventory.geometry.name]],
                                 max_distance=self.MATCH_TOL, how='inner')
        return x[~x['xing_id'].isin(near['xing_id'])].reset_index(drop=True)

    def run(self):
        """All road x flowline intersections not covered by an inventory structure."""
        self.candidates = self._uncovered(match.find_crossings(self.roads, self.flowlines))
        print(f'  culvert candidates: {len(self.candidates)}')
        return self.candidates
