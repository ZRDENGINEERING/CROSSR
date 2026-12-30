"""PostGIS reads clipped to the AOI. psycopg2 + libpq env vars (PGHOST/PGPORT/PGUSER/PGPASSWORD)."""
import warnings

import geopandas as gpd
import psycopg2
from pyproj import CRS


def connect(dbname):
    return psycopg2.connect(dbname=dbname)


def _q(name):
    return '"' + name.replace('"', '""') + '"'


def table_columns(conn, schema, table):
    with conn.cursor() as cur:
        cur.execute("""SELECT column_name FROM information_schema.columns
                       WHERE table_schema = %s AND table_name = %s
                       ORDER BY ordinal_position""", (schema, table))
        cols = [r[0] for r in cur.fetchall()]
    if not cols:
        raise ValueError(f'Table not found: "{schema}"."{table}"')
    return cols


def table_srid(conn, schema, table, geom_col):
    with conn.cursor() as cur:
        cur.execute('SELECT Find_SRID(%s, %s, %s)', (schema, table, geom_col))
        return cur.fetchone()[0]


def read_in_aoi(src, aoi_geom, aoi_crs, out_crs, columns=None, srid=None):
    """Rows of src=(db, schema, table, geom_col) intersecting aoi_geom (shapely, aoi_crs).

    Geometry comes back 2D (Z/M dropped) as column 'geom' in out_crs. srid: the table's SRID
    if already known (preflight), else looked up."""
    db, schema, table, gcol = src
    with connect(db) as conn:
        srid = srid or table_srid(conn, schema, table, gcol)
        cols = columns or [c for c in table_columns(conn, schema, table) if c != gcol]
        sel = ', '.join(f't.{_q(c)}' for c in cols)
        g = f't.{_q(gcol)}'
        aoi = 'ST_Transform(ST_GeomFromText(%(wkt)s, %(aoi_srid)s), %(srid)s)'
        sql = (f'SELECT {sel}, ST_Force2D({g}) AS geom '
               f'FROM {_q(schema)}.{_q(table)} t '
               f'WHERE {g} && {aoi} AND ST_Intersects({g}, {aoi})')
        aoi_srid = CRS.from_user_input(aoi_crs).to_epsg()
        if aoi_srid is None:
            raise SystemExit(f'AOI CRS has no EPSG code for PostGIS: {aoi_crs}')
        params = {'wkt': aoi_geom.wkt, 'aoi_srid': aoi_srid, 'srid': int(srid)}
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', UserWarning)   # pandas: non-SQLAlchemy connection
            gdf = gpd.read_postgis(sql, conn, geom_col='geom', params=params, crs=srid)
    print(f'  {schema}.{table}: {len(gdf)} rows in AOI')
    return gdf if gdf.crs.equals(out_crs) else gdf.to_crs(out_crs)
