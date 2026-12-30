"""QGIS default styles for review layers, stored in the GeoPackage's layer_styles table (the
table QGIS reads and writes), so the layers open styled.

ras_bridges   deck as a band: line width = deck_width_ft in map units, grey, 50% opacity,
              label conn_name
ras_culverts  connection as a band: width = length_ft (barrel length through the road), same
              look, label conn_name
ras_barrels   each barrel as a band: width = span_ft, same look, label barrel_no
Widths are in map units: the project CRS is in ft, like the width fields.
"""
import sqlite3
from xml.sax.saxutils import escape

STYLES = {
    'ras_bridges': ('deck_width_ft', 'conn_name'),
    'ras_culverts': ('length_ft', 'conn_name'),
    'ras_barrels': ('span_ft', 'barrel_no'),
}
GREY, OPACITY = '128,128,128,255', 0.5


def _qml(width_field, label_field):
    w = escape(f'"{width_field}"', {'"': '&quot;'})
    return f'''<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>
<qgis version="3.34.0" styleCategories="Symbology|Labeling">
 <renderer-v2 type="singleSymbol" symbollevels="0" enableorderby="0" forceraster="0">
  <symbols>
   <symbol type="line" name="0" alpha="{OPACITY}" clip_to_extent="1" force_rhr="0" frame_rate="10" is_animated="0">
    <layer class="SimpleLine" enabled="1" locked="0" pass="0">
     <Option type="Map">
      <Option name="capstyle" type="QString" value="flat"/>
      <Option name="joinstyle" type="QString" value="miter"/>
      <Option name="line_color" type="QString" value="{GREY}"/>
      <Option name="line_style" type="QString" value="solid"/>
      <Option name="line_width" type="QString" value="10"/>
      <Option name="line_width_unit" type="QString" value="MapUnit"/>
     </Option>
     <data_defined_properties>
      <Option type="Map">
       <Option name="name" type="QString" value=""/>
       <Option name="properties" type="Map">
        <Option name="strokeWidth" type="Map">
         <Option name="active" type="bool" value="true"/>
         <Option name="expression" type="QString" value="{w}"/>
         <Option name="type" type="int" value="3"/>
        </Option>
       </Option>
       <Option name="type" type="QString" value="collection"/>
      </Option>
     </data_defined_properties>
    </layer>
   </symbol>
  </symbols>
 </renderer-v2>
 <labeling type="simple">
  <settings calloutType="simple">
   <text-style fieldName="{label_field}" isExpression="0" fontFamily="Arial" fontSize="9" fontSizeUnit="Point" textColor="0,0,0,255" textOpacity="1"/>
   <text-buffer bufferDraw="1" bufferSize="1" bufferSizeUnits="MM" bufferColor="255,255,255,255" bufferOpacity="1"/>
   <placement placement="2" placementFlags="10" dist="0" distUnits="MM" repeatDistance="0"/>
   <rendering obstacle="1" scaleVisibility="0" fontLimitPixelSize="0" upsidedownLabels="0"/>
  </settings>
 </labeling>
 <layerGeometryType>1</layerGeometryType>
</qgis>
'''


_DDL = '''CREATE TABLE IF NOT EXISTS layer_styles (
  id INTEGER PRIMARY KEY AUTOINCREMENT, f_table_catalog TEXT(256), f_table_schema TEXT(256),
  f_table_name TEXT(256), f_geometry_column TEXT(256), styleName TEXT(30), styleQML TEXT,
  styleSLD TEXT, useAsDefault BOOLEAN, description TEXT, owner TEXT(30), ui TEXT(30),
  update_time DATETIME DEFAULT CURRENT_TIMESTAMP)'''


def apply(gpkg, layer):
    """Write / replace the crossr default style for layer (no-op for unstyled layers)."""
    if layer not in STYLES:
        return
    con = sqlite3.connect(gpkg)
    try:
        con.execute(_DDL)
        con.execute("INSERT OR IGNORE INTO gpkg_contents (table_name, data_type, identifier) "
                    "VALUES ('layer_styles', 'attributes', 'layer_styles')")
        g = con.execute('SELECT column_name FROM gpkg_geometry_columns WHERE table_name = ?',
                        (layer,)).fetchone()
        con.execute('DELETE FROM layer_styles WHERE f_table_name = ? AND styleName = ?',
                    (layer, 'crossr'))
        con.execute('UPDATE layer_styles SET useAsDefault = 0 WHERE f_table_name = ?', (layer,))
        con.execute('INSERT INTO layer_styles (f_table_catalog, f_table_schema, f_table_name, '
                    'f_geometry_column, styleName, styleQML, styleSLD, useAsDefault, '
                    'description, owner, ui) VALUES (?,?,?,?,?,?,?,?,?,?,?)',
                    ('', '', layer, g[0] if g else 'geom', 'crossr', _qml(*STYLES[layer]), '',
                     1, 'crossr default', '', ''))
        con.commit()
    finally:
        con.close()
