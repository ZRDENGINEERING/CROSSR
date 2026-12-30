"""Write the RAS structure database into a HEC-RAS geometry (.g##) as SA/2D connections.

  bridges   Connection (Conn Routing Type 33: 2D bridge, pressure/overtopping) + Conn BR: deck (sloped high/low chord) + piers
  culverts  Connection (Conn Routing Type 1) + one Connection Culv record per barrel, each
            with its centerline

Plain-text writer, no dependencies. Weir/embankment profiles are written from the DEM as a
starting point; re-cut them in RAS with Cut Profile from Terrain and save.
"""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

GLOBAL_KEYS = ('BC Line Name=', 'Reference Line Name=', 'Reference Point Name=', 'LCMann Time=',
               'Chan Stop Cuts=', 'Use User Specified Reach Order=', 'GIS Ratio Cuts To Invert=')
BLOCK_END = ('Connection=', 'Storage Area=', 'River Reach=', 'Lateral Structure=') + GLOBAL_KEYS


# ---- fixed-width number formatting ----------------------------------------------------------
def _fw(v, width, prec):
    """Right-justified number in a fixed field, dropping decimals until it fits."""
    v = float(v)
    for p in range(prec, -1, -1):
        s = f'{v:.{p}f}'
        if len(s) <= width:
            return s.rjust(width)
    raise ValueError(f'{v} does not fit in {width} characters')


def _rows(values, width, per_line, prec):
    vals = list(values)
    return [''.join(_fw(v, width, prec) for v in vals[i:i + per_line]) + '\n'
            for i in range(0, len(vals), per_line)]


def _xy_rows(coords):
    """Coordinate pairs: 16-char fields, 4 values (2 points) per line."""
    return _rows([c for xy in coords for c in xy], 16, 4, 8)


def _pad(name, width=16):
    if len(name) > width:
        raise ValueError(f'name longer than {width} chars: {name!r}')
    return name.ljust(width)


def _g(v):
    """Number for comma-separated records: 9.0, 35.3, 392.15."""
    return str(round(float(v), 4))


# ---- blocks ---------------------------------------------------------------------------------
def _header(name, line, up, dn, routing, weir_wd, weir_coef, crest, desc):
    cx, cy = line.interpolate(0.5, normalized=True).coords[0]
    out = [f'Connection={_pad(name)},{round(cx, 4)},{round(cy, 4)}\n',
           f'Connection Desc={desc}\n',
           f'Connection Line={len(line.coords)}\n']
    out += _xy_rows(list(line.coords))
    out += [f'Connection Up SA={_pad(up)}\n',
            f'Connection Dn SA={_pad(dn)}\n',
            f'Conn Routing Type= {routing} \n',
            'Conn Use RC Family=False\n',
            'Conn OverFlow Method 2D=False\n',           # overflow by weir equation
            f'Conn Weir WD={_g(weir_wd)}\n',
            f'Conn Weir Coef={_g(weir_coef)}\n',
            f'Conn Weir SE= {len(crest)} \n']
    out += _rows([v for se in crest for v in se], 8, 10, 3)
    return out


def _cut(line, shift, dem, step):
    """Station / elevation along the line translated by shift (dx, dy), stations 0..L."""
    L = line.length
    st = np.unique(np.append(np.arange(0.0, L, step), L))
    xy = [(p.x + shift[0], p.y + shift[1]) for p in (line.interpolate(s) for s in st)]
    z = dem.sample(xy)
    ok = np.isfinite(z)
    return list(zip(np.round(st[ok], 2), np.round(z[ok], 2)))


def _section(prefix, side, se, L, n):
    out = [f'Conn BR: {prefix} SE={side},{len(se)}\n']
    out += _rows([v for p in se for v in p], 8, 10, 2)
    out += [f'Conn BR: {prefix} Bank Stations={side},0,{_g(L)}\n',
            f'Conn BR: {prefix} Mann={side},1\n']
    out += _rows([0.0, n], 8, 10, 3)
    return out


def bridge_block(b, piers, desc, dem, S):
    """Record layout follows a RAS 7.01-saved geometry: bridge and approach sections cut from
    the DEM on lines parallel to the connection (deck faces at +/- width/2, approach sections
    a further deck_dist_ft out); weir profile left to the deck (Conn Weir SE= 0)."""
    line = b['geom']
    L = line.length
    hc = (float(b['hc_a']), float(b['hc_b']))
    lc = (float(b['lc_a']), float(b['lc_b']))
    skew = float(b['skew_deg']) if np.isfinite(b['skew_deg']) else 0.0
    if isinstance(b.get('deck_sta'), str) and b['deck_sta']:
        sta = [float(v) for v in b['deck_sta'].split(';')]
        hcs = [float(v) for v in b['deck_hc'].split(';')]
    else:
        sta, hcs = [0.0, L], list(hc)
    lcs = [v - float(b['deck_thick_ft']) for v in hcs]
    # Routing Type 33 = 2D bridge, pressure/overtopping (as set in RAS 7.01 on SH37_026)
    out = _header(b['conn_name'], line, b['up_sa'], b['dn_sa'], 33, b['deck_width_ft'],
                  b['weir_coef'], [], desc)
    out += ['Conn HTab FreeFlow Pts= 100 \n',
            'Conn HTab Sub Flow Curves= 60 \n',
            'Conn HTab Sub Flow Pts= 50 \n',
            '\n',
            'Conn Outlet Rating Curve= 0 ,False,,\n',
            'Conn BR: Bridge=-1,0,-1,-1, 0 ,0.3,0.5\n',
            'Conn BR: Pressure-Weir=0.08,,0.25,,0.016\n',
            'Conn BR: Deck Dist Width WeirC Skew NumUp NumDn MinLoCord MaxHiCord MaxSubmerge '
            'Is_Ogee\n',
            f'{_g(b["deck_dist_ft"])},{_g(b["deck_width_ft"])},{_g(b["weir_coef"])},{_g(skew)},'
            f' {len(sta)}, {len(sta)}, , , 0.98, 0, 0,0,,\n']
    for _ in ('upstream', 'downstream'):          # station / high chord / low chord per face
        out += _rows(sta, 8, 10, 2) + _rows(hcs, 8, 10, 2) + _rows(lcs, 8, 10, 2)

    # flow direction: the line runs left -> right looking downstream
    c = np.asarray(line.coords)
    t = (c[-1] - c[0]) / np.linalg.norm(c[-1] - c[0])
    f = np.array([-t[1], t[0]])                    # downstream unit vector
    half, dist = float(b['deck_width_ft']) / 2.0, float(b['deck_dist_ft'])
    n = S.BRIDGE_SECTION_N
    for side, sgn in ((1, -1), (2, 1)):            # 1 = upstream face, 2 = downstream face
        out += _section('BR', side, _cut(line, sgn * half * f, dem, S.STEP_FT), L, n)
    for _, p in piers.sort_values('station_ft').iterrows():
        s = _g(p['station_ft'])
        out.append(f'Conn BR: Pier Skew, UpSta & Num, DnSta & Num=  ,{s}, 2 ,{s}, 2 , 0 , 0 , '
                   f'0 ,,\n')
        w, e = [p['width_ft']] * 2, [p['z_bot'], p['z_top']]
        out += (_rows(w, 8, 10, 2) + _rows(e, 8, 10, 2)) * 2          # upstream, downstream
    out += ['Conn BR: BR Coef=-1 , 0 , 0 ,,,0.8,-1,,0,,0\n', f'Conn BR: BR Skew={_g(skew)}\n']
    for side, sgn in ((1, -1), (2, 1)):            # approach sections
        out += _section('XS', side, _cut(line, sgn * (half + dist) * f, dem, S.STEP_FT), L, n)
    return out


def culvert_block(c, bars, crest, desc, S):
    """Record layout follows a RAS 7.01-saved geometry: one Connection Culv record per barrel
    (count 1), each with its own US/DS station row, barrel line and bottom n."""
    name = c['conn_name']
    bars = bars.sort_values('barrel_no')
    out = _header(name, c['geom'], c['up_sa'], c['dn_sa'], 1, c['length_ft'], S.WEIR_COEF,
                  crest, desc)
    for _, br in bars.iterrows():
        k = int(br['barrel_no'])
        (x0, y0), (x1, y1) = br['geom'].coords[0], br['geom'].coords[-1]   # upstream -> downstream
        # RAS record order: shape, rise, span (span x rise in TxDOT text is run first)
        out.append(f'Connection Culv={int(c["shape_code"])},{_g(c["rise_ft"])},'
                   f'{_g(c["span_ft"])},{_g(c["length_ft"])},{_g(c["manning_n"])},'
                   f'{_g(c["ent_loss"])},{_g(c["exit_loss"])},{int(c["chart"])},'
                   f'{int(c["scale"])},{_g(c["inv_us"])},{_g(c["inv_ds"])}, 1 ,'
                   f'{_pad(f"Culvert #{k}", 12)}, 0 ,,0\n')
        out += _rows([br['station_ft']] * 2, 8, 10, 1)                 # US / DS station
        out.append('Conn Culvert Barrel=1,Barrel#1,2\n')
        out += _xy_rows([(x0, y0), (x1, y1)])
        out.append(f'Conn Culv Bottom n={_g(c["manning_n"])}\n')
    out += ['\n', 'Conn Outlet Rating Curve= 0 ,False,,\n']
    return out


# ---- file ops -------------------------------------------------------------------------------
def _name(line):
    return line.split('=', 1)[1].split(',')[0].strip()


def _drop_connections(lines, names):
    """Remove existing Connection= blocks whose name is in names."""
    out, i, dropped = [], 0, []
    while i < len(lines):
        if lines[i].startswith('Connection=') and _name(lines[i]) in names:
            dropped.append(_name(lines[i]))
            i += 1
            while i < len(lines) and not lines[i].startswith(BLOCK_END):
                i += 1
            continue
        out.append(lines[i])
        i += 1
    return out, dropped


def _insert_at(lines):
    """After the last existing connection block, else before the BC line / reference line /
    global-option section, else end of file."""
    last = None
    for i, l in enumerate(lines):
        if l.startswith('Connection='):
            j = i + 1
            while j < len(lines) and not lines[j].startswith(BLOCK_END):
                j += 1
            last = j
    if last is not None:
        return last
    g = next((i for i, l in enumerate(lines) if l.startswith(GLOBAL_KEYS)), len(lines))
    while g > 0 and lines[g - 1].strip() == '':
        g -= 1
    return g


def _crest(line, dem, step):
    L = line.length
    st = np.unique(np.append(np.arange(0.0, L, step), L))
    z = dem.sample([(line.interpolate(s).x, line.interpolate(s).y) for s in st])
    ok = np.isfinite(z)
    return list(zip(np.round(st[ok], 2), np.round(z[ok], 2))) if ok.sum() >= 2 else None


def write(geom_in, geom_out, bridges, piers, culverts, barrels, dem, S):
    """geom_in existence and RAS_2D_AREA are checked in preflight."""
    geom_in, geom_out = Path(geom_in), Path(geom_out)
    with open(geom_in, encoding='utf-8', errors='replace', newline='') as f:
        raw = f.read()
    eol = '\r\n' if '\r\n' in raw[:5000] else '\n'          # keep RAS's line endings
    lines = raw.splitlines(keepends=True)
    existing = {_name(l) for l in lines if l.startswith('Connection=')}

    blocks, log = [], []
    for kind, df in (('bridge', bridges), ('culvert', culverts)):
        for _, r in df.iterrows():
            name = r['conn_name']
            rec = {'conn_name': name, 'nbi_id': r['nbi_id'], 'type': kind}
            if name in existing and not S.REPLACE_EXISTING:
                log.append({**rec, 'status': 'skipped (exists)'})
                continue
            desc = f'crossr {r["nbi_id"]}'
            if kind == 'bridge':
                if not np.isfinite([r['hc_a'], r['hc_b'], r['lc_a'], r['lc_b']]).all():
                    log.append({**rec, 'status': 'skipped (no DEM deck)'})
                    continue
                sub = piers[piers.conn_name == name]
                blk = bridge_block(r, sub, desc, dem, S)
            else:
                crest = _crest(r['geom'], dem, S.STEP_FT)
                if not np.isfinite(r['rise_ft']):
                    log.append({**rec, 'status': 'skipped (no rise)'})
                    continue
                if crest is None:
                    log.append({**rec, 'status': 'skipped (no DEM)'})
                    continue
                sub = barrels[barrels.conn_name == name]
                blk = culvert_block(r, sub, crest, desc, S)
            blocks.append(blk)
            log.append({**rec, 'status': 'written', 'piers_or_barrels': len(sub)})

    lines, dropped = _drop_connections(lines, {r['conn_name'] for r in log if r['status'] == 'written'})
    at = _insert_at(lines)
    new = [l for blk in blocks for l in blk]
    if new and at < len(lines) and lines[at].strip() != '':
        new.append('\n')
    new = [l[:-1] + eol if l.endswith('\n') else l for l in new]
    lines[at:at] = new

    if geom_out.exists():
        bak = geom_out.with_name(geom_out.name + '.bak')
        shutil.copy2(geom_out, bak)
        print(f'  backup: {bak.name}')
    with open(geom_out, 'w', encoding='utf-8', newline='') as f:
        f.write(''.join(lines))
    hdf = geom_out.with_name(geom_out.name + '.hdf')
    if hdf.exists():
        hdf.replace(hdf.with_name(hdf.name + '.bak'))
        print(f'  stale {hdf.name} -> {hdf.name}.bak (RAS rebuilds it on save)')
    if dropped:
        print(f'  replaced {len(dropped)} existing connection(s)')
    log = pd.DataFrame(log)
    print(f'  {geom_out.name}: {(log.status == "written").sum()} of {len(log)} structures written')
    for _, r in log[log.status != 'written'].iterrows():
        print(f'    {r.conn_name}: {r.status}')
    return log
