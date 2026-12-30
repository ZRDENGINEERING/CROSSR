"""Structure record prep from the TxDOT bridge inventory (SNBI export, units in feet).

Item numbers below refer to the TxDOT Bridge Inventory, Inspection and Appraisal coding guide.
"""
import re

import numpy as np
import pandas as pd

# Item 5.2 route system -> TxDOT roadway RTE_PRFX candidates. The export mixes TxDOT 2-digit
# codes (15 = FM) with FHWA 1-digit codes (3 = state, 4 = county), so both are mapped.
RTE_SYS = {
    '11': {'IH'}, '12': {'US'}, '13': {'SH'}, '14': {'SL', 'SS'}, '15': {'FM', 'RM'},
    '16': {'PR'}, '17': {'RE'}, '20': {'TL'}, '21': {'CR'}, '25': {'BI'}, '26': {'BU'},
    '27': {'BS'}, '28': {'BF'}, '31': {'CS'},
    '1': {'IH'}, '2': {'US'}, '3': {'SH', 'FM', 'RM', 'SL', 'SS', 'PR', 'RE', 'TL'},
    '4': {'CR'}, '5': {'CS'},
}

# facility-carried text (Item 7) prefixes -> TxDOT RTE_PRFX
FAC_PRFX = {
    'IH': 'IH', 'I': 'IH', 'US': 'US', 'SH': 'SH', 'FM': 'FM', 'RM': 'RM', 'SL': 'SL',
    'LP': 'SL', 'LOOP': 'SL', 'SS': 'SS', 'SPUR': 'SS', 'SP': 'SS', 'PR': 'PR', 'RE': 'RE',
    'BI': 'BI', 'BU': 'BU', 'BS': 'BS', 'BF': 'BF', 'CR': 'CR', 'TL': 'TL',
}
_FAC_RE = re.compile(r'\b(' + '|'.join(sorted(FAC_PRFX, key=len, reverse=True))
                     + r')\s*-?\s*0*(\d+[A-Z]?)\b')

# barrel dimensions in BRDG_DESC: 9' x 6' x 35.3'  /  10' x 8'
_DIM = r"(\d+(?:\.\d+)?)\s*'"
_BARREL_RE = re.compile(_DIM + r'\s*[xX]\s*' + _DIM + r'(?:\s*[xX]\s*' + _DIM + r')?')
CULV_SHAPE = {'1': 'box', '2': 'box', '3': 'pipe', '4': 'pipe', '9': 'other'}   # Item 43.4


def norm_label(s):
    """'IH0035' / 'IH 35' / 'ih-35' -> 'IH35' for loose text comparison."""
    if s is None or (isinstance(s, float) and np.isnan(s)):
        return ''
    s = re.sub(r'[^A-Z0-9]', '', str(s).upper())
    return re.sub(r'(?<=[A-Z])0+(?=\d)', '', s)


def norm_nbr(s):
    """Route number without leading zeros: '00037' -> '37' ('00000' -> '')."""
    if s is None or (isinstance(s, float) and np.isnan(s)):
        return ''
    return str(s).strip().upper().lstrip('0')


def parse_facility(fac):
    m = _FAC_RE.search(str(fac or '').upper())
    if not m:
        return '', ''
    return FAC_PRFX[m.group(1)], m.group(2).lstrip('0')


def parse_barrel(desc):
    """(span, rise, length) in ft from the description text; nan where absent."""
    m = _BARREL_RE.search(str(desc or ''))
    if not m:
        return np.nan, np.nan, np.nan
    return tuple(float(v) if v else np.nan for v in m.groups())


def _s(col):
    return col.astype('string').str.strip().fillna('')


def _n(col):
    return pd.to_numeric(col, errors='coerce')


def prep(src, S):
    """Filter to waterway structures carrying a route; return lean frame (ft)."""
    n0 = len(src)
    svc = _s(src['SRVC_TYPE_UNDER_BRDG']).str[-1:]            # Item 42, 2nd digit
    func = _s(src['STRUC_FUNC'])                              # Item 5.1
    keep = svc.isin(S.SERVICE_UNDER) & (func == S.STRUC_FUNC)
    src = src[keep].copy()
    print(f'  structures in AOI: {n0}; waterway + on-route: {len(src)}')

    out = src[['geom']].copy()
    out['nbi_id'] = _s(src['BRDG_ID'])
    culv = _s(src['CULV_SPAN_TYPE'])                          # Item 43.4, blank on bridges
    out['struct_class'] = np.where(culv != '', 'culvert', 'bridge')
    out['culv_shape'] = culv.map(CULV_SHAPE).fillna('')
    out['culv_type'] = culv + _s(src['CULV_MEMB_TYPE'])
    out['span_type'] = _s(src['SPAN_TYPE']) + _s(src['RDWAY_TYPE']) + _s(src['MEMB_TYPE'])
    out['memb_type'] = _s(src['MEMB_TYPE'])                   # Item 43.1 digits 3-4
    out['appr_memb_type'] = _s(src['MAJR_APRCH_MEMB_TYPE'])   # Item 43.2
    out['sub_main'] = _s(src['SUBSTRUC_MAIN_SPAN_ABOVE'])     # Item 44.1 1st digit (bent type)
    out['sub_appr'] = _s(src['SUBSTRUC_MAJR_SPAN_ABOVE'])     # Item 44.2 1st digit
    out['facility'] = _s(src['FACLTY_CARRD_BY_STRUC'])
    out['feature'] = _s(src['FEAT_INTSECTD'])
    out['location'] = _s(src['LOCN'])
    out['rte_sys'] = _s(src['PRNCPL_INV_RTE'])                # Item 5.2
    out['svc_lvl'] = _s(src['DSGNT_LVL_SRVC'])                # Item 5.3 (8 = frontage)
    out['rte_nbr'] = src['RTE_NBR'].map(norm_nbr)             # Item 5.4
    fac = out['facility'].map(parse_facility)
    out['fac_prfx'] = fac.str[0]
    out['fac_nbr'] = fac.str[1]
    out['service_42'] = svc[keep]

    skew = _n(src['SKEW'])                                    # Item 34 (99 = varies)
    out['skew_deg'] = skew.where(skew != 99)
    out['n_main_spans'] = _n(src['NBR_MAIN_SPANS'])           # culverts: number of boxes
    out['n_appr_spans'] = _n(src['NBR_MAJR_APRCH_SPANS']).fillna(0) + \
        _n(src['NBR_MINR_APRCH_SPANS']).fillna(0)
    out['max_span_ft'] = _n(src['LNGTH_MAX_SPAN'])            # Item 48 (culverts: largest box)
    out['length_ft'] = _n(src['STRUC_LNGTH'])                 # Item 49 (culverts: inside walls)
    out['deck_width_ft'] = _n(src['DECK_WIDTH_OUT_OUT'])      # Item 52 (0 = fill >= 2 ft)
    out['roadway_width_ft'] = _n(src['BRDG_RDWAY_WIDTH_CURB_CURB'])
    out['appr_width_ft'] = _n(src['APRCH_RDWAY_WIDTH'])

    out['desc'] = _s(src['BRDG_DESC'])          # free text; culvert span x rise x length parsed below
    dims = out['desc'].map(parse_barrel)
    is_c = out['struct_class'] == 'culvert'
    out['desc_span_ft'] = np.where(is_c, dims.str[0], np.nan)
    out['desc_rise_ft'] = np.where(is_c, dims.str[1], np.nan)
    out['desc_len_ft'] = np.where(is_c, dims.str[2], np.nan)

    out['year_built'] = _n(src['YR_BLT'])
    out['year_recon'] = _n(src['YR_RECNSTR'])
    out['parallel_101'] = _s(src['PARL_STRUC_DSGNAT'])
    out['traffic_dir_102'] = _s(src['TRFC_DRCT'])

    flags = pd.Series('', index=out.index, dtype=object)
    flags[out['length_ft'].isna() | (out['length_ft'] <= 0)] += 'NO_LENGTH;'
    flags[skew == 99] += 'SKEW_VARIES;'
    flags[out['skew_deg'].isna() & (skew != 99)] += 'NO_SKEW;'
    flags[is_c & (out['n_main_spans'].fillna(0) <= 0)] += 'CULV_NO_BARRELS;'
    out['flags'] = flags.str.rstrip(';')
    cols = [c for c in out.columns if c != 'geom'] + ['geom']
    out = out[cols].set_geometry('geom')
    print(f'  bridges: {(~is_c).sum()}, culverts: {is_c.sum()}')
    return out


def route_prefixes(rte_sys, svc_lvl=None):
    return RTE_SYS.get(str(rte_sys).strip(), set())
