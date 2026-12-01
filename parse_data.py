# -*- coding: utf-8 -*-
"""Parse the PANGAEA file ArcticCentury_nutrients.tab and extract the western section.

Input:  data/ArcticCentury_nutrients.tab
        (included in this repository; source: https://doi.org/10.1594/PANGAEA.947808)
Output: data/ac2021.pkl      — all bottle samples of the expedition
        data/ac2021_west.pkl — western section (AT21_001-5 … AT21_013-1)
                               with an added column NSUM = NO3 + NO2

Also prints basic statistics of the section.
"""
from pathlib import Path
import re

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
DATA = BASE / 'data'
TAB = DATA / 'ArcticCentury_nutrients.tab'

WEST = ['AT21_001-5', 'AT21_002-1', 'AT21_003-1', 'AT21_004-1', 'AT21_005-1',
        'AT21_006-1', 'AT21_007-1', 'AT21_008-1', 'AT21_009-1', 'AT21_010-1',
        'AT21_012-1', 'AT21_013-1']  # station AT21_011 does not exist in the data


def parse_tab(tab_path):
    """PANGAEA .tab -> DataFrame; LOCATION is taken from the Event(s) header block."""
    raw = Path(tab_path).read_text(encoding='utf-8', errors='replace')
    events = {}
    rx = (r'(AT21[\w-]+)\s*\*\s*LATITUDE:\s*([\d.]+)\s*\*\s*LONGITUDE:\s*([\d.]+)'
          r'\s*\*\s*DATE/TIME:\s*(\S+)[^*]*\*\s*ELEVATION:\s*(-?[\d.]+)'
          r'[^*]*\*\s*LOCATION:\s*([^*]+?)\s*\*')
    for m in re.finditer(rx, raw):
        ev, lat, lon, dt, elev, loc = m.groups()
        events[ev] = dict(lat=float(lat), lon=float(lon), date=dt,
                          elev=float(elev), loc=loc)
    lines = raw.splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.startswith('Event\tStation\t'))
    df = pd.read_csv(tab_path, sep='\t', skiprows=hdr, low_memory=False)
    df.columns = [c.strip() for c in df.columns]

    num = ['Latitude', 'Longitude', 'Elevation [m]', 'Press [dbar]',
           'Depth water [m]', 'Temp [°C]', 'Sal', 'DO [ml/l]', 'DO [%]', 'pH',
           'AT [mmol(Eq)/l]', '[PO4]3- [µmol/l]', 'Si(OH)4 [µmol/l]',
           '[NO3]- [µmol/l]', '[NO2]- [µmol/l]', '[NH4]+ [µmol/l]']
    for c in num:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors='coerce')

    def evkey(e):
        """'AT21001-5' in the data -> event key 'AT21_001-5' from the header."""
        m = re.match(r'AT21(\d+)-(\w+)', str(e))
        return f'AT21_{int(m.group(1)):03d}-{m.group(2)}' if m else str(e)

    df['LOCATION'] = df['Event'].map(lambda e: events.get(evkey(e), {}).get('loc'))
    return df


def main():
    if not TAB.exists():
        raise SystemExit('Missing file ' + str(TAB) +
                         '. Download ArcticCentury_nutrients.tab from '
                         'https://doi.org/10.1594/PANGAEA.947808 and put it in data/.')
    DATA.mkdir(exist_ok=True)
    df = parse_tab(TAB)
    df.to_pickle(DATA / 'ac2021.pkl')
    print('ac2021.pkl: %d rows, %d stations' % (len(df), df['Event'].nunique()))

    sec = df[df['Event'].isin(WEST)].copy()
    sec['NSUM'] = sec['[NO3]- [µmol/l]'] + sec['[NO2]- [µmol/l]']
    sec = sec.sort_values('Latitude')
    sec.to_pickle(DATA / 'ac2021_west.pkl')
    Z = 'Depth water [m]'
    print('western section: %d samples, %d stations; latitude %.2f–%.2f; depth %.1f–%.1f m'
          % (len(sec), sec['Event'].nunique(), sec['Latitude'].min(),
             sec['Latitude'].max(), sec[Z].min(), sec[Z].max()))

    # bottom profile from "Elevation of event" (depth = -Elevation)
    bot = sec.groupby('Event').agg(lat=('Latitude', 'mean'),
                                   bottom=('Elevation [m]', 'mean')).sort_values('lat')
    bot['bottom'] = -bot['bottom']
    print('\nBottom profile (Elevation of event):')
    print(bot.round(1).to_string())


if __name__ == '__main__':
    main()
