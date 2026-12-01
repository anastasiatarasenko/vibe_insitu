# -*- coding: utf-8 -*-
"""Map of the 2021 (Arctic Century) and July 2025 sections in a polar
stereographic projection.

Projection: polar stereographic, true scale at 75°N (as in EPSG:3575),
central meridian 45°E. No cartopy needed: the projection is computed
directly and the Natural Earth 10m coastline is downloaded automatically
on the first run (see ne_coast.py).

Run parse_data.py first (needs data/ac2021.pkl).
The 2025 sections are shown schematically by reference point names,
without exact coordinates.

Labels: set LANG = 'ru' to reproduce the Russian report figures.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
from ne_coast import _rings  # Natural Earth 10m coastline (cartopy data)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'figure.dpi': 300})
OUT = BASE / 'figs'
OUT.mkdir(exist_ok=True)
R = 6371.0           # km
LAT_TS = 75.0        # true-scale parallel
LON0 = 45.0          # central meridian
LANG = 'en'          # 'en' or 'ru'


def project(lon, lat):
    """Polar stereographic projection (pole at the top)."""
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    dlam = np.radians(lon - LON0)
    phi = np.radians(lat)
    k = (1.0 + np.sin(np.radians(LAT_TS))) / (1.0 + np.sin(phi))
    rho = R * k * np.cos(phi)
    return rho * np.sin(dlam), -rho * np.cos(dlam)


# ---------- data ----------
allst = pd.read_pickle(BASE / 'data' / 'ac2021.pkl')
allst = allst[allst['LOCATION'].astype(str).str.contains('Barents')]
grp = allst.groupby('Event').agg(lon=('Longitude', 'mean'), lat=('Latitude', 'mean'))
WEST = ['AT21_001-5', 'AT21_002-1', 'AT21_003-1', 'AT21_004-1', 'AT21_005-1',
        'AT21_006-1', 'AT21_007-1', 'AT21_008-1', 'AT21_009-1', 'AT21_010-1',
        'AT21_012-1', 'AT21_013-1']
west = grp[grp.index.isin(WEST)].sort_values('lat')

# 2025: schematic lines by reference point names (no exact coordinates)
sec25 = [((56.6, 80.6), (66.2, 76.6), 'В–А'),
         ((50.6, 79.7), (61.2, 77.1), 'Н–РГ'),
         ((57.2, 80.9), (67.6, 77.1), 'С–Ж')]

# ---------- labels ----------
L = {
    'en': dict(
        lon_fmt='%d°E', lat_fmt='%d°',
        legend1='Arctic Century western section, 2021 (AT21_001-5 – AT21_013-1)',
        legend2='July 2025 sections (schematic): В–А, Н–РГ, С–Ж (as in the Russian report)',
        title=('Sections of 2021 (Arctic Century) and July 2025 in the Barents Sea.\n'
               'Polar stereographic projection (true scale 75°N, central meridian 45°E);\n'
               'coastline: Natural Earth, 10m (cartopy data). The 2025 sections are shown\n'
               'schematically by reference point names'),
        places=[((66.5, 74.9), 'Novaya Zemlya', dict(rotation=48)),
                ((52.0, 82.35), 'Franz Josef Land', dict(ha='center')),
                ((56.2, 79.75), 'Victoria Island', dict(fontsize=6, ha='center', va='top')),
                ((46.5, 74.6), 'Barents Sea', dict(fontsize=8, color='#c0392b', ha='center')),
                ((74.0, 78.6), 'Kara Sea', dict(fontsize=7.5, color='#1e8449', ha='center'))]),
    'ru': dict(
        lon_fmt='%d° в.д.', lat_fmt='%d°',
        legend1='Западный разрез Arctic Century, 2021 г. (AT21_001-5 – AT21_013-1)',
        legend2='Разрезы июля 2025 г. (схема): В–А, Н–РГ, С–Ж',
        title=('Разрезы 2021 г. (Arctic Century) и 2025 г. (июль) в Баренцевом море.\n'
               'Полярная стереографическая проекция (истинный масштаб 75° с.ш., '
               'центральный меридиан 45° в.д.);\nбереговая линия — Natural Earth, 10m '
               '(данные пакета cartopy). Положение разрезов 2025 г. показано '
               'схематично по названиям опорных пунктов'),
        places=[((66.5, 74.9), 'Новая Земля', dict(rotation=48)),
                ((52.0, 82.35), 'Земля Франца-Иосифа', dict(ha='center')),
                ((56.2, 79.75), 'о. Виктория', dict(fontsize=6, ha='center', va='top')),
                ((46.5, 74.6), 'Баренцево море', dict(fontsize=8, color='#c0392b', ha='center')),
                ((74.0, 78.6), 'Карское море', dict(fontsize=7.5, color='#1e8449', ha='center'))]),
}[LANG]

# ---------- figure ----------
fig, ax = plt.subplots(figsize=(7.2, 6.4))
LON_LIM = (40.0, 78.0)
LAT_LIM = (73.5, 82.7)

# grid: meridians every 10°, parallels every 2°
for lon in range(40, 81, 10):
    xs, ys = project([lon, lon], [LAT_LIM[0] - 0.2, LAT_LIM[1] + 0.2])
    ax.plot(xs, ys, color='grey', lw=0.4, ls=':', zorder=0)
for lati in range(74, 83, 2):
    lons = np.arange(LON_LIM[0] - 2, LON_LIM[1] + 2.5, 0.5)
    xs, ys = project(lons, [lati] * len(lons))
    ax.plot(xs, ys, color='grey', lw=0.4, ls=':', zorder=0)
    lx, ly = project(LON_LIM[0] + 0.3, lati)
    ax.text(lx, ly, L['lat_fmt'] % lati, fontsize=5.5, color='grey', ha='left', va='center', zorder=0)
for lon in range(40, 81, 10):
    lx, ly = project(lon, LAT_LIM[0])
    ax.text(lx, ly, L['lon_fmt'] % lon, fontsize=5.5, color='grey', ha='center', va='top', zorder=0)

# land: Natural Earth 10m
from matplotlib.collections import PolyCollection
pad = 8.0
rings = [r for r in _rings()
         if r[:, 0].max() >= LON_LIM[0] - pad and r[:, 0].min() <= LON_LIM[1] + pad
         and r[:, 1].max() >= LAT_LIM[0] - pad and r[:, 1].min() <= LAT_LIM[1] + pad]
xy = []
for r in rings:
    px, py = project(r[:, 0], r[:, 1])
    xy.append(np.column_stack([px, py]))
land = PolyCollection(xy, facecolor='#e6e0d3', edgecolor='#8a8171',
                      linewidths=0.5, zorder=1, closed=True)
ax.add_collection(land)

# 2021 section (western, Arctic Century): red solid line + stations
wx, wy = project(west.lon.values, west.lat.values)
ax.plot(wx, wy, '-', c='#c0392b', lw=1.8, zorder=4)
ax.scatter(wx, wy, c='#c0392b', s=26, zorder=5, edgecolors='black', linewidths=0.4)

# 2025 sections: dashed lines with 'o' markers, one color
C25 = '#0b5394'
for (p1, p2, lab) in sec25:
    xs, ys = project([p1[0], p2[0]], [p1[1], p2[1]])
    ax.plot(xs, ys, ls='--', marker='o', ms=3.5, lw=1.4, c=C25, mfc=C25,
            mec='black', mew=0.4, zorder=4, solid_capstyle='round')
    lx, ly = project((p1[0] + p2[0]) / 2, max(p1[1], p2[1]) + 0.32)
    ax.text(lx, ly, lab, fontsize=7.5, ha='center', color=C25, fontweight='bold', zorder=5)

# place labels
for (lon, lat), text, kw in L['places']:
    x, y = project(lon, lat)
    kw.setdefault('fontsize', 6.5)
    ax.text(x, y, text, zorder=6, **kw)

ax.legend(handles=[
    Line2D([0], [0], c='#c0392b', marker='o', ms=4, lw=1.6, label=L['legend1']),
    Line2D([0], [0], c=C25, ls='--', marker='o', ms=3.5, lw=1.4, label=L['legend2']),
], loc='lower left', fontsize=7, framealpha=0.9)

# limits in projection coordinates
ex, ey = project([LON_LIM[0], LON_LIM[1], LON_LIM[0], LON_LIM[1]],
                 [LAT_LIM[0], LAT_LIM[0], LAT_LIM[1], LAT_LIM[1]])
ax.set_xlim(min(ex) - 60, max(ex) + 60)
ax.set_ylim(min(ey) - 90, max(ey) + 40)
ax.set_aspect('equal')
ax.set_xticks([])
ax.set_yticks([])
ax.set_title(L['title'], fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'fig08_map_sections.png', bbox_inches='tight', pad_inches=0.15)
plt.close()
print('Done: figs/fig08_map_sections.png')
