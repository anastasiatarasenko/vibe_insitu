# -*- coding: utf-8 -*-
"""Карта разрезов 2021 (Arctic Century) и 2025 (июль) в полярной
стереографической проекции.

Проекция: polar stereographic, истинный масштаб на параллели 75° с.ш.
(как в EPSG:3575), центральный меридиан 45° в.д. Пакет cartopy не нужен:
проекция посчитана напрямую, береговая линия Natural Earth 10m
скачивается автоматически при первом запуске (см. ne_coast.py).

Сначала запустите parse_data.py (нужен data/ac2021.pkl).
Разрезы 2025 г. показаны схематично по названиям опорных пунктов,
без точных координат.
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
from ne_coast import _rings  # береговая линия Natural Earth 10m (данные cartopy)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'figure.dpi': 300})
OUT = BASE / 'figs'
OUT.mkdir(exist_ok=True)
R = 6371.0          # км
LAT_TS = 75.0        # параллель истинного масштаба
LON0 = 45.0          # центральный меридиан


def project(lon, lat):
    """Полярная стереографическая проекция (полюс сверху)."""
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    dlam = np.radians(lon - LON0)
    phi = np.radians(lat)
    k = (1.0 + np.sin(np.radians(LAT_TS))) / (1.0 + np.sin(phi))
    rho = R * k * np.cos(phi)
    return rho * np.sin(dlam), -rho * np.cos(dlam)


# ---------- данные ----------
allst = pd.read_pickle(BASE / 'data' / 'ac2021.pkl')
allst = allst[allst['LOCATION'].astype(str).str.contains('Barents')]
grp = allst.groupby('Event').agg(lon=('Longitude', 'mean'), lat=('Latitude', 'mean'))
WEST = ['AT21_001-5', 'AT21_002-1', 'AT21_003-1', 'AT21_004-1', 'AT21_005-1',
        'AT21_006-1', 'AT21_007-1', 'AT21_008-1', 'AT21_009-1', 'AT21_010-1',
        'AT21_012-1', 'AT21_013-1']
west = grp[grp.index.isin(WEST)].sort_values('lat')

# 2025: схематичные линии по названиям опорных пунктов (без точных координат)
sec25 = [((56.6, 80.6), (66.2, 76.6), 'В–А'),
         ((50.6, 79.7), (61.2, 77.1), 'Н–РГ'),
         ((57.2, 80.9), (67.6, 77.1), 'С–Ж')]

# ---------- фигура ----------
fig, ax = plt.subplots(figsize=(7.2, 6.4))
LON_LIM = (40.0, 78.0)
LAT_LIM = (73.5, 82.7)

# сетка: меридианы каждые 10°, параллели каждые 2°
for lon in range(40, 81, 10):
    xs, ys = project([lon, lon], [LAT_LIM[0] - 0.2, LAT_LIM[1] + 0.2])
    ax.plot(xs, ys, color='grey', lw=0.4, ls=':', zorder=0)
for lati in range(74, 83, 2):
    lons = np.arange(LON_LIM[0] - 2, LON_LIM[1] + 2.5, 0.5)
    xs, ys = project(lons, [lati] * len(lons))
    ax.plot(xs, ys, color='grey', lw=0.4, ls=':', zorder=0)
    lx, ly = project(LON_LIM[0] + 0.3, lati)
    ax.text(lx, ly, f'{lati}°', fontsize=5.5, color='grey', ha='left', va='center', zorder=0)
for lon in range(40, 81, 10):
    lx, ly = project(lon, LAT_LIM[0])
    ax.text(lx, ly, f'{lon}° в.д.', fontsize=5.5, color='grey', ha='center', va='top', zorder=0)

# суша: Natural Earth 10m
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

# разрез 2021 (западный, Arctic Century): красная сплошная линия + станции
wx, wy = project(west.lon.values, west.lat.values)
ax.plot(wx, wy, '-', c='#c0392b', lw=1.8, zorder=4)
ax.scatter(wx, wy, c='#c0392b', s=26, zorder=5, edgecolors='black', linewidths=0.4)

# разрезы 2025: пунктир с маркерами 'o', один цвет
C25 = '#0b5394'
for (p1, p2, lab) in sec25:
    xs, ys = project([p1[0], p2[0]], [p1[1], p2[1]])
    ax.plot(xs, ys, ls='--', marker='o', ms=3.5, lw=1.4, c=C25, mfc=C25,
            mec='black', mew=0.4, zorder=4, solid_capstyle='round')
    lx, ly = project((p1[0] + p2[0]) / 2, max(p1[1], p2[1]) + 0.32)
    ax.text(lx, ly, lab, fontsize=7.5, ha='center', color=C25, fontweight='bold', zorder=5)


# подписи
def put(lon, lat, text, **kw):
    x, y = project(lon, lat)
    kw.setdefault('fontsize', 6.5)
    ax.text(x, y, text, zorder=6, **kw)


put(66.5, 74.9, 'Новая Земля', rotation=48)
put(52.0, 82.35, 'Земля Франца-Иосифа', ha='center')
put(56.2, 79.75, 'о. Виктория', fontsize=6, ha='center', va='top')
put(46.5, 74.6, 'Баренцево море', fontsize=8, color='#c0392b', ha='center')
put(74.0, 78.6, 'Карское море', fontsize=7.5, color='#1e8449', ha='center')

ax.legend(handles=[
    Line2D([0], [0], c='#c0392b', marker='o', ms=4, lw=1.6,
           label='Западный разрез Arctic Century, 2021 г. (AT21_001-5 – AT21_013-1)'),
    Line2D([0], [0], c=C25, ls='--', marker='o', ms=3.5, lw=1.4,
           label='Разрезы июля 2025 г. (схема): В–А, Н–РГ, С–Ж'),
], loc='lower left', fontsize=7, framealpha=0.9)

# пределы по проекции
ex, ey = project([LON_LIM[0], LON_LIM[1], LON_LIM[0], LON_LIM[1]],
                 [LAT_LIM[0], LAT_LIM[0], LAT_LIM[1], LAT_LIM[1]])
ax.set_xlim(min(ex) - 60, max(ex) + 60)
ax.set_ylim(min(ey) - 90, max(ey) + 40)
ax.set_aspect('equal')
ax.set_xticks([])
ax.set_yticks([])
ax.set_title('Разрезы 2021 г. (Arctic Century) и 2025 г. (июль) в Баренцевом море.\n'
             'Полярная стереографическая проекция (истинный масштаб 75° с.ш., '
             'центральный меридиан 45° в.д.);\nбереговая линия — Natural Earth, 10m '
             '(данные пакета cartopy). Положение разрезов 2025 г. показано '
             'схематично по названиям опорных пунктов', fontsize=8)
fig.tight_layout()
fig.savefig(OUT / 'fig08_map_sections.png', bbox_inches='tight', pad_inches=0.15)
plt.close()
print('Готово: figs/fig08_map_sections.png')
