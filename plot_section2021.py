# -*- coding: utf-8 -*-
"""Western section of the Arctic Century 2021 expedition
(st. AT21_001-5 … AT21_013-1) in the ODV style: x-axis is latitude
(north on the left), the bottom line follows the "Elevation of event"
parameter, thin labelled contour lines, custom color scales.

Run parse_data.py first — it creates data/ac2021_west.pkl.

Interpolation: objective analysis (kriging) with a Gaussian correlation
function — a practical analogue of DIVA (the divand package would require
installation). Switch the method with the METHOD constant:
  'oi'     — kriging/OA (default, smooth fields);
  'linear' — linear interpolation (scipy.griddata on a Delaunay triangulation).

Labels: set LANG = 'ru' to reproduce the Russian report figures.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
from scipy.interpolate import griddata

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 8, 'figure.dpi': 300,
})
BASE = Path(__file__).resolve().parent
OUT = BASE / 'figs'
OUT.mkdir(exist_ok=True)
sec = pd.read_pickle(BASE / 'data' / 'ac2021_west.pkl')
T, S, Z = 'Temp [°C]', 'Sal', 'Depth water [m]'
DO, DOP = 'DO [ml/l]', 'DO [%]'
PO4, SI, NSUM = '[PO4]3- [µmol/l]', 'Si(OH)4 [µmol/l]', 'NSUM'

METHOD = 'oi'          # 'oi' (kriging, DIVA analogue) | 'linear' | 'cubic'
LANG = 'en'            # 'en' or 'ru' (Russian labels of the report figures)
L_LAT = 0.40           # correlation radius in latitude, degrees
L_Z = 45.0             # correlation radius in depth, m
NUGGET = 0.03          # relative nugget (measurement noise)


def make_grid(method='oi'):
    """Returns a function (dlat, dz, val, LX, LZ) -> field on the grid."""
    if method in ('linear', 'cubic'):
        return lambda dlat, dz, val, LX, LZ: griddata(
            (dlat, dz), val, (LX, LZ), method=method)

    def oi(dlat, dz, val, LX, LZ):
        # dimensionless coordinates
        sx = (dlat - dlat.mean()) / L_LAT
        sz = (dz - dz.mean()) / L_Z
        X = np.column_stack([sx, sz])
        v = val - val.mean()
        n = len(X)
        D2 = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
        A = np.exp(-D2) + NUGGET * np.eye(n)
        gx = (LX.ravel() - dlat.mean()) / L_LAT
        gz = (LZ.ravel() - dz.mean()) / L_Z
        G = np.column_stack([gx, gz])
        D2g = ((G[:, None, :] - X[None, :, :]) ** 2).sum(-1)   # nodes x stations
        C0 = np.exp(-D2g)
        W = np.linalg.solve(A, C0.T)                            # n x nodes
        return (val.mean() + (W.T @ v)).reshape(LX.shape)
    return oi


interp = make_grid(METHOD)

# labels (English / Russian)
L = {
    'en': dict(
        titles={T: 'a) Temperature, °C', S: 'b) Salinity, PSU',
               DO: 'c) Dissolved O₂, ml/l', PO4: 'd) Phosphates, µmol/l',
               DOP: 'e) O₂ saturation, %', SI: 'f) Silicate, µmol/l',
               NSUM: 'g) NO₃ + NO₂, µmol/l'},
        xlabel='Latitude, °N', ylabel='Depth, m', nodata='no data',
        suptitle=('Western section of the Arctic Century 2021 expedition '
                  '(st. AT21_001-5 – AT21_013-1, August 2021):\n'
                  'from Victoria Island to the Novaya Zemlya slope '
                  '(north on the left); markers at the top — stations')),
    'ru': dict(
        titles={T: 'а) Температура, °C', S: 'б) Солёность, PSU',
                DO: 'в) Растворённый O₂, мл/л', PO4: 'г) Фосфаты, мкмоль/л',
                DOP: 'д) Насыщение O₂, %', SI: 'е) Кремний, мкмоль/л',
                NSUM: 'ж) NO₃ + NO₂, мкмоль/л'},
        xlabel='Широта, ° с.ш.', ylabel='Глубина, м', nodata='нет данных',
        suptitle=('Западный разрез экспедиции Arctic Century 2021 г. '
                  '(ст. AT21_001-5 – AT21_013-1, август 2021 г.):\n'
                  'от о-ва Виктория к свалу глубин Новой Земли '
                  '(север — слева); маркеры сверху — станции')),
}[LANG]

# custom color scales
cmap_wbp = LinearSegmentedColormap.from_list('wbp', ['#ffffff', '#2166ac', '#762a83'])
cmap_bgw = LinearSegmentedColormap.from_list('bgw', ['#ffffff', '#1a9850', '#2166ac'])  # inverted

latg = np.linspace(77.2, 79.95, 110)
zg = np.linspace(0, 380, 78)
LX, LZ = np.meshgrid(latg, zg)
stlats = sec.groupby('Event')['Latitude'].mean().sort_values().values

# bottom profile: "Elevation of event" parameter (depth = -Elevation), ODV style
zmax_st = sec.groupby('Event').agg(lat=('Latitude', 'mean'),
                                   z=('Elevation [m]', 'mean')).sort_values('lat')
zmax_st['z'] = -zmax_st['z']
blats, bzmax = zmax_st.lat.values, zmax_st.z.values
bot_at_lat = np.interp(latg, blats, bzmax, left=bzmax[0], right=bzmax[-1])
mask = LZ > bot_at_lat[None, :]           # masked below the bottom
# bottom polygon: from the left edge along the profile to the right edge, down and back
bx = np.r_[79.95, blats[::-1], 77.2, 77.2, 79.95]
by = np.r_[bzmax[0], bzmax[::-1], bzmax[-1], 380, 380]

# panel order as in the reference ODV figure (T, S / O2, PO4 / O2%, Si) + NO3+NO2
# for each panel: (data, title key, cmap, contourFILL levels, contour LINE levels)
# fill steps as specified: T 0.1; S 0.05; O2 0.5; Si 1; O2% 5
panels = [
    (T,    T,    'jet',     np.arange(-2.0, 3.51, 0.1),
     [-2, -1, 0, 1, 2, 3]),
    (S,    S,    'viridis', np.arange(32.5, 35.01, 0.05),
     [33.0, 33.5, 34.0, 34.5]),
    (DO,   DO,   'Purples', np.arange(6.5, 9.51, 0.5),
     [7.0, 7.5, 8.0, 8.5, 9.0]),
    (PO4,  PO4,  'Purples', np.arange(0.0, 1.76, 0.25),
     [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75]),
    (DOP,  DOP,  cmap_wbp,  np.arange(0, 131, 5),
     [70, 80, 90, 100, 110, 120]),
    (SI,   SI,   cmap_bgw,  np.arange(0, 7.01, 1),
     [1, 2, 3, 4, 5, 6]),
    (NSUM, NSUM, 'OrRd',    np.arange(0, 13.1, 1),
     [2, 4, 6, 8, 10, 12]),
]

# panel plot-area aspect ratio as in the reference figure (11 : 4.5)
PANEL_W, PANEL_H = 11.0, 4.5
DX, DY = 79.95 - 77.2, 380.0
ASPECT = (PANEL_H / PANEL_W) * (DX / DY)

fig, axes = plt.subplots(4, 2, figsize=(12.8, 10.6), sharex=True, sharey=True)
for i, (col, tkey, cmap, levels, clines) in enumerate(panels):
    ax = axes.flat[i]
    d = sec[['Latitude', Z, col]].dropna()
    d = d[d[col].apply(lambda v: np.isfinite(v))]
    if len(d) >= 4:
        G = interp(d['Latitude'].values, d[Z].values, d[col].values, LX, LZ)
        G = np.ma.masked_where(mask, G)     # blank below the bottom
        cf = ax.contourf(LX, LZ, G, levels=levels, cmap=cmap, extend='both')
        cb = plt.colorbar(cf, ax=ax, pad=0.015)
        cb.ax.tick_params(labelsize=6)
        # sparse labelled contour lines (as in the reference ODV figure)
        cs = ax.contour(LX, LZ, G, levels=clines, colors='black', linewidths=0.6)
        lab = [lv for lv in cs.levels if np.any(np.isclose(lv, clines))]
        if lab:
            ax.clabel(cs, levels=lab, fmt='%g', fontsize=5.2, inline=True)
    else:
        ax.text(0.5, 0.5, L['nodata'], ha='center', va='center', transform=ax.transAxes)
    # bottom line on top of the field, dark fill below (ODV style)
    ax.fill(bx, by, facecolor='#7f7f7f', edgecolor='black', lw=1.4, zorder=5)
    ax.plot(stlats, np.zeros(len(stlats)), marker='v', ls='', c='black', ms=3, clip_on=False)
    ax.set_ylim(380, 0)
    ax.set_xlim(79.95, 77.2)   # north on the left
    ax.set_aspect(ASPECT, adjustable='box')  # panel plot area 11 : 4.5
    ax.set_title(L['titles'][tkey], fontsize=8.5)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.2, lw=0.4)
for ax in axes[-1]:
    ax.set_xlabel(L['xlabel'])
for ax in axes[:, 0]:
    ax.set_ylabel(L['ylabel'])
axes.flat[7].set_visible(False)   # empty eighth cell
fig.suptitle(L['suptitle'], fontsize=9.5, y=1.0, va='top')
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(OUT / 'fig07_section_AC2021_west.png', bbox_inches='tight', pad_inches=0.15)
plt.close()
print('Done: figs/fig07_section_AC2021_west.png, interpolation method =', METHOD)
