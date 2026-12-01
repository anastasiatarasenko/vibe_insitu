# -*- coding: utf-8 -*-
"""Западный разрез AC2021 (широтная ось, север слева).

Порядок панелей — как в эталонном рисунке из статьи/отчёта:
  T, S / O2 (мл/л), PO4 / O2 (%), Si / NO3+NO2 (доп. панель).
Ось X: широта убывает слева направо (северные станции слева).

Интерполяция: оптимальная интерполяция (кригинг) с гауссовой
функцией корреляции (аналог DIVA; пакет divand в песочнице
недоступен). Метод переключается константой METHOD.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import pandas as pd
import numpy as np
from scipy.interpolate import griddata

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 8, 'figure.dpi': 300,
})
OUT = '/home/user/tool-results/data-analysis/nps-hydrochem/figs/'
sec = pd.read_pickle('/home/user/tool-results/data-analysis/nps-hydrochem/data/ac2021_west.pkl')
T, S, Z = 'Temp [°C]', 'Sal', 'Depth water [m]'
DO, DOP = 'DO [ml/l]', 'DO [%]'
PO4, SI, NSUM = '[PO4]3- [µmol/l]', 'Si(OH)4 [µmol/l]', 'NSUM'

METHOD = 'oi'          # 'oi' (кригинг/аналог DIVA) | 'linear' | 'cubic'
L_LAT = 0.40           # радиус корреляции по широте, °
L_Z = 45.0             # радиус корреляции по глубине, м
NUGGET = 0.03          # относительный «наггет» (шум измерений)


def make_grid(method='oi'):
    """Возвращает функцию (dlat, dz, val) -> поле на (LX, LZ)."""
    if method in ('linear', 'cubic'):
        return lambda dlat, dz, val, LX, LZ: griddata(
            (dlat, dz), val, (LX, LZ), method=method)
    def oi(dlat, dz, val, LX, LZ):
        # безразмерные координаты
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
        D2g = ((G[:, None, :] - X[None, :, :]) ** 2).sum(-1)   # nodes x n
        C0 = np.exp(-D2g)
        W = np.linalg.solve(A, C0.T)                            # n x nodes
        return (val.mean() + (W.T @ v)).reshape(LX.shape)
    return oi


interp = make_grid(METHOD)

# заказанные палитры
cmap_wbp = LinearSegmentedColormap.from_list('wbp', ['#ffffff', '#2166ac', '#762a83'])
cmap_bgw = LinearSegmentedColormap.from_list('bgw', ['#ffffff', '#1a9850', '#2166ac'])  # инвертирована

latg = np.linspace(77.2, 79.95, 110)
zg = np.linspace(0, 380, 78)
LX, LZ = np.meshgrid(latg, zg)
stlats = sec.groupby('Event')['Latitude'].mean().sort_values().values

# профиль дна: из параметра Elevation of event (PANGAEA), глубина = -Elevation
zmax_st = sec.groupby('Event').agg(lat=('Latitude', 'mean'),
                                   z=('Elevation [m]', 'mean')).sort_values('lat')
zmax_st['z'] = -zmax_st['z']
blats, bzmax = zmax_st.lat.values, zmax_st.z.values
bot_at_lat = np.interp(latg, blats, bzmax,
                       left=bzmax[0], right=bzmax[-1])
mask = LZ > bot_at_lat[None, :]           # ниже дна — маскируем
# полигон дна: от левого края по профилю к правому, вниз и обратно
bx = np.r_[79.95, blats[::-1], 77.2, 77.2, 79.95]
by = np.r_[bzmax[0], bzmax[::-1], bzmax[-1], 380, 380]

# порядок как в эталонном рисунке (T, S / O2, PO4 / O2%, Si), затем NO3+NO2
# шаг заливки задан заказчиком: T 0.1; S 0.05; O2 0.5; Si 1; O2% 5
panels = [
    (T,    'а) Температура, °C',          'jet',     np.arange(-2.0, 3.51, 0.1),
     [-2, -1, 0, 1, 2, 3]),
    (S,    'б) Солёность, PSU',           'viridis', np.arange(32.5, 35.01, 0.05),
     [33.0, 33.5, 34.0, 34.5]),
    (DO,   'в) Растворённый O₂, мл/л',    'Purples', np.arange(6.5, 9.51, 0.5),
     [7.0, 7.5, 8.0, 8.5, 9.0]),
    (PO4,  'г) Фосфаты, мкмоль/л',        'Purples', np.arange(0.0, 1.76, 0.25),
     [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75]),
    (DOP,  'д) Насыщение O₂, %',          cmap_wbp,  np.arange(0, 131, 5),
     [70, 80, 90, 100, 110, 120]),
    (SI,   'е) Кремний, мкмоль/л',        cmap_bgw,  np.arange(0, 7.01, 1),
     [1, 2, 3, 4, 5, 6]),
    (NSUM, 'ж) NO₃ + NO₂, мкмоль/л',      'OrRd',    np.arange(0, 13.1, 1),
     [2, 4, 6, 8, 10, 12]),
]

# пропорции поля каждой панели — как в эталонном рисунке (11 : 4.5)
PANEL_W, PANEL_H = 11.0, 4.5
DX, DY = 79.95 - 77.2, 380.0
ASPECT = (PANEL_H / PANEL_W) * (DX / DY)

fig, axes = plt.subplots(4, 2, figsize=(12.8, 10.6), sharex=True, sharey=True)
for i, (col, title, cmap, levels, clines) in enumerate(panels):
    ax = axes.flat[i]
    d = sec[['Latitude', Z, col]].dropna()
    d = d[d[col].apply(lambda v: np.isfinite(v))]
    if len(d) >= 4:
        G = interp(d['Latitude'].values, d[Z].values, d[col].values, LX, LZ)
        G = np.ma.masked_where(mask, G)     # ниже дна — пусто
        cf = ax.contourf(LX, LZ, G, levels=levels, cmap=cmap, extend='both')
        cb = plt.colorbar(cf, ax=ax, pad=0.015)
        cb.ax.tick_params(labelsize=6)
        # редкие изолинии с подписями (как в эталонном рисунке ODV)
        cs = ax.contour(LX, LZ, G, levels=clines, colors='black', linewidths=0.6)
        lab = [lv for lv in cs.levels if np.any(np.isclose(lv, clines))]
        if lab:
            ax.clabel(cs, levels=lab, fmt='%g', fontsize=5.2, inline=True)
    else:
        ax.text(0.5, 0.5, 'нет данных', ha='center', va='center', transform=ax.transAxes)
    # линия дна поверх поля, под ней — тёмная заливка (стиль ODV)
    ax.fill(bx, by, facecolor='#7f7f7f', edgecolor='black', lw=1.4, zorder=5)
    ax.plot(stlats, np.zeros(len(stlats)), marker='v', ls='', c='black', ms=3, clip_on=False)
    ax.set_ylim(380, 0)
    ax.set_xlim(79.95, 77.2)   # север — слева
    ax.set_aspect(ASPECT, adjustable='box')  # поле панели 11 : 4.5
    ax.set_title(title, fontsize=8.5)
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.2, lw=0.4)
for ax in axes[-1]:
    ax.set_xlabel('Широта, ° с.ш.')
for ax in axes[:, 0]:
    ax.set_ylabel('Глубина, м')
axes.flat[7].set_visible(False)   # пустая восьмая ячейка
fig.suptitle('Западный разрез экспедиции Arctic Century 2021 г. (ст. AT21_001-5 – AT21_013-1, август 2021 г.):\n'
             'от о-ва Виктория к свалу глубин Новой Земли (север — слева); маркеры сверху — станции', fontsize=9.5, y=1.0, va='top')
fig.tight_layout(rect=[0, 0, 1, 0.95])
plt.savefig(OUT + 'fig07_section_AC2021_west.png', bbox_inches='tight', pad_inches=0.15)
plt.close()
print('section figure done, method =', METHOD)
