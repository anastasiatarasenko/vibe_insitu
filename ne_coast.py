# -*- coding: utf-8 -*-
"""Береговая линия Natural Earth 10m (те же данные, что использует пакет cartopy
для coastline('10m')). Пакет cartopy не требуется: полигоны рисуются напрямую
в matplotlib. При первом запуске файл geojson автоматически скачивается.
"""
import json
import os
import urllib.request
from pathlib import Path

import numpy as np
from matplotlib.collections import PolyCollection

_GEO_DIR = Path(__file__).resolve().parent / 'geo'
_GEOJSON = _GEO_DIR / 'ne_10m_land.geojson'
_URL = ('https://raw.githubusercontent.com/nvkelso/natural-earth-vector/'
        'master/geojson/ne_10m_land.geojson')
_CACHE = None


def _ensure_geojson():
    if not _GEOJSON.exists():
        _GEO_DIR.mkdir(parents=True, exist_ok=True)
        print('Скачиваю береговую линию Natural Earth 10m (~10 МБ)…')
        urllib.request.urlretrieve(_URL, _GEOJSON)
        print('Сохранено в', _GEOJSON)


def _rings():
    """Все внешние контуры суши (exterior rings) из ne_10m_land.geojson."""
    global _CACHE
    if _CACHE is None:
        _ensure_geojson()
        with open(_GEOJSON, encoding='utf-8') as f:
            gj = json.load(f)
        rings = []
        for feat in gj['features']:
            g = feat.get('geometry')
            if g is None:
                continue
            if g['type'] == 'Polygon':
                polys = [g['coordinates']]
            elif g['type'] == 'MultiPolygon':
                polys = g['coordinates']
            else:
                continue
            for poly in polys:
                rings.append(np.asarray(poly[0], dtype=float))  # внешний контур
        _CACHE = rings
    return _CACHE


def add_land(ax, facecolor='#e6e0d3', edgecolor='#8a8171', lw=0.5,
             zorder=1, extent=(5, 145, 64, 88)):
    """Заливка суши по береговой линии Natural Earth 10m.

    extent=(lon0, lon1, lat0, lat1) — грубый фильтр по bbox (для скорости;
    фактически клиппинг выполняет matplotlib по границам осей).
    """
    x0, x1, y0, y1 = extent
    pad = 10.0
    rings = [r for r in _rings()
             if r[:, 0].max() >= x0 - pad and r[:, 0].min() <= x1 + pad
             and r[:, 1].max() >= y0 - pad and r[:, 1].min() <= y1 + pad]
    pc = PolyCollection(rings, facecolor=facecolor, edgecolor=edgecolor,
                        linewidths=lw, zorder=zorder, closed=True)
    ax.add_collection(pc)
    return pc
