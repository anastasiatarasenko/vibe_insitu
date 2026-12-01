# Hydrochemistry of the Arctic Century 2021 western section (RSF grant 24-17-00041, "Severny Polus" program)

Code to build two figures for the hydrochemistry report on the support
expeditions of the "Severny Polus" (North Pole) program:

- **fig07_section_AC2021_west.png** — vertical section across the western
  Barents Sea (st. AT21_001-5 … AT21_013-1, August 2021, R/V "Akademik
  Tryoshnikov") for 7 characteristics: temperature, salinity, dissolved O₂
  (ml/l), phosphates, O₂ saturation (%), silicate, NO₃+NO₂. ODV-style
  layout: x-axis is latitude (north on the left), the bottom line follows
  the "Elevation of event" metadata with a dark fill below, sparse labelled
  contour lines.
- **fig08_map_sections.png** — map of the 2021 (Arctic Century) and July
  2025 sections (V–A, NB–RG, S–Z — schematic, by reference point names) in
  a polar stereographic projection (true scale at 75°N, central meridian
  45°E), Natural Earth 10m coastline.

## Data

Bottle data of the Arctic Century expedition (AT21) are included in this
repository (file `data/ArcticCentury_nutrients.tab`):

Gangnus, I., Makhotin, M., Cherniavskaia, E., Hölemann, J.A., Kusse-Tiuz, N.,
Lavinen, N., Malinovskiy, S., Merkulov, V., Ruiz-Castillo, E., Viazigina, N.,
Kassens, H. (2022): Nutrients, oxygen, total alkalinity, pH, and physical
oceanography measured on water bottle samples during Akademik Tryoshnikov
cruise Arctic Century 2021 Expedition (AT21), Arctic Ocean. PANGAEA,
**https://doi.org/10.1594/PANGAEA.947808**

## How to run

```bash
pip install -r requirements.txt
python parse_data.py           # parse .tab -> data/*.pkl + section statistics
python plot_section2021.py      # figs/fig07_section_AC2021_west.png
python plot_map_polar.py        # figs/fig08_map_sections.png
```

On the first run `plot_map_polar.py` automatically downloads the Natural
Earth 10m coastline (~10 MB) into `geo/`.

## Method

- **Section interpolation** — objective analysis (kriging) with a Gaussian
  correlation function: correlation radii 0.4° in latitude and 45 m in
  depth, nugget 0.03. This is a practical analogue of DIVA
  (Data-Interpolating Variational Analysis): the `divand` package cannot be
  installed in the environment, so OA with a Gaussian correlation was
  implemented, which produces smooth fields without overshooting beyond the
  data range. Switch with the `METHOD` constant (`'oi'` — default,
  `'linear'` — linear interpolation on a Delaunay triangulation).
- **Bottom line** — from the PANGAEA station metadata ("Elevation of event",
  depth = −Elevation), not from the deepest sample.
- **Color scales** (as specified for the report): T — jet (−2…3.5 °C);
  S — viridis (32.5…35); O₂ ml/l and PO₄ — white→purple (PO₄ 0…1.75);
  O₂ saturation — white→blue→purple (0…130 %); Si — white→green→blue;
  NO₃+NO₂ — white→orange→red.
- **Contour-fill steps**: T — 0.1 °C; S — 0.05; O₂ ml/l — 0.5; Si — 1 µmol/l;
  O₂ % — 5 %. Contour lines are sparse and labelled (T — every 1 °C,
  S — every 0.5, PO₄ — every 0.25, O₂ % — every 10 %, NO₃+NO₂ — every
  2 µmol/l).
- **Panel plot-area aspect ratio** — 11 : 4.5 (excluding labels and color
  bars), as in the reference ODV figure.
- **Labels** — English by default; set `LANG = 'ru'` in the two plotting
  scripts to reproduce the Russian-labelled figures used in the report.

## Files

| File | Purpose |
| --- | --- |
| `data/ArcticCentury_nutrients.tab` | Source bottle data (PANGAEA, doi:10.1594/PANGAEA.947808) |
| `parse_data.py` | Parse the PANGAEA .tab, extract the western section, statistics |
| `plot_section2021.py` | Fig. 7: 7-parameter ODV-style section |
| `plot_map_polar.py` | Fig. 8: map of the 2021/2025 sections, polar stereographic projection |
| `ne_coast.py` | Natural Earth 10m coastline (cartopy data), no cartopy needed |
