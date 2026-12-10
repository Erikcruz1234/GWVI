# GWVI — Glacier Water Vulnerability Index for Peruvian river basins

Code accompanying the manuscript *"Robust prioritization of river basins for adaptation to glacier retreat in Peru under methodological and climate uncertainty"*.

The Glacier Water Vulnerability Index (GWVI) ranks glacier-related water risk in the 20 Peruvian hydrographic units that contain at least 1 km² of glacier ice. It follows the IPCC risk framework (hazard, exposure, sensitivity, lack of adaptive capacity), uses eight open-data indicators, literature-informed AHP weights and a non-compensatory geometric aggregation, and propagates uncertainty through 10,000 index configurations. Each configuration is recomputed for 2050 with CMIP6-driven glacier projections (OGGM), using a like-for-like baseline that separates climate effects from changes of indicator. The index is also compared, as an exploratory check, with independent records (water-related social conflicts and drought emergency declarations).

## Pipeline

| Script | Purpose | Main outputs (`salidas/`) |
|---|---|---|
| `scripts/01_prepare_indicators.py` | Builds all basin indicators: glacier ice (INAIGEM INGLOG II, clean + debris-covered), geodetic mass balance (Hugonnet et al., 2021, via OGGM/RGI 6.0), ice volume (Farinotti et al., 2019), WorldPop population, storage (ANA), PISCO_HyM runoff and precipitation, ERA5-Land (alternative), poverty | `indicadores_base.csv`, `cuencas_dominio.gpkg` |
| `scripts/00_licensed_demand_ana.py` | Sums licensed consumptive water-use volumes per basin through the ANA SNIRH ArcGIS REST service (run after a first pass of script 01, then re-run 01) | `demanda_licenciada_ana.csv` |
| `scripts/02_index_uncertainty.py` | AHP weights, GWVI, 10,000-configuration Monte Carlo, priority classes, first-order sensitivity indices | `IVHG_resultados.csv`, `sensibilidad_primer_orden.csv`, `mc_rangos.npy` |
| `scripts/03_external_validation_data.py` | Parses Ombudsman conflict reports and Supreme Decree 116-2026-PCM; assigns them to basins | `validacion_externa.csv`, `conflictos_agua_asignados.csv` |
| `scripts/04_cmip6_projections.py` | Basin aggregation of OGGM v1.6 CMIP6 glacier projections (5 GCMs × SSP1-2.6/SSP5-8.5) | `proyecciones_oggm_*.csv` |
| `scripts/05_validation_and_2050.py` | Comparison statistics and 2050 ranking of the reference configuration | `validacion_resultados.csv`, `escenario_2050.csv` |
| `scripts/06_figures.py` | Manuscript figures (TIFF 600 dpi + PDF) and graphical abstract | `figures/` |
| `scripts/07_robustness_2050.py` | Recomputes the 10,000 configurations for observed conditions, the like-for-like baseline (2000–2020) and 2050; probability of ranking in the top five | `robustez_2050.csv`, `mc_2050_rangos.npz` |
| `scripts/08_figures_2050.py` | 2050 priorities and external-comparison figures | `figures/` |
| `gee/*.js` | Google Earth Engine scripts that export the ERA5-Land basin series and trend rasters (alternative hydroclimate source) | CSV/GeoTIFF exported to Google Drive |

Run order: `01 → 00 → 01 → 02 → 03 → 04 → 05 → 06 → 07 → 08`. The Monte Carlo uses a fixed seed (20261129), so results are reproducible.

```bash
pip install -r requirements.txt
export IVHG_DATA=/path/to/raw/data      # Windows PowerShell: $env:IVHG_DATA="D:\path\to\raw\data"
python scripts/01_prepare_indicators.py
```

## Input data

Raw inputs are not redistributed here; all are openly available from their providers. `IVHG_DATA` (default `data/raw/`) must contain:

- INAIGEM (2023) glacier inventory INGLOG II (`Glaciares2020.shp`) and INAIGEM (2018) inventory (`glaciares_shape.shp`).
- ANA hydrographic units (`zipfolder55/UnidadesHidrograficas.shp`), reservoirs and dams.
- OGGM / RGI 6.0 glacier statistics for RGI region 16 (`farinotti_rgi16.csv`, includes the Hugonnet et al. 2021 mass balance and Farinotti et al. 2019 volume).
- PISCO_HyM_GR2M v1.1 text files (SENAMHI, https://doi.org/10.6084/m9.figshare.14382758) in `PISCO_HyM/data/` (subfolders `PR/`, `RU/`), or set `IVHG_PISCO`.
- ERA5-Land basin series and trend rasters exported from Google Earth Engine.
- INEI district boundaries and district poverty estimates.

Additional downloads stored under `datos_externos/` (also not versioned): WorldPop 2020 constrained (Peru), PISCO_HyM sub-basin shapefile, OGGM v1.6 standard projections for RGI16, ANA SNIRH layers, Ombudsman conflict reports Nos. 265–269 and Supreme Decree 116-2026-PCM.

The intermediate data produced by the pipeline (all files in `salidas/`) are available at the link given in the manuscript's *Data and code availability* statement.

## Requirements

Python ≥ 3.11 with the packages in `requirements.txt`.

## License

Code released under the MIT License (see `LICENSE`).
