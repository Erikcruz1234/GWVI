"""
06. Proyecciones glaciares CMIP6 por cuenca (OGGM v1.6, proyecciones estándar 2023.3)
====================================================================================
Ensamble de 5 GCM (GFDL-ESM4, MRI-ESM2-0, IPSL-CM6A-LR, MPI-ESM1-2-HR, CESM2) x SSP1-2.6 y SSP5-8.5.
Por cuenca: volumen y área glaciar 2020 y 2050, escorrentía glaciar anual (fusión + lluvia sobre el
dominio glaciar inicial, "fixed gauge") y año del máximo de escorrentía (peak water, media móvil 11 años).
Fuente: https://cluster.klima.uni-bremen.de/~oggm/oggm-standard-projections/oggm_v16/2023.3/CMIP6/2100/RGI16/
"""
import os
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr

V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
SRC = V5 / "datos_externos" / "oggm_cmip6"
# Carpeta con las capas base (ver README, sección "Input data"). Se puede cambiar con la
# variable de entorno IVHG_DATA.
GEO = Path(os.environ.get("IVHG_DATA", Path(__file__).resolve().parents[1] / "data" / "raw"))
EA = "ESRI:102033"
GCMS = ["GFDL-ESM4", "MRI-ESM2-0", "IPSL-CM6A-LR", "MPI-ESM1-2-HR", "CESM2"]
SSPS = ["ssp126", "ssp585"]

rgi = pd.read_csv(GEO / "farinotti_rgi16.csv", usecols=["rgi_id", "cenlon", "cenlat"])
rgi = gpd.GeoDataFrame(rgi, geometry=gpd.points_from_xy(rgi.cenlon, rgi.cenlat), crs=4326).to_crs(EA)
cu = gpd.read_file(OUT / "cuencas_dominio.gpkg").to_crs(EA)
asig = gpd.sjoin(rgi, cu[["CODIGO", "geometry"]], predicate="within")[["rgi_id", "CODIGO"]]
mapa = dict(zip(asig.rgi_id, asig.CODIGO))

filas, series = [], []
for g in GCMS:
    for s in SSPS:
        dsets = [xr.open_dataset(f, engine="h5netcdf")[["volume", "area", "melt_on_glacier", "melt_off_glacier",
                                                        "liq_prcp_on_glacier", "liq_prcp_off_glacier"]]
                 for f in sorted(SRC.glob(f"*_{g}_{s}_*.nc"))]
        if len(dsets) < 3:
            print("faltan archivos", g, s)
            continue
        ds = xr.concat(dsets, dim="rgi_id")
        ids = [str(x) for x in ds.rgi_id.values]
        cod = np.array([mapa.get(i) for i in ids], dtype=object)
        sel = cod != None  # noqa: E711
        ds = ds.isel(rgi_id=np.where(sel)[0])
        cod = cod[sel]
        runoff = (ds.melt_on_glacier + ds.melt_off_glacier + ds.liq_prcp_on_glacier + ds.liq_prcp_off_glacier)  # kg/año
        df = pd.DataFrame({"CODIGO": np.repeat(cod, ds.sizes["time"]),
                           "anio": np.tile(ds.time.values.astype(int), len(cod)),
                           "vol": ds.volume.values.T.ravel(),
                           "area": ds.area.values.T.ravel(),
                           "runoff": runoff.values.T.ravel()})
        agg = df.groupby(["CODIGO", "anio"]).sum(numeric_only=True).reset_index()
        agg["gcm"], agg["ssp"] = g, s
        series.append(agg)
ser = pd.concat(series)
ser = ser[ser.anio < 2100]           # el último año queda incompleto en las salidas hidrológicas
ser.to_csv(OUT / "proyecciones_oggm_series.csv", index=False)

for (cod, g, s), t in ser.groupby(["CODIGO", "gcm", "ssp"]):
    t = t.set_index("anio").sort_index()
    v20, v50 = t.vol.loc[2020], t.vol.loc[2050]
    a20, a50 = t.area.loc[2020], t.area.loc[2050]
    r = t.runoff.rolling(11, center=True, min_periods=6).mean()
    filas.append({"CODIGO": cod, "gcm": g, "ssp": s,
                  "perdida_vol_2020_2050_pct": (v20 - v50) / v20 * 100,
                  "area_2050_km2": a50 / 1e6, "frac_area_2050": a50 / a20,
                  "cambio_escorrentia_glaciar_2020_2050_pct": (r.loc[2050] - r.loc[2020]) / r.loc[2020] * 100,
                  "anio_peak_water": int(r.idxmax())})
P = pd.DataFrame(filas)
P.to_csv(OUT / "proyecciones_oggm_por_gcm.csv", index=False)
med = P.groupby(["CODIGO", "ssp"]).median(numeric_only=True).reset_index()
rng = P.groupby(["CODIGO", "ssp"]).perdida_vol_2020_2050_pct.agg(["min", "max"]).reset_index() \
    .rename(columns={"min": "perdida_vol_min", "max": "perdida_vol_max"})
med = med.merge(rng, on=["CODIGO", "ssp"])
med.to_csv(OUT / "proyecciones_oggm_mediana.csv", index=False)
print(med.round(1).to_string())
