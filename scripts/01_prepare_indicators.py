"""
01. Preparación de indicadores por cuenca
=====================================================
Decisiones de datos:
  C1  Solo hielo glaciar (Tipo GLD + GCD); los glaciares rocosos (GR) se reportan aparte.
  C2  Cambio glaciar con fuente homogénea: balance de masa geodésico 2000-2020
      (Hugonnet et al., 2021) por glaciar RGI 6.0, vía la tabla OGGM (reference_mb);
      volumen de hielo de Farinotti et al. (2019). Cambio de área entre inventarios
      2016 (INAIGEM, Sentinel-2) y 2020 (ANA) solo como indicador alternativo.
  C3  Población completa: WorldPop 2020 constrained, ajustado a ONU (100 m).
  C7  Clima en la zona glaciar (buffer de 5 km alrededor del hielo), no en toda la cuenca.
  Almacenamiento: reservorios + presas, excluyendo presas de relaves mineros.
  Áreas en proyección equivalente (South America Albers Equal Area, ESRI:102033).

Uso:  python -I 01_preparar_indicadores.py
"""
import os
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.mask import mask

warnings.filterwarnings("ignore")

# Carpeta con las capas base (ver README, sección "Input data"). Se puede cambiar con la
# variable de entorno IVHG_DATA.
GEO = Path(os.environ.get("IVHG_DATA", Path(__file__).resolve().parents[1] / "data" / "raw"))
V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
OUT.mkdir(exist_ok=True)

EA = "ESRI:102033"          # South America Albers Equal Area Conic
UMBRAL_HIELO_KM2 = 1.0
BUFFER_ZONA_GLACIAR_M = 5000
MESES_ESTIAJE = [5, 6, 7, 8, 9]


def leer(rel, crs=EA):
    g = gpd.read_file(GEO / rel)
    g = g.to_crs(crs)
    g["geometry"] = g.make_valid()
    return g


def area_por_cuenca(capa, cuencas, nombre):
    inter = gpd.overlay(capa[["geometry"]], cuencas[["CODIGO", "geometry"]], how="intersection")
    inter[nombre] = inter.area / 1e6
    return inter.groupby("CODIGO")[nombre].sum()


def zonal_raster(ruta, geoms, stat="mean", all_touched=False):
    """Estadístico zonal de un ráster de 1 banda para una lista de geometrías."""
    res = []
    with rasterio.open(ruta) as src:
        gs = gpd.GeoSeries(geoms, crs=EA).to_crs(src.crs)
        nod = src.nodata
        for g in gs:
            try:
                arr, _ = mask(src, [g], crop=True, all_touched=all_touched, filled=False)
            except ValueError:
                res.append(np.nan)
                continue
            a = arr[0].astype("float64")
            a = np.ma.masked_invalid(a)
            if nod is not None:
                a = np.ma.masked_equal(a, nod)
            if stat == "sum":
                a = np.ma.masked_less(a, 0)
            if a.count() == 0:
                res.append(np.nan if stat == "mean" else 0.0)
            else:
                res.append(float(a.sum() if stat == "sum" else a.mean()))
    return np.array(res)


print(">> Cuencas ANA (231 unidades hidrográficas oficiales, niveles Pfafstetter mixtos)")
cuencas = leer("zipfolder55/UnidadesHidrograficas.shp")
cuencas["CODIGO"] = cuencas["CODIGO"].astype(str)
cuencas["nivel_pfaf"] = cuencas["CODIGO"].str.len()
cuencas["area_cuenca_km2"] = cuencas.area / 1e6
cuencas["VERTIENTE"] = np.select(
    [cuencas.NOMB_UH_N1.str.contains("Pac", case=False),
     cuencas.NOMB_UH_N1.str.contains("Ama", case=False),
     cuencas.NOMB_UH_N1.str.contains("Tit", case=False)],
    ["Pacifico", "Amazonas", "Titicaca"], "Sin_clasificar")

print(">> Inventario 2020 (ANA): separación por tipo")
g20 = leer("Glaciares2020.shp")
hielo20 = g20[g20.Tipo.isin(["GLD", "GCD"])]
rocoso20 = g20[g20.Tipo == "GR"]
a_hielo20 = area_por_cuenca(hielo20, cuencas, "hielo_2020_km2")
a_gr20 = area_por_cuenca(rocoso20, cuencas, "glaciar_rocoso_2020_km2")

print(">> Inventario INAIGEM (imágenes Sentinel-2 2016)")
g16 = leer("glaciares_shape.shp")
a_hielo16 = area_por_cuenca(g16, cuencas, "hielo_2016_km2")

base = cuencas.set_index("CODIGO").join([a_hielo20, a_gr20, a_hielo16])
for c in ["hielo_2020_km2", "glaciar_rocoso_2020_km2", "hielo_2016_km2"]:
    base[c] = base[c].fillna(0.0)

dom = base[base.hielo_2020_km2 >= UMBRAL_HIELO_KM2].copy()
print(f"   Cuencas con hielo glaciar >= {UMBRAL_HIELO_KM2} km2: {len(dom)}")
print(f"   Hielo 2020 total en el dominio: {dom.hielo_2020_km2.sum():.1f} km2 "
      f"(nacional {hielo20.area.sum() / 1e6:.1f} km2)")

# Cambio de área 2016-2020 (indicador alternativo, misma clase de cobertura)
dom["cambio_area_2016_2020_pct_anio"] = np.where(
    dom.hielo_2016_km2 > 0,
    (dom.hielo_2020_km2 - dom.hielo_2016_km2) / dom.hielo_2016_km2 * 100 / 4.0, np.nan)

print(">> RGI 6.0 / OGGM: balance de masa Hugonnet 2000-2020 y volumen Farinotti")
rgi = pd.read_csv(GEO / "farinotti_rgi16.csv")
rgi = gpd.GeoDataFrame(rgi, geometry=gpd.points_from_xy(rgi.cenlon, rgi.cenlat), crs=4326).to_crs(EA)
rgi = gpd.sjoin(rgi, dom.reset_index()[["CODIGO", "geometry"]], predicate="within")
rgi["area_m2"] = rgi.rgi_area_km2 * 1e6
rgi["perdida_m3we"] = -rgi.reference_mb / 1000.0 * rgi.area_m2        # m3 w.e./año (positivo = pérdida)
agg = rgi.groupby("CODIGO").apply(lambda d: pd.Series({
    "rgi_n": len(d),
    "rgi_area_km2": d.rgi_area_km2.sum(),
    "volumen_hielo_km3": d.inv_volume_km3.sum(),
    "mb_mwe_anio": np.average(d.reference_mb.fillna(d.reference_mb.median()), weights=d.area_m2) / 1000.0,
    "perdida_masa_hm3we_anio": d.perdida_m3we.sum() / 1e6,
}))
dom = dom.join(agg)

print(">> Población WorldPop 2020 (constrained, UN-adjusted)")
wp = V5 / "datos_externos" / "per_ppp_2020_UNadj_constrained.tif"
dom["poblacion_2020"] = zonal_raster(wp, dom.geometry.values, stat="sum")

print(">> Población rural INEI (capa original, solo para comparación)")
cpp = leer("Centros_Poblados_INEI_geogpsperu_SuyoPomalia.shp")
cpp = gpd.sjoin(cpp[["POBTOTAL", "geometry"]], dom.reset_index()[["CODIGO", "geometry"]], predicate="within")
dom["poblacion_rural_inei_2017"] = cpp.groupby("CODIGO").POBTOTAL.sum()

print(">> Almacenamiento: reservorios + presas (sin relaves mineros)")
res = leer("zipfolder1751/Reservorios.shp")
res = gpd.sjoin(res[["Capacidad", "geometry"]], dom.reset_index()[["CODIGO", "geometry"]], predicate="within")
pre = leer("zipfolder/Presas.shp")
pre["cap_hm3"] = pd.to_numeric(pre.CAP_RES_HM.astype(str).str.replace(",", ""), errors="coerce")
pre["relave"] = pre.FINALIDAD_.astype(str).str.contains("Relave", case=False) | \
    pre.NOM_PRESA.astype(str).str.contains("relave", case=False)
pre_ok = pre[~pre.relave]
pre_ok = gpd.sjoin(pre_ok[["cap_hm3", "geometry"]], dom.reset_index()[["CODIGO", "geometry"]], predicate="within")
dom["n_reservorios"] = res.groupby("CODIGO").size()
dom["n_presas_agua"] = pre_ok.groupby("CODIGO").size()
dom["almac_hm3"] = res.groupby("CODIGO").Capacidad.sum().reindex(dom.index).fillna(0) / 1e6 + \
    pre_ok.groupby("CODIGO").cap_hm3.sum().reindex(dom.index).fillna(0)
for c in ["n_reservorios", "n_presas_agua", "poblacion_rural_inei_2017"]:
    dom[c] = dom[c].fillna(0)
dom["almac_m3_per_capita"] = dom.almac_hm3 * 1e6 / dom.poblacion_2020

print(">> ERA5-Land: escorrentía anual y de estiaje (may-sep), 2000-2024")
era_csv = sorted((GEO / "Caudales").glob("era5_runoff_cuencas*.csv"))[0]   # exportado por gee/03
era = pd.read_csv(era_csv, dtype={"CODIGO": str})
# La exportación de GEE perdió los ceros iniciales ('019' -> '19'); se emparejan sin ellos.
mapa_cod = {c.lstrip("0"): c for c in dom.index}
era["CODIGO"] = era.CODIGO.str.strip().str.lstrip("0").map(mapa_cod)
era = era.dropna(subset=["CODIGO"])
anual = era.groupby(["CODIGO", "anio"]).runoff_sum.sum().groupby("CODIGO").mean()
estiaje = era[era.mes.isin(MESES_ESTIAJE)].groupby(["CODIGO", "anio"]).runoff_sum.sum().groupby("CODIGO").mean()
mensual = era.groupby("CODIGO").runoff_sum
dom["escorrentia_anual_mm"] = anual
dom["escorrentia_estiaje_mm"] = estiaje
dom["cv_escorrentia_mensual"] = mensual.std() / mensual.mean()
dom["vol_estiaje_hm3"] = dom.escorrentia_estiaje_mm / 1000 * dom.area_cuenca_km2 * 1e6 / 1e6
# Dependencia glaciar: agua de desbalance glaciar (pérdida neta de masa) frente a la
# escorrentía de estiaje. Proxy de primer orden de la contribución no renovable.
dom["dependencia_desbalance"] = dom.perdida_masa_hm3we_anio / dom.vol_estiaje_hm3
dom["fraccion_glaciarizada_pct"] = dom.hielo_2020_km2 / dom.area_cuenca_km2 * 100

print(">> Clima: tendencias en la zona glaciar (buffer 5 km) y precipitación en la cuenca")
zonas = []
for cod, row in dom.iterrows():
    h = hielo20.clip(row.geometry)
    z = h.buffer(BUFFER_ZONA_GLACIAR_M).union_all().intersection(row.geometry)
    zonas.append(z)
dom["geom_zona_glaciar"] = zonas
gee = GEO / "data GEE"
dom["lst_tend_zona_glaciar_C_anio"] = zonal_raster(gee / "LST_MODIS_tendencia_C_anio.tif", zonas)
dom["lst_tend_cuenca_C_anio"] = zonal_raster(gee / "LST_MODIS_tendencia_C_anio.tif", dom.geometry.values)
dom["precip_tend_cuenca_mm_anio"] = zonal_raster(gee / "ERA5_precip_tendencia_mm_anio.tif",
                                                 dom.geometry.values, all_touched=True)
dom["ndvi_tend_cuenca_anio"] = zonal_raster(gee / "NDVI_Landsat_tendencia_anual_250m.tif", dom.geometry.values)

print(">> PISCO_HyM GR2M v1.1 (SENAMHI): escorrentía y precipitación por subcuenca, 1981-2019")
from scipy.stats import theilslopes  # noqa: E402

# Carpeta con los TXT de PISCO_HyM_GR2M (subcarpetas PR/ y RU/); configurable con IVHG_PISCO.
PISCO = Path(os.environ.get("IVHG_PISCO", GEO / "PISCO_HyM" / "data"))
sub = gpd.read_file(V5 / "datos_externos/pisco_hym/shp/shapefile/Subbasins_HyM_GR2M.shp").to_crs(EA)
sub["geometry"] = sub.make_valid()
sub["a_sub"] = sub.area
ov = gpd.overlay(sub[["COMID", "a_sub", "geometry"]], dom.reset_index()[["CODIGO", "geometry"]], how="intersection")
ov["w"] = ov.area                       # peso = área de la subcuenca dentro de la cuenca


def serie_pisco(var):
    regs = []
    for f in sorted((PISCO / var).glob(f"{var}_PISCO_HyM_GR2M_v1.1_*.txt")):
        ym = f.stem.split("_")[-1]
        t = pd.read_csv(f, sep="\t")
        t.columns = ["COMID", "v"]
        t["anio"], t["mes"] = int(ym[:4]), int(ym[4:])
        regs.append(t)
    s = pd.concat(regs)
    s = s[(s.anio >= 1981) & (s.anio <= 2019)]
    m = ov[["COMID", "CODIGO", "w"]].merge(s, on="COMID")
    return m.groupby(["CODIGO", "anio", "mes"]).apply(lambda g: np.average(g.v, weights=g.w)).rename("v").reset_index()


ru = serie_pisco("RU")
pr = serie_pisco("PR")
dom["pisco_escorrentia_estiaje_mm"] = ru[ru.mes.isin(MESES_ESTIAJE)].groupby(["CODIGO", "anio"]).v.sum() \
    .groupby("CODIGO").mean()
dom["pisco_escorrentia_anual_mm"] = ru.groupby(["CODIGO", "anio"]).v.sum().groupby("CODIGO").mean()
dom["pisco_cv_escorrentia_mensual"] = ru.groupby("CODIGO").v.std() / ru.groupby("CODIGO").v.mean()
pa = pr.groupby(["CODIGO", "anio"]).v.sum().reset_index()
dom["pisco_precip_anual_mm"] = pa.groupby("CODIGO").v.mean()
dom["pisco_precip_tend_mm_anio"] = pa.groupby("CODIGO").apply(lambda g: theilslopes(g.v, g.anio)[0])
dom["pisco_vol_estiaje_hm3"] = dom.pisco_escorrentia_estiaje_mm / 1000 * dom.area_cuenca_km2
dom["dependencia_desbalance_pisco"] = dom.perdida_masa_hm3we_anio / dom.pisco_vol_estiaje_hm3

print(">> Demanda consuntiva licenciada (ANA, derechos de uso de agua)")
dem = pd.read_csv(OUT / "demanda_licenciada_ana.csv", dtype={"CODIGO": str}).set_index("CODIGO")
dom["demanda_licenciada_hm3"] = dem.demanda_consuntiva_hm3
dom["demanda_agraria_hm3"] = dem.vol_agrario_m3 / 1e6
dom["demanda_poblacional_hm3"] = (dem.vol_poblacional_m3 + dem.vol_domestico_poblacional_m3) / 1e6

print(">> Pobreza (nowcast Qhawarina 2025, ponderada por área distrital)")
pob = pd.read_csv(GEO / "poverty_districts_full.csv", dtype={"district_ubigeo": str})
pob["UBIGEO"] = pob.district_ubigeo.str.zfill(6)
dist = leer("Limite Distrital INEI 2025 CPV.shp")
dist = dist.merge(pob[["UBIGEO", "poverty_rate_nowcast"]], on="UBIGEO", how="inner")
inter = gpd.overlay(dist[["poverty_rate_nowcast", "geometry"]], dom.reset_index()[["CODIGO", "geometry"]],
                    how="intersection")
inter["w"] = inter.area
dom["pobreza_pct"] = inter.groupby("CODIGO").apply(
    lambda d: np.average(d.poverty_rate_nowcast, weights=d.w) * 100)

# Exportes
cols = [c for c in dom.columns if c not in ("geometry", "geom_zona_glaciar")]
tabla = dom[cols].reset_index()
tabla.to_csv(OUT / "indicadores_base.csv", index=False, encoding="utf-8")
gpd.GeoDataFrame(dom[["NOMBRE", "VERTIENTE"]].reset_index(), geometry=dom.geometry.values, crs=EA) \
    .to_file(OUT / "cuencas_dominio.gpkg", driver="GPKG")
gpd.GeoDataFrame(dom[["NOMBRE"]].reset_index(), geometry=dom.geom_zona_glaciar.values, crs=EA) \
    .to_file(OUT / "zonas_glaciares.gpkg", driver="GPKG")

# Cuencas excluidas (solo glaciares rocosos) para la tabla suplementaria
excl = base[(base.hielo_2020_km2 < UMBRAL_HIELO_KM2) &
            (base.hielo_2020_km2 + base.glaciar_rocoso_2020_km2 >= UMBRAL_HIELO_KM2)]
excl[["NOMBRE", "VERTIENTE", "hielo_2020_km2", "glaciar_rocoso_2020_km2", "hielo_2016_km2"]] \
    .reset_index().to_csv(OUT / "cuencas_excluidas_solo_glaciar_rocoso.csv", index=False, encoding="utf-8")

resumen = {
    "hielo_nacional_2020_km2": hielo20.area.sum() / 1e6,
    "glaciar_rocoso_nacional_2020_km2": rocoso20.area.sum() / 1e6,
    "hielo_nacional_2016_km2": g16.area.sum() / 1e6,
    "n_cuencas_dominio": len(dom),
    "hielo_dominio_km2": dom.hielo_2020_km2.sum(),
    "poblacion_dominio": dom.poblacion_2020.sum(),
    "n_excluidas_solo_rocoso": len(excl),
    "rgi_glaciares_asignados": int(dom.rgi_n.sum()),
}
pd.Series(resumen).to_csv(OUT / "resumen_dominio.csv", header=["valor"])
print(pd.Series(resumen))
print(tabla[["NOMBRE", "VERTIENTE", "hielo_2020_km2", "mb_mwe_anio", "poblacion_2020",
             "dependencia_desbalance", "lst_tend_zona_glaciar_C_anio", "precip_tend_cuenca_mm_anio",
             "almac_m3_per_capita", "pobreza_pct"]].round(3).to_string())
