"""
00. Demanda hídrica licenciada por cuenca (ANA, SNIRH - Derechos de Uso de Agua)
Suma en el servidor ArcGIS de la ANA el volumen otorgado (Vol_der, m3/año) de los
derechos de uso consuntivos dentro de cada cuenca del dominio.
Servicio: https://geosnirh.ana.gob.pe/server/rest/services/Público/DerechosUsoAgua/MapServer
"""
import json
import time
from pathlib import Path

import geopandas as gpd
import pandas as pd
import requests

V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
URL = "https://geosnirh.ana.gob.pe/server/rest/services/P%C3%BAblico/DerechosUsoAgua/MapServer/{}/query"
CAPAS = {2: "poblacional", 9: "domestico_poblacional", 11: "agrario", 6: "minero", 7: "industrial"}

cu = gpd.read_file(OUT / "cuencas_dominio.gpkg").to_crs(4326)
cu["geometry"] = cu.simplify(0.003)   # ~300 m, para aligerar la consulta
filas = []
for _, r in cu.iterrows():
    geom = json.loads(gpd.GeoSeries([r.geometry], crs=4326).to_json())["features"][0]["geometry"]
    rings = geom["coordinates"] if geom["type"] == "Polygon" else [ring for poly in geom["coordinates"] for ring in poly]
    esri = {"rings": rings, "spatialReference": {"wkid": 4326}}
    fila = {"CODIGO": r.CODIGO}
    for lid, nom in CAPAS.items():
        data = {"where": "1=1", "geometry": json.dumps(esri), "geometryType": "esriGeometryPolygon",
                "inSR": 4326, "spatialRel": "esriSpatialRelIntersects", "f": "json",
                "outStatistics": json.dumps([{"statisticType": "sum", "onStatisticField": "Vol_der",
                                              "outStatisticFieldName": "vol"},
                                             {"statisticType": "count", "onStatisticField": "OBJECTID",
                                              "outStatisticFieldName": "n"}])}
        for intento in range(3):
            try:
                js = requests.post(URL.format(lid), data=data, timeout=180).json()
                at = js["features"][0]["attributes"]
                fila[f"vol_{nom}_m3"] = at.get("vol") or 0.0
                fila[f"n_{nom}"] = at.get("n") or 0
                break
            except Exception as e:
                time.sleep(5)
                fila[f"vol_{nom}_m3"] = None
    filas.append(fila)
    print(r.CODIGO, {k: v for k, v in fila.items() if k.startswith("vol")})
d = pd.DataFrame(filas)
vols = [c for c in d.columns if c.startswith("vol_")]
d["demanda_consuntiva_hm3"] = d[vols].sum(axis=1) / 1e6
d.to_csv(OUT / "demanda_licenciada_ana.csv", index=False)
print(d[["CODIGO", "demanda_consuntiva_hm3"]])
