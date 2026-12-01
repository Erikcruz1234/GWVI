"""
05. Variables externas de validación por cuenca
================================================
V1  Conflictos sociales por agua activos (Defensoría del Pueblo, Reportes N.° 265-269, marzo-julio 2026):
    casos cuyo texto refiere al agua (cantidad, calidad, ríos, lagunas, canales, riego).
V2  Distritos declarados en estado de emergencia por peligro inminente ante déficit hídrico
    (DS 116-2026-PCM, 607 distritos): fracción de la población de la cuenca que vive en ellos.
V3  Eventos de emergencia hídrica registrados por la ANA (SNIRH) 2001-2026, por cuenca.
Ninguna de estas variables interviene en la construcción del índice.
"""
import re
import unicodedata
import os
import warnings
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pymupdf
import rasterio
from rasterio.mask import mask

warnings.filterwarnings("ignore")
V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
VAL = V5 / "datos_externos" / "validacion"
# Carpeta con las capas base (ver README, sección "Input data"). Se puede cambiar con la
# variable de entorno IVHG_DATA.
GEO = Path(os.environ.get("IVHG_DATA", Path(__file__).resolve().parents[1] / "data" / "raw"))
EA = "ESRI:102033"


def norm(s):
    s = unicodedata.normalize("NFKD", str(s)).encode("ascii", "ignore").decode()
    return " ".join(re.sub(r"[^A-Z ]", " ", s.upper()).split())


cu = gpd.read_file(OUT / "cuencas_dominio.gpkg").to_crs(EA)
dist = gpd.read_file(GEO / "Limite Distrital INEI 2025 CPV.shp").to_crs(EA)
dist["geometry"] = dist.make_valid()
dist["D"], dist["P"], dist["R"] = dist.DISTRITO.map(norm), dist.PROVINCIA.map(norm), dist.DEPARTAMEN.map(norm)

# Población por distrito (WorldPop) para ponderar
wp = V5 / "datos_externos" / "per_ppp_2020_UNadj_constrained.tif"
with rasterio.open(wp) as src:
    g4326 = dist.to_crs(src.crs).geometry
    pops = []
    for g in g4326:
        try:
            a, _ = mask(src, [g], crop=True, filled=False)
            a = np.ma.masked_less(a[0], 0)
            pops.append(float(a.sum()) if a.count() else 0.0)
        except ValueError:
            pops.append(0.0)
dist["pob"] = pops

# Intersección distrito x cuenca con fracción de población (aprox. por fracción de área)
inter = gpd.overlay(dist[["UBIGEO", "pob", "geometry"]].assign(a_d=dist.area),
                    cu[["CODIGO", "geometry"]], how="intersection")
inter["frac"] = inter.area / inter.a_d
inter["pob_in"] = inter.pob * inter.frac

# ---------------- V2: DS 116-2026-PCM ----------------
doc = pymupdf.open(VAL / "DS116-2026-PCM.pdf")
txt = "\n".join(p.get_text() for p in doc)
txt = txt[txt.find("ANEXO"):]
txt = txt[:txt.find("2542969-2", 100)]
num = re.compile(r"^\d+$")
ruido = re.compile(r"NORMAS LEGALES|EL PERUANO|^(LUNES|MARTES|MIERCOLES|JUEVES|VIERNES|SABADO|DOMINGO)\b|DE AGOSTO DE")
toks = [x.strip() for x in txt.splitlines() if x.strip() and not ruido.search(norm(x))]
validos = set(zip(dist.P, dist.D))
prov_validas = set(dist.P)
dep_validos = set(dist.R)
deps_decreto = {"APURIMAC", "AREQUIPA", "AYACUCHO", "CUSCO", "HUANCAVELICA", "HUANUCO", "JUNIN", "LA LIBERTAD",
                "LORETO", "MADRE DE DIOS", "MOQUEGUA", "PASCO", "PUNO", "SAN MARTIN", "TACNA", "UCAYALI"}
d_dec = dist[dist.R.isin(deps_decreto)]
provs_hist = []          # provincias leídas, en orden
ubigeos, sin_match = [], []
ultimo = 0
i = 0
while i < len(toks):
    t = toks[i]
    if num.match(t) and int(t) == ultimo + 1:   # índice correlativo del anexo
        ultimo += 1
        cand = []
        nombre = ""
        for j in range(i + 1, min(i + 4, len(toks))):
            if num.match(toks[j]):
                break
            nombre = (nombre + " " + norm(toks[j])).strip()
            cand.append((nombre, j))
        hecho = False
        for nombre, j in reversed(cand):           # nombre más largo primero
            for p in reversed(provs_hist[-3:]):     # provincia actual o anteriores (celdas combinadas)
                m = d_dec[(d_dec.P == p) & (d_dec.D == nombre)]
                if len(m):
                    ubigeos.append(m.UBIGEO.iloc[0]); i = j + 1; hecho = True
                    break
            if hecho:
                break
            m = d_dec[d_dec.D == nombre]
            if len(m) == 1:                          # nombre único en los departamentos del decreto
                ubigeos.append(m.UBIGEO.iloc[0]); i = j + 1; hecho = True
                break
        if not hecho:
            sin_match.append((provs_hist[-1] if provs_hist else None, cand[0][0] if cand else ""))
            i += 2
        continue
    n = norm(t)
    if n in prov_validas:
        provs_hist.append(n)
    elif i + 1 < len(toks) and (n + " " + norm(toks[i + 1])) in prov_validas:
        provs_hist.append(n + " " + norm(toks[i + 1]))
        i += 1
    i += 1
ub = pd.DataFrame({"UBIGEO": ubigeos}).drop_duplicates()
pd.DataFrame(sin_match, columns=["P", "D"]).to_csv(OUT / "ds116_no_emparejados.csv", index=False)
decl = ub
print(f"DS116: índice final leído {ultimo}; sin emparejar {len(sin_match)}")


set_decl = set(ub.UBIGEO.dropna())
inter["decl"] = inter.UBIGEO.isin(set_decl)
v2 = inter.groupby("CODIGO").apply(lambda d: d.loc[d.decl, "pob_in"].sum() / d.pob_in.sum())

# ---------------- V1: conflictos por agua ----------------
bloques = []
for f in sorted(VAL.glob("reporte2*.pdf")):
    rep = "\n".join(p.get_text() for p in pymupdf.open(f))
    bloques += re.split(r"C[óo]digo:\s*", rep)[1:]
claves = r"\bagua|h[ií]dric|\br[ií]os?\b|laguna|riego|canal|represa|manantial|cuenca|glaciar|acu[ií]fero|bofedal|reservorio"
casos = []
for b in bloques:
    cod = re.match(r"([\d\-]+)", b.strip())
    m_caso = re.search(r"Caso:(.*?)(?:Ubicaci[óo]n:|Actores|NO HAY DI|HAY DI)", b, re.S)
    m_ubi = re.search(r"Ubicaci[óo]n:(.*?)(?:Actores|Estado:|\n\s*\n)", b, re.S)
    if not (cod and m_caso and m_ubi):
        continue
    caso = " ".join(m_caso.group(1).split())
    ubi = " ".join(m_ubi.group(1).split())
    casos.append({"codigo": cod.group(1), "caso": caso, "ubicacion": ubi,
                  "agua": bool(re.search(claves, caso, re.I))})
casos = pd.DataFrame(casos).drop_duplicates("codigo")
print(f"Defensoría: {len(casos)} casos con código; relacionados con agua: {casos.agua.sum()}")


def geocodificar(ubi):
    u = norm(ubi)
    deps = [r for r in dep_validos if re.search(r"\b" + r + r"\b", u)]
    provs = re.findall(r"PROVINCIA(?:S)? (?:DE )?([A-Z ]+?)(?: DEPARTAMENTO| Y | REGION|$)", u)
    dists = re.findall(r"DISTRITO(?:S)? (?:DE )?([A-Z ]+?)(?: PROVINCIA| Y |$)", u)
    sel = dist
    if deps:
        sel = sel[sel.R.isin(deps)]
    if provs:
        p = [x.strip() for x in provs]
        s2 = sel[sel.P.isin(p)]
        sel = s2 if len(s2) else sel
    if dists:
        d = [x.strip() for x in dists]
        s3 = sel[sel.D.isin(d)]
        if len(s3):
            return s3
    return sel if (provs or deps) and len(sel) < 200 else sel.iloc[0:0]


filas = []
for _, c in casos[casos.agua].iterrows():
    g = geocodificar(c.ubicacion)
    if len(g) == 0:
        filas.append({**c, "CODIGO": None})
        continue
    zona = g.union_all()
    for _, row in cu.iterrows():
        f = zona.intersection(row.geometry).area / zona.area
        if f >= 0.10:
            filas.append({**c, "CODIGO": row.CODIGO, "frac": f})
asig = pd.DataFrame(filas)
asig.to_csv(OUT / "conflictos_agua_asignados.csv", index=False, encoding="utf-8")
v1 = asig.dropna(subset=["CODIGO"]).groupby("CODIGO").codigo.nunique()

# ---------------- V3: emergencias hídricas ANA ----------------
em = gpd.read_file(next((V5 / "datos_externos/ana/EventosEmergenciasHidricas").rglob("*.shp"))).to_crs(EA)
em = em.drop_duplicates(subset=["Evento", "FechaHora"])
em = gpd.sjoin(em, cu[["CODIGO", "geometry"]], predicate="within")
v3 = em.groupby("CODIGO").size()

val = cu[["CODIGO", "NOMBRE"]].copy().set_index("CODIGO")
val["conflictos_agua"] = v1.reindex(val.index).fillna(0).astype(int)
val["frac_pob_emergencia_deficit"] = v2.reindex(val.index).fillna(0)
val["eventos_emergencia_ana"] = v3.reindex(val.index).fillna(0).astype(int)
val.reset_index().to_csv(OUT / "validacion_externa.csv", index=False, encoding="utf-8")
print(val.round(3).to_string())
