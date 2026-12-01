"""
07. Validación externa del índice y escenario de riesgo 2050
=============================================================
Validación: correlación de Spearman y prueba de Mann-Whitney entre el IVHG y
  (i) conflictos sociales por agua activos (Defensoría del Pueblo, mar-jul 2026),
  (ii) fracción de la población en distritos declarados en emergencia por déficit hídrico (DS 116-2026-PCM).
También se evalúa la distribución de rho sobre las 10 000 configuraciones del índice.
Escenario 2050: se sustituye H1 (pérdida de masa observada) por la pérdida proyectada de volumen 2020-2050
y S2 por la fracción glaciarizada proyectada a 2050 (mediana de 5 GCM), para SSP1-2.6 y SSP5-8.5.
"""
import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata, spearmanr

V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
spec = importlib.util.spec_from_file_location("idx", V5 / "scripts" / "02_index_uncertainty.py")

res = pd.read_csv(OUT / "IVHG_resultados.csv", dtype={"CODIGO": str})
val = pd.read_csv(OUT / "validacion_externa.csv", dtype={"CODIGO": str})
m = res.merge(val[["CODIGO", "conflictos_agua", "frac_pob_emergencia_deficit"]], on="CODIGO")
R = np.load(OUT / "mc_rangos.npy")
d = pd.read_csv(OUT / "indicadores_base.csv", dtype={"CODIGO": str})
orden = d.CODIGO.values                      # orden de las columnas de R
mm = m.set_index("CODIGO").loc[orden]

filas = []
for var, nom in [("conflictos_agua", "Conflictos por agua (n)"),
                 ("frac_pob_emergencia_deficit", "Población en emergencia por déficit hídrico (fracción)")]:
    rho, p = spearmanr(mm.IVHG, mm[var])
    rho_med, p_med = spearmanr(-mm.rango_mediana, mm[var])
    rhos = np.array([spearmanr(-R[s], mm[var])[0] for s in range(0, len(R), 10)])
    fila = {"variable": nom, "rho": rho, "p": p, "rho_rango_mediano": rho_med, "p_rango_mediano": p_med, "rho_mc_p05": np.percentile(rhos, 5),
            "rho_mc_mediana": np.median(rhos), "rho_mc_p95": np.percentile(rhos, 95),
            "frac_mc_rho_pos": (rhos > 0).mean()}
    if var == "conflictos_agua":
        con, sin = mm.IVHG[mm[var] > 0], mm.IVHG[mm[var] == 0]
        fila["mannwhitney_p"] = mannwhitneyu(con, sin, alternative="greater").pvalue
        fila["ivhg_medio_con"], fila["ivhg_medio_sin"] = con.mean(), sin.mean()
    filas.append(fila)
vt = pd.DataFrame(filas)
vt.to_csv(OUT / "validacion_resultados.csv", index=False, encoding="utf-8")
print(vt.round(3).to_string())

# ---------------- Escenario 2050 ----------------
idx = importlib.util.module_from_spec(spec)
pr = pd.read_csv(OUT / "proyecciones_oggm_mediana.csv", dtype={"CODIGO": str})
import contextlib, io  # noqa: E401,E402
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(idx)          # reutiliza indicadores y funciones del índice
out = []
for ssp in ["ssp126", "ssp585"]:
    p = pr[pr.ssp == ssp].set_index("CODIGO").loc[orden]
    t = idx.ind.copy()
    t["H1"] = p.perdida_vol_2020_2050_pct.values
    t["S2"] = np.log10((d.fraccion_glaciarizada_pct * p.frac_area_2050.values).clip(lower=1e-4))
    y, cs, _ = idx.calcular(t)
    r = pd.DataFrame({"CODIGO": orden, f"IVHG_2050_{ssp}": y,
                      f"rango_2050_{ssp}": rankdata(-y, method="min").astype(int),
                      f"perdida_vol_{ssp}": p.perdida_vol_2020_2050_pct.values,
                      f"peak_water_{ssp}": p.anio_peak_water.values,
                      f"cambio_escorrentia_{ssp}": p.cambio_escorrentia_glaciar_2020_2050_pct.values})
    out.append(r.set_index("CODIGO"))
fut = res[["CODIGO", "NOMBRE", "VERTIENTE", "IVHG", "rango_base", "prioridad"]].set_index("CODIGO").join(out)
fut.reset_index().to_csv(OUT / "escenario_2050.csv", index=False, encoding="utf-8")
print(fut.round(2).sort_values("rango_2050_ssp585").to_string())
print("rho rango actual vs 2050 SSP5-8.5:", spearmanr(fut.rango_base, fut.rango_2050_ssp585))
