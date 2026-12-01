"""
02. Índice de riesgo hídrico glaciar (IVHG), pesos AHP, incertidumbre global y sensibilidad
=========================================================================================
Marco IPCC: Riesgo = f(Amenaza H, Exposición E, Sensibilidad S, falta de Capacidad adaptativa A).

Indicadores (mayor valor = mayor riesgo)
  H1  -B, balance de masa geodésico 2000-2020 (Hugonnet et al., 2021)            [alt.: cambio de área INAIGEM 2016-2020]
  H2  -dP/dt, tendencia Theil-Sen de la precipitación PISCO 1981-2019            [alt.: ERA5-Land 2000-2024]
  E1  log10 población 2020 (WorldPop)                                            [alt.: densidad]
  E2  log10 demanda consuntiva licenciada (ANA, derechos de uso de agua)
  S1  log10(pérdida de masa glaciar / escorrentía de estiaje PISCO_HyM)          [alt.: ERA5-Land]
  S2  log10 fracción glaciarizada (INAIGEM 2023, imágenes 2020)
  A1  -log10(1 + almacenamiento regulado per cápita)
  A2  pobreza monetaria estimada (%)

Línea base: min-max, media aritmética dentro de cada componente y media geométrica
ponderada entre componentes (X' = 0.1 + 0.9X), con pesos AHP informados por la literatura.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata, spearmanr

V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
d = pd.read_csv(OUT / "indicadores_base.csv", dtype={"CODIGO": str})
d["NOMBRE"] = d.NOMBRE.str.replace("Intercuenca ", "IC ").str.replace("Cuenca ", "")
n = len(d)

# ---------------- Pesos AHP de los componentes ----------------
# Juicios de Saaty (fila vs columna), orden H, E, S, A. Justificación en el manuscrito (Tabla 2).
COMPONENTES = ["H", "E", "S", "A"]
M = np.array([[1, 1, 1/2, 2],
              [1, 1, 1/2, 2],
              [2, 2, 1, 3],
              [1/2, 1/2, 1/3, 1]], float)
val, vec = np.linalg.eig(M)
k = np.argmax(val.real)
W_AHP = np.abs(vec[:, k].real) / np.abs(vec[:, k].real).sum()
CI = (val.real[k] - 4) / 3
CR = CI / 0.90                      # índice aleatorio de Saaty para n = 4
pd.DataFrame({"componente": COMPONENTES, "peso_ahp": W_AHP}).assign(lambda_max=val.real[k], CR=CR) \
    .to_csv(OUT / "pesos_ahp.csv", index=False)

# ---------------- Indicadores ----------------
ind = pd.DataFrame(index=d.index)
ind["H1"] = -d.mb_mwe_anio
ind["H2"] = -d.pisco_precip_tend_mm_anio
ind["E1"] = np.log10(d.poblacion_2020)
ind["E2"] = np.log10(d.demanda_licenciada_hm3)
ind["S1"] = np.log10(d.dependencia_desbalance_pisco.clip(lower=1e-4))
ind["S2"] = np.log10(d.fraccion_glaciarizada_pct)
ind["A1"] = -np.log10(1 + d.almac_m3_per_capita)
ind["A2"] = d.pobreza_pct
alt = {"H1": -d.cambio_area_2016_2020_pct_anio,
       "H2": -d.precip_tend_cuenca_mm_anio,
       "E1": np.log10(d.poblacion_2020 / d.area_cuenca_km2),
       "S1": np.log10(d.dependencia_desbalance.clip(lower=1e-4))}
COMP = {"H": ["H1", "H2"], "E": ["E1", "E2"], "S": ["S1", "S2"], "A": ["A1", "A2"]}


def normalizar(x, metodo):
    x = np.asarray(x, float)
    if metodo == "minmax":
        return (x - x.min()) / (x.max() - x.min())
    if metodo == "rango":
        return (rankdata(x) - 1) / (len(x) - 1)
    return norm.cdf((x - x.mean()) / x.std(ddof=1))


def calcular(t, metodo="minmax", agreg="geometrica", wc=W_AHP, wi=None, comp=COMP):
    Nz = {c: normalizar(t[c], metodo) for c in t.columns}
    cs = {}
    for kk, cols in comp.items():
        w = np.ones(len(cols)) if wi is None or kk not in wi else np.asarray(wi[kk])
        w = w / w.sum()
        cs[kk] = sum(wj * Nz[c] for wj, c in zip(w, cols))
    X = np.vstack([cs[c] for c in COMPONENTES])
    wc = np.asarray(wc) / np.sum(wc)
    y = wc @ X if agreg == "aritmetica" else np.exp(wc @ np.log(0.1 + 0.9 * X))
    return y, cs, Nz


y0, cs0, N0 = calcular(ind)
res = d[["CODIGO", "NOMBRE", "VERTIENTE"]].copy()
res["IVHG"] = y0
for c in COMPONENTES:
    res[c] = cs0[c]
for c, v in N0.items():
    res["n_" + c] = v
res["rango_base"] = rankdata(-y0, method="min").astype(int)
yeq, *_ = calcular(ind, wc=np.ones(4) / 4)
res["IVHG_pesos_iguales"] = yeq

# ---------------- Monte Carlo global ----------------
rng = np.random.default_rng(20261129)
NSIM = 10_000
fac = {k: [] for k in ["normalizacion", "agregacion", "esquema_pesos", "fuente_cambio_glaciar",
                       "fuente_hidroclima", "metrica_exposicion", "incluye_demanda", "incluye_pobreza",
                       "incluye_precipitacion", "w_H", "w_E", "w_S", "w_A"]}
R = np.empty((NSIM, n))
for s in range(NSIM):
    met = rng.choice(["minmax", "rango", "zcdf"])
    agr = rng.choice(["geometrica", "aritmetica"])
    esq = rng.choice(["ahp", "iguales"])
    fg = rng.choice(["hugonnet", "inventario"])
    fh = rng.choice(["pisco", "era5"])
    ex = rng.choice(["poblacion", "densidad"])
    dem, pob, pre = rng.choice([1, 0]), rng.choice([1, 0]), rng.choice([1, 0])
    t = ind.copy()
    if fg == "inventario":
        t["H1"] = alt["H1"]
    if fh == "era5":
        t["H2"], t["S1"] = alt["H2"], alt["S1"]
    if ex == "densidad":
        t["E1"] = alt["E1"]
    comp = {kk: list(v) for kk, v in COMP.items()}
    if not dem:
        comp["E"].remove("E2")
    if not pob:
        comp["A"].remove("A2")
    if not pre:
        comp["H"].remove("H2")
    centro = W_AHP if esq == "ahp" else np.ones(4) / 4
    wc = rng.dirichlet(40 * centro)
    wi = {kk: rng.dirichlet([4] * len(v)) for kk, v in comp.items() if len(v) > 1}
    y, *_ = calcular(t[[c for v in comp.values() for c in v]], met, agr, wc, wi, comp)
    R[s] = rankdata(-y, method="average")
    for kk, v in zip(fac, [met, agr, esq, fg, fh, ex, dem, pob, pre, *wc]):
        fac[kk].append(v)
F = pd.DataFrame(fac)
np.save(OUT / "mc_rangos.npy", R)
F.to_csv(OUT / "mc_factores.csv", index=False)

res["rango_mediana"] = np.median(R, 0)
res["rango_p05"] = np.percentile(R, 5, 0)
res["rango_p95"] = np.percentile(R, 95, 0)
res["prob_top5"] = (R <= 5).mean(0)


def clase(p):
    return "Muy alta" if p >= .75 else "Alta" if p >= .5 else "Media" if p >= .25 else "Baja" if p >= .05 else "Muy baja"


res["prioridad"] = res.prob_top5.map(clase)
res = res.sort_values(["rango_mediana", "prob_top5"], ascending=[True, False])
res.to_csv(OUT / "IVHG_resultados.csv", index=False, encoding="utf-8")


def primer_orden(Rm, x, bins=10):
    x = pd.Series(x)
    g = pd.qcut(x, bins, labels=False, duplicates="drop") if x.dtype.kind == "f" else x.astype(str)
    vt = Rm.var(0)
    med = pd.DataFrame(Rm).groupby(g.values).mean()
    p = pd.Series(g.values).value_counts(normalize=True).reindex(med.index).values
    return np.nanmean(((med - Rm.mean(0)) ** 2).mul(p, axis=0).sum(0).values / vt)


sens = pd.Series({kk: primer_orden(R, F[kk].values) for kk in F}).sort_values(ascending=False)
sens.rename("Si").to_csv(OUT / "sensibilidad_primer_orden.csv")
pd.DataFrame(N0).corr("spearman").to_csv(OUT / "correlacion_indicadores_spearman.csv")
res[COMPONENTES + ["IVHG"]].corr("spearman").to_csv(OUT / "correlacion_componentes_spearman.csv")

print("Pesos AHP:", dict(zip(COMPONENTES, W_AHP.round(3))), "CR =", round(CR, 3))
print(res[["NOMBRE", "VERTIENTE", "IVHG", "rango_base", "rango_mediana", "rango_p05", "rango_p95",
           "prob_top5", "prioridad"]].round(3).to_string(index=False))
print("rho(AHP, iguales) =", round(spearmanr(res.IVHG, res.IVHG_pesos_iguales)[0], 3))
print(sens.round(3))
