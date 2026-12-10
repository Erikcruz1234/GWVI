"""07. Robustez de la prioridad actual y a 2050 (incertidumbre conjunta índice + clima).
Cada una de las 10 000 configuraciones se evalúa, con los mismos factores, en el presente y en 2050
(SSP1-2.6 y SSP5-8.5); el GCM se sortea por configuración. Se separa el efecto del cambio de
amenaza (H1) y el de la sensibilidad (S2). También: pruebas de comparación con registros externos.
"""
import contextlib, importlib.util, io
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata, spearmanr, mannwhitneyu

V5 = Path(__file__).resolve().parents[1]; OUT = V5 / "salidas"
spec = importlib.util.spec_from_file_location("idx", V5 / "scripts" / "02_index_uncertainty.py")
idx = importlib.util.module_from_spec(spec)
# 02 se ejecuta al importarlo: es determinista (misma semilla) y reescribe sus mismas salidas.
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(idx)
d, ind, alt = idx.d, idx.ind, idx.alt
P = pd.read_csv(OUT / "proyecciones_oggm_por_gcm.csv", dtype={"CODIGO": str})
G = sorted(P.gcm.unique()); cod = d.CODIGO.values
proj = {}
for g in G:
    for s in ("ssp126", "ssp585"):
        q = P[(P.gcm == g) & (P.ssp == s)].set_index("CODIGO").loc[cod]
        proj[g, s] = (q.perdida_vol_2020_2050_pct.values,
                      np.log10((d.fraccion_glaciarizada_pct * q.frac_area_2050.values).clip(lower=1e-4)).values)
# Línea base comparable: pérdida relativa de volumen 2000-2020 con las mismas corridas OGGM
V = pd.read_csv(OUT / "proyecciones_oggm_series.csv", dtype={"CODIGO": str})
V = V[V.anio.isin([2000, 2020])].pivot_table(index=["gcm", "ssp", "CODIGO"], columns="anio", values="vol")
V["p"] = (V[2000] - V[2020]) / V[2000] * 100
base_h = {(g, s): V.loc[(g, s)].p.loc[cod].values for g in G for s in ("ssp126", "ssp585")}
# Mismos sorteos que 02 (misma semilla y orden); el GCM usa un generador aparte
rng, rng_g = np.random.default_rng(20261129), np.random.default_rng(20261209); N = 10_000; n = len(d)
sal = {k: np.empty((N, n)) for k in ("hoy", "h126", "s126", "ssp126", "h585", "s585", "ssp585", "base126", "base585")}
gs = []
for i in range(N):
    met = rng.choice(["minmax", "rango", "zcdf"]); agr = rng.choice(["geometrica", "aritmetica"])
    esq = rng.choice(["ahp", "iguales"]); fg = rng.choice(["hugonnet", "inventario"])
    fh = rng.choice(["pisco", "era5"]); ex = rng.choice(["poblacion", "densidad"])
    dem, pob, pre = rng.choice([1, 0]), rng.choice([1, 0]), rng.choice([1, 0])
    g = rng_g.choice(G); gs.append(g)
    t = ind.copy()
    if fg == "inventario": t["H1"] = alt["H1"]
    if fh == "era5": t["H2"], t["S1"] = alt["H2"], alt["S1"]
    if ex == "densidad": t["E1"] = alt["E1"]
    comp = {k: list(v) for k, v in idx.COMP.items()}
    if not dem: comp["E"].remove("E2")
    if not pob: comp["A"].remove("A2")
    if not pre: comp["H"].remove("H2")
    wc = rng.dirichlet(40 * (idx.W_AHP if esq == "ahp" else np.ones(4) / 4))
    wi = {k: rng.dirichlet([4] * len(v)) for k, v in comp.items() if len(v) > 1}
    def rk(h=None, s=None):
        u = t.copy()
        if h is not None: u["H1"] = h
        if s is not None: u["S2"] = s
        y, *_ = idx.calcular(u[[c for v in comp.values() for c in v]], met, agr, wc, wi, comp)
        return rankdata(-y)
    sal["hoy"][i] = rk()
    for e, a in (("ssp126", "126"), ("ssp585", "585")):
        h, s = proj[g, e]
        sal["base" + a][i] = rk(base_h[g, e])
        sal["h" + a][i], sal["s" + a][i], sal[e][i] = rk(h), rk(None, s), rk(h, s)
np.savez_compressed(OUT / "mc_2050_rangos.npz", **sal)
T = pd.DataFrame({"CODIGO": cod, "NOMBRE": d.NOMBRE})
for k, R in sal.items():
    T["P5_" + k] = (R <= 5).mean(0); T["med_" + k] = np.median(R, 0)
for e in ("ssp126", "ssp585"):
    b = sal["base" + e[3:]]
    T["P_sube_base_" + e] = (sal[e] < b).mean(0); T["P_baja_base_" + e] = (sal[e] > b).mean(0)
    T["P_sube_" + e] = (sal[e] < sal["hoy"]).mean(0)
    T["P_amb_" + e] = ((sal[e] <= 5) & (sal["hoy"] <= 5)).mean(0)
T = T.sort_values("P5_hoy", ascending=False); T.to_csv(OUT / "robustez_2050.csv", index=False, encoding="utf-8")
print(T[[c for c in T if c in('NOMBRE','P5_hoy','P5_s585','P5_base126','P5_ssp126','P5_base585','P5_ssp585','med_hoy','med_base585','med_ssp585') or '_base_' in c]].round(3).to_string())
print({k: (round(spearmanr(T["P5_hoy"],T["P5_"+k])[0],2), round(spearmanr(T["med_hoy"],T["med_"+k])[0],2)) for k in sal})
print({k: round(spearmanr(T["med_base"+k[3:]],T["med_"+k])[0],2) for k in ("ssp126","ssp585")})
print(pd.DataFrame(base_h,index=d.NOMBRE).round(0).T.median())
gs = np.array(gs)
for e in ("ssp126", "ssp585"):
    Q = np.array([(sal[e][gs == g] <= 5).mean(0) for g in G]); print(e, {nm: (round(a, 2), round(b, 2)) for nm, a, b in zip(d.NOMBRE, Q.min(0), Q.max(0)) if b > .3})
# convergencia
for h in (slice(0, 5000), slice(5000, None)): print("mitad", np.abs((sal["ssp585"][h] <= 5).mean(0) - (sal["ssp585"] <= 5).mean(0)).max())
print("rangos OK presente vs 02:", np.abs((np.load(OUT / "mc_rangos.npy") <= 5).mean(0) - (sal["hoy"] <= 5).mean(0)).max())
# comparación externa, todas las pruebas
res = pd.read_csv(OUT / "IVHG_resultados.csv", dtype={"CODIGO": str})
m = res.merge(pd.read_csv(OUT / "validacion_externa.csv", dtype={"CODIGO": str}), on="CODIGO").merge(
    d[["CODIGO", "poblacion_2020", "area_cuenca_km2", "hielo_2020_km2"]], on="CODIGO")
for a in ("IVHG", "rango_mediana"):
    x = m[a] * (1 if a == "IVHG" else -1)
    print(a, spearmanr(x, m.conflictos_agua), spearmanr(x, m.frac_pob_emergencia_deficit), spearmanr(x, m.hielo_2020_km2))
c = m.conflictos_agua > 0
print("MW 1 cola", mannwhitneyu(m.IVHG[c], m.IVHG[~c], alternative="greater").pvalue, "2 colas", mannwhitneyu(m.IVHG[c], m.IVHG[~c]).pvalue, c.sum())
print("conflictos~poblacion", spearmanr(m.conflictos_agua, m.poblacion_2020), "area", spearmanr(m.conflictos_agua, m.area_cuenca_km2))
eq = res.IVHG_pesos_iguales
print("rho comp con pesos iguales", {k: round(spearmanr(res[k], eq)[0], 2) for k in "HESA"}, "AHP", {k: round(spearmanr(res[k], res.IVHG)[0], 2) for k in "HESA"})
dd = d.merge(res, on="CODIGO"); top = dd[dd.prioridad.isin(["Muy alta", "Alta"])]
for v in ("hielo_2020_km2", "poblacion_2020", "demanda_licenciada_hm3"): print(v, top[v].sum(), top[v].sum() / dd[v].sum())
print(dd.sort_values("rango_mediana")[["NOMBRE_x", "hielo_2020_km2", "mb_mwe_anio", "dependencia_desbalance_pisco", "almac_m3_per_capita", "pobreza_pct", "demanda_licenciada_hm3", "poblacion_2020", "pisco_precip_tend_mm_anio", "area_cuenca_km2"]].round(3).to_string())
