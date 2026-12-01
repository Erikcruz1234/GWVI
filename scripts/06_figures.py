"""
08. Figures in English for Ecological Indicators (separate files: TIFF 600 dpi LZW + vector PDF).
Journal rules applied: no title inside the figure; maps show only the study area
(bounding box of the 20 basins); colour-blind-safe palette; Figure_N naming.
Also builds the graphical abstract (>= 1328 px wide, landscape).
"""
import os
import warnings
from pathlib import Path

import geopandas as gpd
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch, Patch

warnings.filterwarnings("ignore")
V5 = Path(__file__).resolve().parents[1]   # raíz del repositorio
OUT = V5 / "salidas"
FIG = V5 / "figures"
FIG.mkdir(parents=True, exist_ok=True)
# Carpeta con las capas base (ver README, sección "Input data"). Se puede cambiar con la
# variable de entorno IVHG_DATA.
GEO = Path(os.environ.get("IVHG_DATA", Path(__file__).resolve().parents[1] / "data" / "raw"))
EA = "ESRI:102033"

INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"
VERT = {"Amazonas": "#2a78d6", "Pacifico": "#eb6834", "Titicaca": "#1baf7a"}
VLAB = {"Amazonas": "Amazon", "Pacifico": "Pacific", "Titicaca": "Titicaca"}
PRIO_ES = ["Muy alta", "Alta", "Media", "Baja", "Muy baja"]
PRIO_EN = {"Muy alta": "Very high", "Alta": "High", "Media": "Medium", "Baja": "Low", "Muy baja": "Very low"}
PCOL = {"Very high": "#0d366b", "High": "#1c5cab", "Medium": "#3987e5", "Low": "#86b6ef", "Very low": "#cde2fb"}
SEQ = LinearSegmentedColormap.from_list("blue", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK2,
                     "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF})

r = pd.read_csv(OUT / "IVHG_resultados.csv", dtype={"CODIGO": str})
r["name"] = r.NOMBRE.str.replace("IC ", "", regex=False)
r["priority"] = r.prioridad.map(PRIO_EN)


def save(fig, name):
    fig.savefig(FIG / f"{name}.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", dpi=600)
    fig.savefig(FIG / f"{name}.png", dpi=200, bbox_inches="tight")   # preview embedded in the manuscript
    plt.close(fig)


def vert_legend(ax, **kw):
    ax.legend(handles=[Patch(color=c, label=VLAB[k]) for k, c in VERT.items()], frameon=False, fontsize=7, **kw)


# ---------- Figure 1: map (study area only) ----------
dom = gpd.read_file(OUT / "cuencas_dominio.gpkg", layer="cuencas_dominio").merge(
    r[["CODIGO", "priority", "name"]], on="CODIGO")
x0, y0, x1, y1 = dom.total_bounds
pad = 30e3
DISCO_D = (GEO / "Glaciares2020.shp").exists()
if DISCO_D:
    cu = gpd.read_file(GEO / "zipfolder55/UnidadesHidrograficas.shp").to_crs(EA)
    cu["geometry"] = cu.make_valid()
    g20 = gpd.read_file(GEO / "Glaciares2020.shp").to_crs(EA)
    ice = g20[g20.Tipo.isin(["GLD", "GCD"])]
else:
    print("AVISO: disco D no disponible; la Figura 1 se genera sin unidades de fondo ni hielo (provisional).")
    cu = dom.iloc[0:0]
    ice = dom.iloc[0:0]
fig, ax = plt.subplots(figsize=(6.6, 7.4))
if len(cu):
    cu.cx[x0:x1, y0:y1].plot(ax=ax, color="#f0efec", edgecolor="#d6d5cf", linewidth=0.3)
for k in ["Very high", "High", "Medium", "Low", "Very low"]:
    sub = dom[dom.priority == k]
    if len(sub):
        sub.plot(ax=ax, color=PCOL[k], edgecolor=SURF, linewidth=0.8)
if len(ice):
    ice.cx[x0:x1, y0:y1].plot(ax=ax, color="#d03b3b", linewidth=0, rasterized=True)
off = {"Santa": (-200e3, 0), "Alto Marañón V": (230e3, 40e3), "Pativilca": (-200e3, -40e3),
       "Rímac": (-170e3, 0), "Suches": (120e3, -60e3), "Azángaro": (-230e3, 0), "Inambari": (170e3, 40e3)}
for _, row in dom[dom.priority.isin(["Very high", "High", "Medium"])].iterrows():
    p = row.geometry.representative_point()
    dx, dy = off.get(row["name"], (0, 0))
    ax.annotate(row["name"], (p.x, p.y), xytext=(p.x + dx, p.y + dy), fontsize=7, color=INK, ha="center",
                va="center", arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5),
                bbox=dict(boxstyle="round,pad=0.15", fc=SURF, ec="none", alpha=0.85))
ax.set_xlim(x0 - pad, x1 + pad)
ax.set_ylim(y0 - pad, y1 + pad)
ax.set_axis_off()
# scale bar 200 km
sbx, sby = x0 + 20e3, y0 + 10e3
ax.plot([sbx, sbx + 200e3], [sby, sby], color=INK, lw=2)
ax.text(sbx + 100e3, sby + 18e3, "200 km", ha="center", fontsize=7)
ax.annotate("N", xy=(x1 - 10e3, y1 - 20e3), xytext=(x1 - 10e3, y1 - 110e3), ha="center", fontsize=9,
            arrowprops=dict(arrowstyle="-|>", color=INK, lw=1))
leg = [Patch(color=PCOL[k], label=k) for k in ["Very high", "High", "Medium", "Low", "Very low"]]
leg += [Patch(color="#d03b3b", label="Glacier ice (2020)"),
        Patch(facecolor="#f0efec", edgecolor="#d6d5cf", label="Other hydrographic units")]
ax.legend(handles=leg, title="Priority class", loc="lower left", fontsize=7, title_fontsize=7.5,
          frameon=False, bbox_to_anchor=(0.0, 0.08))
save(fig, "Figure_1")

# ---------- Figure 2: ranking with uncertainty ----------
rr = r.sort_values(["rango_mediana", "prob_top5"], ascending=[False, True]).reset_index(drop=True)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8, 6), sharey=True, gridspec_kw={"width_ratios": [2.2, 1]})
y = np.arange(len(rr))
for i, row in rr.iterrows():
    c = VERT[row.VERTIENTE]
    a1.plot([row.rango_p05, row.rango_p95], [i, i], color=c, lw=2, solid_capstyle="round")
    a1.scatter(row.rango_mediana, i, s=40, color=c, edgecolor=SURF, linewidth=1.5, zorder=3)
    a1.scatter(row.rango_base, i, s=22, marker="|", color=INK, zorder=4)
a1.set_yticks(y, rr["name"])
a1.set_xlim(20.5, 0.5)
a1.set_xticks([1, 5, 10, 15, 20])
a1.set_xlabel("Rank (1 = highest risk): median and 90% interval")
a1.grid(axis="x", color=GRID, lw=0.6)
a1.legend(handles=[Patch(color=c, label=VLAB[k]) for k, c in VERT.items()] +
          [plt.Line2D([], [], marker="|", ls="", color=INK, label="Reference configuration")],
          loc="upper left", fontsize=7, frameon=False)
a1.text(-0.02, 1.02, "(a)", transform=a1.transAxes, fontsize=9, fontweight="bold")
a2.barh(y, rr.prob_top5, color=[PCOL[p] for p in rr.priority], height=0.7)
for i, v in enumerate(rr.prob_top5):
    a2.text(v + 0.02, i, f"{v:.2f}", va="center", fontsize=7, color=INK2)
a2.set_xlim(0, 1.15)
a2.set_xlabel("P(basin among the five highest-risk)")
for t in [0.05, 0.25, 0.5, 0.75]:
    a2.axvline(t, color=GRID, lw=0.6, zorder=0)
a2.text(-0.02, 1.02, "(b)", transform=a2.transAxes, fontsize=9, fontweight="bold")
fig.tight_layout()
save(fig, "Figure_2")

# ---------- Figure 3: component heatmap ----------
comp = ["H", "E", "S", "A"]
lab = ["Hazard\n(H)", "Exposure\n(E)", "Sensitivity\n(S)", "Lack of adaptive\ncapacity (A)"]
rr2 = r.sort_values(["rango_mediana", "prob_top5"], ascending=[True, False])
M = rr2[comp].values
fig, ax = plt.subplots(figsize=(5.2, 6.5))
im = ax.imshow(M, cmap=SEQ, vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(4), lab, fontsize=7.5)
ax.set_yticks(range(len(rr2)), rr2["name"], fontsize=7.5)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
for i in range(M.shape[0]):
    for j in range(4):
        ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=6.5, color=SURF if M[i, j] > 0.55 else INK)
ax.set_xticks(np.arange(-.5, 4), minor=True)
ax.set_yticks(np.arange(-.5, len(rr2)), minor=True)
ax.grid(which="minor", color=SURF, lw=2)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
cb.set_label("Normalized score (0-1)")
cb.outline.set_visible(False)
save(fig, "Figure_3")

# ---------- Figure 4: first-order sensitivity ----------
s = pd.read_csv(OUT / "sensibilidad_primer_orden.csv", index_col=0).iloc[:, 0].sort_values()
names = {"w_S": "Weight of S", "fuente_cambio_glaciar": "Glacier-change source", "w_A": "Weight of A",
         "esquema_pesos": "Weighting scheme (AHP / equal)", "w_E": "Weight of E",
         "incluye_pobreza": "Inclusion of poverty", "incluye_precipitacion": "Inclusion of precipitation",
         "w_H": "Weight of H", "metrica_exposicion": "Exposure metric",
         "fuente_hidroclima": "Hydroclimate source (PISCO / ERA5)", "agregacion": "Aggregation rule",
         "normalizacion": "Normalization method", "incluye_demanda": "Inclusion of licensed demand"}
fig, ax = plt.subplots(figsize=(5.6, 3.9))
ax.barh([names.get(k, k) for k in s.index], s.values, color="#2a78d6", height=0.6)
for i, v in enumerate(s.values):
    ax.text(v + 0.003, i, f"{v:.2f}", va="center", fontsize=7, color=INK2)
ax.set_xlabel("First-order sensitivity index (mean of 20 basins)")
ax.grid(axis="x", color=GRID, lw=0.6)
save(fig, "Figure_4")

# ---------- Figure 5: external validation ----------
val = pd.read_csv(OUT / "validacion_externa.csv", dtype={"CODIGO": str})
vr = pd.read_csv(OUT / "validacion_resultados.csv")
mv = r.merge(val, on="CODIGO", suffixes=("", "_v"))
fig, (b1, b2) = plt.subplots(1, 2, figsize=(8, 3.6))
for k, c in VERT.items():
    t = mv[mv.VERTIENTE == k]
    b1.scatter(t.IVHG, t.frac_pob_emergencia_deficit * 100, s=36, color=c, edgecolor=SURF, linewidth=1, zorder=3)
offs = {"Suches": (4, -10), "Azángaro": (-30, -10), "Inambari": (-20, 5), "Santa": (-8, 6), "Alto Marañón V": (-40, 6)}
for _, row in mv.iterrows():
    if row["name"] in offs:
        b1.annotate(row["name"], (row.IVHG, row.frac_pob_emergencia_deficit * 100), fontsize=6, color=INK2,
                    xytext=offs[row["name"]], textcoords="offset points")
r1, r0 = vr.iloc[1], vr.iloc[0]
b1.set_xlabel("GWVI")
b1.set_ylabel("Population in districts under water-\ndeficit emergency (%)")
b1.text(0.02, 0.88, f"ρ (median rank) = {round(r1.rho_rango_mediano, 2) + 0.0:.2f}, p = {r1.p_rango_mediano:.2f}",
        transform=b1.transAxes, fontsize=7.5)
b1.grid(color=GRID, lw=0.6)
vert_legend(b1, loc="center right")
b1.text(-0.02, 1.03, "(a)", transform=b1.transAxes, fontsize=9, fontweight="bold")
groups = [mv.IVHG[mv.conflictos_agua == 0], mv.IVHG[mv.conflictos_agua > 0]]
bp = b2.boxplot(groups, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=INK))
for patch, col in zip(bp["boxes"], ["#cde2fb", "#1c5cab"]):
    patch.set_facecolor(col)
    patch.set_edgecolor(INK2)
for i, g in enumerate(groups, start=1):
    b2.scatter(np.random.default_rng(1).normal(i, 0.04, len(g)), g, s=14, color=INK, zorder=3)
b2.set_xticks([1, 2], [f"No conflict\n(n = {len(groups[0])})", f"Water conflict\n(n = {len(groups[1])})"])
b2.set_ylabel("GWVI")
b2.text(0.98, 0.04, f"ρ (median rank) = {r0.rho_rango_mediano:.2f}, p = {r0.p_rango_mediano:.2f}\n"
        f"Mann-Whitney p = {r0.mannwhitney_p:.3f}", transform=b2.transAxes, ha="right", va="bottom", fontsize=7.5)
b2.grid(axis="y", color=GRID, lw=0.6)
b2.text(-0.02, 1.03, "(b)", transform=b2.transAxes, fontsize=9, fontweight="bold")
fig.tight_layout()
save(fig, "Figure_5")

# ---------- Figure 6: 2050 ----------
fu = pd.read_csv(OUT / "escenario_2050.csv", dtype={"CODIGO": str}).sort_values("perdida_vol_ssp585")
fu["name"] = fu.NOMBRE.str.replace("IC ", "", regex=False)
fig, (c1, c2) = plt.subplots(1, 2, figsize=(8.2, 5.6), sharey=True, gridspec_kw={"width_ratios": [1.3, 1]})
yy = np.arange(len(fu))
c1.barh(yy - 0.18, fu.perdida_vol_ssp126, height=0.36, color="#86b6ef", label="SSP1-2.6")
c1.barh(yy + 0.18, fu.perdida_vol_ssp585, height=0.36, color="#1c5cab", label="SSP5-8.5")
c1.set_yticks(yy, fu["name"])
c1.set_xlabel("Ice volume loss 2020-2050 (%)")
c1.grid(axis="x", color=GRID, lw=0.6)
c1.legend(frameon=False, fontsize=7, loc="lower right")
c1.text(-0.02, 1.02, "(a)", transform=c1.transAxes, fontsize=9, fontweight="bold")
for i, row in enumerate(fu.itertuples()):
    c2.plot([row.rango_base, row.rango_2050_ssp585], [i, i], color=GRID, lw=2, zorder=1)
    c2.scatter(row.rango_base, i, s=26, color="#86b6ef", zorder=3)
    c2.scatter(row.rango_2050_ssp585, i, s=26, color="#0d366b", zorder=3)
c2.set_xlim(20.5, 0.5)
c2.set_xticks([1, 5, 10, 15, 20])
c2.set_xlabel("GWVI rank (1 = highest risk)")
c2.grid(axis="x", color=GRID, lw=0.6)
c2.legend(handles=[plt.Line2D([], [], marker="o", ls="", color="#86b6ef", label="Present"),
                   plt.Line2D([], [], marker="o", ls="", color="#0d366b", label="2050, SSP5-8.5")],
          frameon=False, fontsize=7, loc="lower left")
c2.text(-0.02, 1.02, "(b)", transform=c2.transAxes, fontsize=9, fontweight="bold")
fig.tight_layout()
save(fig, "Figure_6")

# ---------- Figure A.1 (supplementary): indicator correlation ----------
cm = pd.read_csv(OUT / "correlacion_indicadores_spearman.csv", index_col=0)
div = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f0efec", "#e34948"])
fig, ax = plt.subplots(figsize=(4.8, 4.1))
im = ax.imshow(cm.values, cmap=div, vmin=-1, vmax=1)
ax.set_xticks(range(len(cm)), cm.columns)
ax.set_yticks(range(len(cm)), cm.columns)
for i in range(len(cm)):
    for j in range(len(cm)):
        ax.text(j, i, f"{cm.values[i, j]:.2f}", ha="center", va="center", fontsize=6.5, color=INK)
for s_ in ax.spines.values():
    s_.set_visible(False)
cb = fig.colorbar(im, ax=ax, fraction=0.045)
cb.set_label("Spearman's ρ")
cb.outline.set_visible(False)
save(fig, "Figure_A1")

# ---------- Graphical abstract (landscape, 13 cm readable) ----------
fig = plt.figure(figsize=(13 / 2.54 * 1.6, 5 / 2.54 * 1.6))   # ~20.8 x 8 cm
gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.25, 1.0], wspace=0.08)
axm = fig.add_subplot(gs[0])
for k in ["Very high", "High", "Medium", "Low", "Very low"]:
    sub = dom[dom.priority == k]
    if len(sub):
        sub.plot(ax=axm, color=PCOL[k], edgecolor=SURF, linewidth=0.5)
axm.set_axis_off()
axm.set_title("Priority of 20 glacierized basins", fontsize=8, color=INK)
axm.legend(handles=[Patch(color=PCOL[k], label=k) for k in ["Very high", "High", "Medium", "Low", "Very low"]],
           fontsize=6, frameon=False, loc="lower left")
axf = fig.add_subplot(gs[1])
axf.set_axis_off()
axf.set_xlim(0, 10)
axf.set_ylim(0, 10)
boxes = [("Hazard: glacier mass\nloss, rainfall trend", 8.4, "#86b6ef"),
         ("Exposure: population,\nlicensed water demand", 6.2, "#86b6ef"),
         ("Sensitivity: glacier share\nof dry-season flow", 4.0, "#1c5cab"),
         ("Lack of adaptive capacity:\nstorage, poverty", 1.8, "#86b6ef")]
for txt, yb, col in boxes:
    axf.add_patch(FancyBboxPatch((0.2, yb - 0.85), 5.2, 1.7, boxstyle="round,pad=0.1", fc=col, ec="none"))
    axf.text(2.8, yb, txt, ha="center", va="center", fontsize=5.8, color=SURF if col == "#1c5cab" else INK)
    axf.annotate("", xy=(6.6, 5.1), xytext=(5.5, yb), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.8))
axf.add_patch(FancyBboxPatch((6.5, 3.7), 3.4, 2.8, boxstyle="round,pad=0.1", fc="#0d366b", ec="none"))
axf.text(8.2, 5.1, "GWVI\nAHP weights\ngeometric\nmean\n10,000 runs", ha="center", va="center", fontsize=5.8, color=SURF)
axf.set_title("IPCC risk framework", fontsize=8, color=INK)
axr = fig.add_subplot(gs[2])
axr.set_axis_off()
axr.set_xlim(0, 10)
axr.set_ylim(0, 10)
msgs = ["Very high / high priority:\nSuches, Azángaro, Santa,\nAlto Marañón V, Inambari",
        "Validated against water\nconflicts (ρ = 0.51)",
        "2050: ice volume -56% to -74%;\npriority shifts to Santa,\nAlto Marañón V, Pativilca"]
for i, m in enumerate(msgs):
    yb = 8.2 - i * 3.2
    axr.add_patch(FancyBboxPatch((0.2, yb - 1.25), 9.4, 2.5, boxstyle="round,pad=0.1", fc="#f0efec", ec="none"))
    axr.text(4.9, yb, m, ha="center", va="center", fontsize=6.5, color=INK)
axr.set_title("Key results", fontsize=8, color=INK)
fig.savefig(FIG / "Graphical_abstract.tif", dpi=500, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
fig.savefig(FIG / "Graphical_abstract.png", dpi=300, bbox_inches="tight")
plt.close(fig)
print("Figures written to", FIG)
