"""08. Figure of 2050 priorities (Fig. 5) and exploratory comparison with external records (Fig. S2).
Requires the outputs of scripts 02, 03, 05 and 07."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT, FIG = ROOT / "salidas", ROOT / "figures"
FIG.mkdir(exist_ok=True)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
mpl.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 9, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
r = pd.read_csv(OUT / "IVHG_resultados.csv", dtype={"CODIGO": str})


def save(fig, name):
    fig.savefig(FIG / f"{name}.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(FIG / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


# Fig. 5
t = pd.read_csv(OUT/"robustez_2050.csv", dtype={"CODIGO":str}); t["name"] = t.NOMBRE.str.replace("IC ","",regex=False)
t = t.merge(pd.read_csv(OUT/"escenario_2050.csv", dtype={"CODIGO":str})[["CODIGO","perdida_vol_ssp126","perdida_vol_ssp585"]], on="CODIGO").sort_values("P5_hoy")
fig,(a,b) = plt.subplots(1,2,figsize=(8.2,5.8),sharey=True); y = np.arange(len(t))
a.barh(y-.18,t.perdida_vol_ssp126,.36,color="#86b6ef",label="SSP1-2.6"); a.barh(y+.18,t.perdida_vol_ssp585,.36,color="#1c5cab",label="SSP5-8.5")
a.set_yticks(y,t.name); a.set_xlabel("Ice volume loss 2020–2050 (%)"); a.set_xlim(0,100); a.grid(axis="x",color=GRID,lw=.6); a.set_axisbelow(True)
a.legend(frameon=False,fontsize=8,ncol=2,loc="lower left",bbox_to_anchor=(0,1.0)); a.text(-.06,1.03,"a",transform=a.transAxes,fontsize=11,fontweight="bold",ha="right")
b.axvline(.5,color=INK2,lw=.9,ls="--",zorder=0)
base=(t.P5_base126+t.P5_base585)/2
for i,(p,q) in enumerate(zip(base,t.P5_ssp585)): b.plot([p,q],[i,i],color="#c9c8c2",lw=2,zorder=1)
for x,mk,fc,ec,l,s in ((t.P5_hoy,"D","white",INK,"Observed",30),(base,"o","#86b6ef","#1c5cab","Baseline 2000–2020",36),(t.P5_ssp126,"^","#eb6834","white","2050 SSP1-2.6",30),(t.P5_ssp585,"s","#0d366b","white","2050 SSP5-8.5",32)):
    b.scatter(x,y,s=s,marker=mk,facecolor=fc,edgecolor=ec,linewidth=.9,label=l,zorder=5 if mk=="^" else 3)
b.set_xlim(-.03,1); b.set_xlabel("P(top 5)"); b.grid(color=GRID,lw=.6); b.set_axisbelow(True); b.legend(frameon=False,fontsize=8,loc="lower right")
b.text(-.02,1.03,"b",transform=b.transAxes,fontsize=11,fontweight="bold",ha="right"); fig.tight_layout(); save(fig,"Figure_5_robust_2050")
# Fig. S2
from scipy.stats import spearmanr, mannwhitneyu
m = r.merge(pd.read_csv(OUT/"validacion_externa.csv",dtype={"CODIGO":str}),on="CODIGO",suffixes=("","_v")); fig,(b1,b2)=plt.subplots(1,2,figsize=(8,3.6))
def lab(v):
    x,z=spearmanr(m.IVHG,v),spearmanr(-m.rango_mediana,v); f=lambda q:f"ρ = {q[0]+0:.2f}, p = {q[1]:.2f}".replace("-0.00","0.00").replace("-","−"); return f"Reference: {f(x)}\nMedian rank: {f(z)}"
b1.scatter(m.IVHG,m.frac_pob_emergencia_deficit*100,s=34,color="#1c5cab"); b1.set_ylabel("Population in districts under\nwater-deficit emergency (%)")
b2.scatter(m.IVHG,m.conflictos_agua,s=34,color="#1c5cab"); b2.set_ylabel("Active water-related conflicts"); b2.yaxis.get_major_locator().set_params(integer=True)
for ax,v,l in((b1,m.frac_pob_emergencia_deficit,"a"),(b2,m.conflictos_agua,"b")):
    ax.set_xlabel("GWVI (reference configuration)"); ax.grid(color=GRID,lw=.6); ax.set_axisbelow(True); ax.set_title(lab(v),fontsize=8,loc="right"); ax.set_title(l,loc="left",fontweight="bold",fontsize=11)
fig.tight_layout(); save(fig,"Figure_S2"); print(spearmanr(r.IVHG,r.IVHG_pesos_iguales))
