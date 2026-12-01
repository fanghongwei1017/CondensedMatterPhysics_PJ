"""Plot representative open-square marker fields saved by marker_scan.py."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/bulk"
FIGS = ROOT / "figs/bulk"
plt.rcParams.update({"font.family":"STIXGeneral", "mathtext.fontset":"stix",
                     "font.size":10, "pdf.fonttype":42, "axes.linewidth":0.65})
fig, axes = plt.subplots(1,3,figsize=(7.05,2.36))
fig.subplots_adjust(left=.065,right=.895,bottom=.21,top=.84,wspace=.24)
for ax, width, letter in zip(axes, (0,4,8.5), "abc"):
    marker = np.load(DATA / f"marker_map_W{width:g}.npz")["marker"]
    image = ax.imshow(marker.T, origin="lower", interpolation="nearest",
                      cmap="RdBu_r",vmin=-2,vmax=2)
    n = marker.shape[0]
    ax.add_patch(Rectangle((n/4-.5,n/4-.5),n/2,n/2,linewidth=.85,linestyle="--",
                           edgecolor=".13",facecolor="none"))
    ax.set_xticks([0,12,23])
    ax.set_yticks([0,12,23])
    ax.set_xlabel("$x$")
    ax.set_title(f"({letter})   $W={width:g}$", fontsize=10.5,loc="left",pad=3.2)
    ax.tick_params(length=2.6,width=.65,pad=2)
axes[0].set_ylabel("$y$")
for ax in axes[1:]:
    ax.tick_params(labelleft=False)
cax = fig.add_axes([.909,.245,.014,.555])
cbar = fig.colorbar(image,cax=cax,extend="both",ticks=[-2,-1,0,1,2])
cbar.set_label(r"$c(\mathbf{r})$",labelpad=3)
cbar.ax.tick_params(length=2.5,width=.65,pad=2)
FIGS.mkdir(parents=True, exist_ok=True)
fig.savefig(FIGS / "marker_maps.pdf",bbox_inches="tight",pad_inches=.025)
plt.close(fig)
