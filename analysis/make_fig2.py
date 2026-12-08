"""Fig. 2 - timing of predicted exported lytic hydrolases (95 genes), every row labeled.

a: linear life-cycle schematic (lifecycle_panel.png).
b: gene set enrichment (normalized enrichment scores) over the Klebsiella pneumoniae time course,
   from the precomputed fgsea tables embedded in the app.
c: the 47 genes first induced at 15 min; d: the remaining 48. Each panel shows the transcript
   log2 fold change (K. pneumoniae time course vs 0 min, GSE112863, PyDESeq2 reanalysis as stored
   in the app) beside the protein log2 fold change (vs attack phase, Lai et al. 2025).
Row pitch 0.115 in at 6 pt type. Outputs Fig2_hydrolase_timing.{pdf,png,tiff} in this folder.
"""
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from load import extract
from gsea_load import gsea
from shorten import short, KNOWN

plt.rcParams.update({"font.family": "Times New Roman", "font.size": 8,
                     "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
                     "mathtext.it": "Times New Roman:italic"})

rows = {r["locus"]: r for r in json.load(open("rows.json"))}
D = extract("DATA"); TP = D["timepoints"]; G = {g["l"]: g for g in D["genes"]}
KL = extract("KLEB_DE"); KT = extract("KLEB_DE_TIMEPOINTS")

CORE = {"peptidase", "nuclease", "glycan/PG-lytic", "lipase/esterase"}
E = [l for l, r in rows.items()
     if r["cls"] in CORE and (r["signal_peptide"] or r["tyson_secretome"]) and l in KL]
order_tp = {t: i for i, t in enumerate(KT)}
def key(l):
    r = rows[l]
    return (order_tp.get(r["kleb_first_up"], 99),
            -(max([x for x in KL[l]["fc"] if x is not None] or [0])))
E.sort(key=key)
assert len(E) == 95

K    = np.array([[np.nan if v is None else v for v in KL[l]["fc"]] for l in E])
Ksig = np.array([[(p is not None and p < 0.05) for p in KL[l]["padj"]] for l in E])
P    = np.array([[np.nan if v is None else v for v in (G[l].get("expr") or [None]*11)] for l in E])
grp  = [rows[l]["kleb_first_up"] or "never" for l in E]

def label(l):
    r = rows[l]; sym = r["gene"]; desc = KNOWN.get(l) or short(r["product"])
    if sym and desc.lower() == sym.lower():   # e.g. Bd2692 BspE: name == symbol
        desc = ""
    parts = [p for p in (l, sym, desc) if p]
    return " ".join(parts), (l in KNOWN)

SPLIT = 47                      # == size of the 15-min group, checked below
assert grp[SPLIT - 1] == "K15" and grp[SPLIT] != "K15"

FW, FH0 = 7.2, 8.8
STRIP_W = 6.9
from PIL import Image as _Im
_strip = _Im.open("lifecycle_panel.png").convert("RGB")
STRIP_H = STRIP_W * _strip.height / _strip.width
STRIP_Y = FH0 - 0.36            # bottom of the life-cycle strip
FH = STRIP_Y + STRIP_H + 0.08
PITCH = 0.115                   # inches per row
fig = plt.figure(figsize=(FW, FH))
def A(x, y, w, h):              # place axes by inches, y from the bottom
    return fig.add_axes([x/FW, y/FH, w/FW, h/FH])

TOP = FH0 - 2.55            # headroom for panel A (NES) at the top
CMAP = matplotlib.colormaps["RdBu_r"].copy()
CMAP.set_bad("#e3e3e3")          # not quantified / not tested, distinct from zero
normK = TwoSlopeNorm(vmin=-6, vcenter=0, vmax=6)
normP = TwoSlopeNorm(vmin=-3, vcenter=0, vmax=3)
tmin = [0, 15, 30, 45, 60, 120, 180, 240, 300, 360, 420]
GRPLAB = {"K30": "30", "K60": "60", "K120": "120", "K180": "180",
          "K210": "210", "never": "not induced"}

def block(x0, lo, hi, letter, header):
    """One panel: label column plus its transcript and protein heatmaps, rows [lo, hi)."""
    n = hi - lo
    h = n * PITCH
    y0 = TOP - h
    axa = A(x0 + 1.45, y0, 0.66, h)
    axb = A(x0 + 2.19, y0, 1.02, h)
    sub = slice(lo, hi)
    ia = axa.imshow(np.clip(K[sub], -6, 6), aspect="auto", cmap=CMAP,
                    norm=normK, interpolation="nearest")
    ib = axb.imshow(np.clip(P[sub], -3, 3), aspect="auto", cmap=CMAP,
                    norm=normP, interpolation="nearest")
    for (i, j), s in np.ndenumerate(Ksig[sub]):
        if s and not np.isnan(K[lo + i, j]) and abs(K[lo + i, j]) >= 1:
            axa.plot(j, i, marker=".", ms=1.5, color="k")
    for ax, ticks in ((axa, [t[1:] for t in KT]), (axb, tmin)):
        ax.set_xticks(range(len(ticks)))
        ax.set_xticklabels(ticks, fontsize=5.4, rotation=90)
        ax.set_xlabel("Minutes", fontsize=6.4, labelpad=1.5)
        ax.set_yticks([]); ax.tick_params(length=1.5, pad=1.5)
        for sp in ax.spines.values(): sp.set_linewidth(0.5)
    # row labels
    for i in range(n):
        txt, _ = label(E[lo + i])
        axa.text(-0.9, i, txt, ha="right", va="center", fontsize=6,
                 clip_on=False, transform=axa.transData)
    # group separators and rotated group names
    for i in range(1, n):
        if grp[lo + i] != grp[lo + i - 1]:
            for ax in (axa, axb): ax.axhline(i - 0.5, color="k", lw=0.5)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and grp[lo + j + 1] == grp[lo + i]: j += 1
        if grp[lo + i] in GRPLAB:
            axb.text(10.9, (i + j) / 2, GRPLAB[grp[lo + i]], rotation=90,
                     ha="left", va="center", fontsize=5.6, color="0.25",
                     clip_on=False, transform=axb.transData)
        i = j + 1
    axa.set_title("Transcript\n$\\it{K.~pneumoniae}$", loc="left", fontsize=6.8, pad=2)
    axb.set_title("Protein\n$\\it{E.~coli}$", loc="left", fontsize=6.8, pad=2)
    # panel letter in the top-left corner of the panel, with the panel heading beside it
    fig.text((x0 + 0.02) / FW, (TOP + 0.33) / FH, letter, fontsize=13,
             fontweight="bold", ha="left", va="baseline")
    fig.text((x0 + 0.22) / FW, (TOP + 0.33) / FH, header,
             fontsize=7.5, style="italic", ha="left", va="baseline")
    return ia, ib, y0

ia, ib, _ = block(0.00, 0, SPLIT, "c", "First induced at 15 min (n = 47)")
block(3.60, SPLIT, 95, "d", "Induced later, or not induced (n = 48)")

# ---- panel C
axc = A(0.62, FH0 - 1.78, 3.30, 1.18)
GS = gsea("KLEB_GSEA")["go"]["fc"]["p0"]
sets = [("peptidase activity", "#b2182b"), ("peptidoglycan metabolic process", "#ef8a62"),
        ("nuclease activity", "#2166ac"), ("amino acid catabolic process", "#4d9221")]
x = [int(t[1:]) for t in KT]
for nm, c in sets:
    y = []; sig = []
    for t in KT:
        r = [q for q in GS[t] if q["id"] == nm][0]
        y.append(r["nes"]); sig.append(r["padj"] < 0.05)
    axc.plot(x, y, "-", color=c, lw=1.2, label=nm)
    axc.scatter([a for a, s in zip(x, sig) if s], [b for b, s in zip(y, sig) if s],
                color=c, s=14, zorder=3)
    axc.scatter([a for a, s in zip(x, sig) if not s], [b for b, s in zip(y, sig) if not s],
                facecolors="white", edgecolors=c, s=14, zorder=3)
axc.axhline(0, color="k", lw=0.5)
axc.set_xticks(x); axc.tick_params(labelsize=6.5)
axc.set_xlabel("Minutes after mixing ($\\it{K.~pneumoniae}$ prey)", fontsize=7)
axc.set_ylabel("NES", fontsize=7)
axc.set_title("Gene set enrichment, transcript fold-change ranking (filled: adjusted p < 0.05)",
              loc="left", fontsize=8, pad=3)
fig.text(0.26/FW, (FH0 - 1.78 + 1.18 + 0.065)/FH, "b", fontsize=13, fontweight="bold", ha="left", va="baseline")
axc.legend(fontsize=6.3, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5))

# ---- panel a: life-cycle strip
axs = A(0.25, STRIP_Y, STRIP_W, STRIP_H)
axs.imshow(_strip, interpolation="lanczos"); axs.axis("off")
fig.text(0.02/FW, (STRIP_Y + STRIP_H - 0.12)/FH, "a", fontsize=13, fontweight="bold", ha="left", va="baseline")

# ---- colorbars
cbA = fig.colorbar(ia, cax=A(2.10, 0.22, 0.95, 0.075), orientation="horizontal")
cbA.set_label("Transcript log$_2$FC", fontsize=6.3, labelpad=2)
cbB = fig.colorbar(ib, cax=A(4.05, 0.22, 0.95, 0.075), orientation="horizontal")
cbB.set_label("Protein log$_2$FC", fontsize=6.3, labelpad=2)
for cb in (cbA, cbB):
    cb.ax.tick_params(labelsize=5.8, length=1.5, pad=1)
    cb.outline.set_linewidth(0.4)

for ext, kw in [("pdf", {}), ("png", {"dpi": 300}),
                ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
    fig.savefig(f"Fig2_hydrolase_timing.{ext}", **kw)
print("genes", len(E), "| left block", SPLIT, "| right block", 95 - SPLIT,
      "| not quantified in proteome", int(sum(np.all(np.isnan(P[i])) for i in range(95))))
