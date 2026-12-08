# Hydrolase case study: analysis scripts

Reproduce the predicted-hydrolase case study of the BdelloBrowser manuscript (gene sets, summary statistics, Fig. 2)
from the data embedded in `../index.html`. Python 3.12, numpy 2.2, matplotlib 3.10; the figure uses the Times New Roman font.

Run from this folder:

1. `python3 analyze.py` - builds the 529 hydrolases, 251 lytic hydrolases and 95 predicted exported lytic hydrolases;
   writes `rows.json` and the per-gene table `hydrolases_BdelloBrowser.csv` (included here for reference).
2. `python3 summarize.py` - proteome phase calls and Fisher tests reported in the Results.
3. `python3 make_fig2.py` - Fig. 2 (`Fig2_hydrolase_timing.{pdf,png,tiff}`); panel a is `lifecycle_panel.png`.

`load.py` and `gsea_load.py` read the embedded constants (`DATA`, `KLEB_DE`, `KLEB_GSEA`, ...) from `../index.html`;
pass another path as the first argument to use a different copy. `string_partners.json` and `string_net.json` are the
STRING API responses (minimum combined score 0.4) used for the interaction analysis.
