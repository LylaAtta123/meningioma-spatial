"""Regions of predicted methylation class in MNG_Sample_17 (Supplementary Figure 15).

Maas et al. (2026) show spatial graph neural network (GNN) predictions of the three UCSC
methylation groups for this sample as images only (logit colour scale). This script
  1. reads each panel's logit at every Visium spot position (colour bar lookup),
  2. assigns each spot the class with the highest spatially smoothed logit,
  3. fits one ellipse per region (2 immune-enriched, 2 hypermitotic, 1 Merlin-intact).

Run from R/validation after 03_maas_manuscript_method.R.
Inputs : data/mng17_gnn_predictions.png  (panel B of the Maas et al. figure for sample 17)
         output/maas/mng17/mng17_spots.csv  (written by 03_maas_manuscript_method.R)
Outputs: output/maas/mng17/mng17_spots_gnn_class.csv, output/maas/mng17/mng17_gnn_region_outlines.csv
"""
import numpy as np, pandas as pd
from PIL import Image
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.cluster.vq import kmeans2

OUT = 'output/maas/mng17/'
im = np.asarray(Image.open('data/mng17_gnn_predictions.png').convert('RGB')).astype(float)
d = pd.read_csv(OUT + 'mng17_spots.csv')

# Spot -> pixel in the first panel. Panel frames are at x = 67-479, 577-989 and 1071-1483;
# the published image is mirrored in x relative to array_col.
px0 = 87.5 + (223 - d.x) * (467 - 87.5) / 223
py0 = 135 + (d.y - 9) * (481 - 135) / 118
# Colour bar -> logit (tick labels 5.0 at y = 266.5 ... -2.5 at y = 373.5).
lut_y = np.arange(235, 393)
LUT = im[lut_y, 500]
LUTL = 5 - (lut_y - 266.5) * 2.5 / 35.67

def read_panel(off):
    v = np.full(len(d), np.nan)
    for i, (x, y) in enumerate(zip(px0 + off, py0)):
        xi, yi = int(round(x)), int(round(y))
        c = im[yi - 1:yi + 2, xi - 1:xi + 2].reshape(-1, 3).mean(0)
        if (c.max() - c.min()) / max(c.max(), 1) < 0.2:   # grey: no prediction overlay
            continue
        v[i] = LUTL[np.argmin(((LUT - c) ** 2).sum(1))]
    return v

for k, off in [('IE', 0), ('MI', 510), ('HM', 1004)]:
    d[k] = read_panel(off)

# Spatial smoothing (radius 6 array units, hexagonal geometry) and class assignment.
P = np.c_[d.x * 1.0, d.y * np.sqrt(3)]
nbrs = cKDTree(P).query_ball_point(P, r=6)
V = d[['MI', 'IE', 'HM']].values
with np.errstate(all='ignore'):
    smv = np.array([np.nanmean(V[n], axis=0) for n in nbrs])
smv = np.where(np.isnan(smv), -9, smv)
d['maxs'] = smv.max(1)
d['cls_s'] = np.where(d.maxs > 0.5, np.array(['MI', 'IE', 'HM'])[smv.argmax(1)], 'none')
d.to_csv(OUT + 'mng17_spots_gnn_class.csv', index=False)

# Contiguous regions per class (hexagonal neighbours), then one ellipse per region.
nb = [(2, 0), (-2, 0), (1, 1), (-1, 1), (1, -1), (-1, -1)]
idx = {(x, y): i for i, (x, y) in enumerate(zip(d.x, d.y))}
X = -d.x.values * 1.0
Y = -d.y.values * np.sqrt(3)

def components(reg):
    rows, cols = [], []
    for i, (x, y) in enumerate(zip(d.x, d.y)):
        if not reg[i]:
            continue
        for a, b in nb:
            j = idx.get((x + a, y + b))
            if j is not None and reg[j]:
                rows.append(i); cols.append(j)
    _, lab = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(d), len(d))), directed=False)
    return lab

t = np.linspace(0, 2 * np.pi, 120)
out = []
def ellipse(pts, name, cls, k):
    mu = pts.mean(0); w, v = np.linalg.eigh(np.cov(pts.T))
    E = (v @ np.diag(np.sqrt(w) * k) @ np.c_[np.cos(t), np.sin(t)].T).T + mu
    out.append(pd.DataFrame({'comp': name, 'cls': cls, 'X': E[:, 0], 'Y': E[:, 1] / np.sqrt(3)}))

def big_regions(cls, thr, minsz=150):
    reg = (d.cls_s.values == cls) & (d.maxs.values >= thr)
    lab = components(reg)
    return reg, lab, [c for c in np.unique(lab[reg]) if (reg & (lab == c)).sum() >= minsz]

# Immune-enriched: strong-prediction regions split into two (upper left, middle).
reg, lab, keep = big_regions('IE', 3.0)
m = reg & np.isin(lab, keep); pts = np.c_[X[m], Y[m]]
_, lb = kmeans2(pts, 2, minit='++', seed=3)
for j in range(2):
    ellipse(pts[lb == j], f'IE_{j}', 'IE', 1.6)
# Hypermitotic: one ellipse per strong-prediction region (upper right band, lower left).
reg, lab, keep = big_regions('HM', 3.0)
for c in keep:
    mm = reg & (lab == c); ellipse(np.c_[X[mm], Y[mm]], f'HM{c}', 'HM', 1.6)
# Merlin-intact: predictions are weak (max logit ~2.5); one ellipse over its regions.
reg, lab, keep = big_regions('MI', 0.5)
mm = reg & np.isin(lab, keep); ellipse(np.c_[X[mm], Y[mm]], 'MI', 'MI', 1.8)

pd.concat(out).to_csv(OUT + 'mng17_gnn_region_outlines.csv', index=False)
