"""Digitise Fig. 11 of Indelicato et al., ApJ 845, 19 (2017) (the embedded raster, 1500 x 918 px) by pixel analysis:
markers = cores of black blobs, vertical error bars = grey/black pixel runs through each marker's column.
Calibration from the inward ticks: x = 0.0 at 337.5 px, 1127 px per MeV (ticks every 0.1 MeV, top frame);
y = 0.0 at 727.75 px, 363 px per unit (the 0.0 and 0.5 ticks of the left frame, labels 1.0, 1.5 agree)."""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as nd
im = np.asarray(Image.open(sys.argv[1]).convert('RGB')).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]
black = im.max(axis=2) < 100
line = (im.max(axis=2) < 175) & (R - G < 50)            # grey or black, not the red curves or band
red = (R - G > 40)                                       # the red curves and the pink band: a bar may run behind them
for m in (black, line):
    m[:, :316] = False; m[:, 1486:] = False; m[740:, :] = False; m[:40, :] = False
yy, xx = np.mgrid[-5:6, -5:6]
core = nd.binary_erosion(black, structure=(xx**2 + yy**2) <= 20)
lab, n = nd.label(core)
X0, SX, Y0, SY = 337.5, 1127.0, 727.75, 363.0
cents = sorted(nd.center_of_mass(core, lab, range(1, n + 1)), key=lambda c: c[1])
merged = []                                               # pieces of one marker split by a red line crossing it
for c in cents:
    if merged and abs(c[1] - merged[-1][-1][1]) < 15 and abs(c[0] - merged[-1][-1][0]) < 15:
        merged[-1].append(c)
    else:
        merged.append([c])
out = []
for grp in merged:
    cy, cx = np.mean([g[0] for g in grp]), np.mean([g[1] for g in grp])
    col = int(round(cx))
    strip = line[:, col - 2:col + 3].any(axis=1)
    behind = red[:, col - 2:col + 3].any(axis=1)
    def walk(step):
        y, gap, last = int(round(cy)), 0, int(round(cy))
        while 41 < y < 739:
            y += step
            if strip[y]:
                last, gap = y, 0
            elif not behind[y]:
                gap += 1
                if gap > 4:
                    break
        return last
    top, bot = walk(-1), walk(+1)
    out.append(((cx - X0) / SX, (Y0 - cy) / SY, (Y0 - top) / SY, (Y0 - bot) / SY))
for E, v, hi, lo in out:
    err = max(hi - v, v - lo)                             # the bars are symmetric; one end may be hidden
    print("%.4f %.4f %.4f %.4f %.4f" % (E, v, err, hi, lo))
