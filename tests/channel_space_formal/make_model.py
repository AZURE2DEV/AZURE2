"""Writes formal.azr: tests/doppler_low_energy/models/trans.azr (n + 238U, formal Reich-Moore, E_x near 4.8 MeV) with its
first level repeated as eight levels 2 eV apart, one J^pi group with two channels, and points between and on them (the
sample's Doppler broadening is kept: its nodes are the energies solved)."""
import re
import sys

src, work = sys.argv[1], sys.argv[2]
s = open(src).read()
rows = re.search(r"<levels>\n(.*?)</levels>", s, flags=re.S).group(1).split("\n")
first = [r.split() for r in rows[:2]]
e0 = float(first[0][2])
out = []
for k in range(8):
    for r in first:
        t = list(r)
        t[2] = "%.13f" % (e0 + 2.0e-6 * k)
        t[8] = str(k + 1)
        if float(t[11]) != 0.0:
            t[11] = "%.12g" % (float(t[11]) * (1.0 + 0.3 * k))
        out.append(" ".join(t))
s = re.sub(r"<levels>\n.*?</levels>", "<levels>\n" + "\n".join(out) + "\n</levels>", s, flags=re.S)
# lab energies (MeV): off the levels, 1e-3 eV from one, and on the grid in between
e = ["%.9e" % (6.674e-6 + 1.0e-6 * i * 0.37) for i in range(40)] + ["6.675e-06", "8.683e-06"]
s = re.sub(r"energies list .*? MeV lab", "energies list " + " ".join(e) + " MeV lab", s, flags=re.S)
open(work + "/formal.azr", "w").write(s)
