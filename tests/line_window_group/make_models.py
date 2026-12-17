"""Write the models of tests/line_window_group (run once; the .azr files are committed)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
CONFIG = """<config>
true #Perform A-Matrix Calculation
output/ #Full Path to Output Directory
checks/ #Full Path to Checks Directory
none #Compond Nucleus Check
none #Boundary Condition Check
none #Data Check
none #Lo-Matrix and Penetrability Check
none #Legendre Polynomial Check
none #Coulomb Amplitudes Check
none #Reaction Pathway Check
none #Angular Distributions Check
format=3
</config>
"""
DT = "1 1 0.5 1 0 2.014101777844 3.01604928132 1 1 16.8543 16.8543 0 0 0.0 0 5.0 0 0 0"
NA = "0.5 1 0 1 0 1.0086649159 4.00260325413 0 2 16.8543 -0.735 0 0 0.0 0 3.0 0 0 0"
def gam(jf, ef):  # photon pair into 5He[ef] of spin jf, parity -
    return f"1 1 {jf} -1 {ef} 0 5.0120572 0 2 16.8543 0 0 0 0.0 10 0 0 0 0"
E_IN, E_F, E_BG = 16.9355, 1.27, 26.8543

def model(name, group, bg, feed, window="3000 keV", extra_pair_ex=None, fit=False):
    L = []
    # the 3/2+ resonance: d+t s wave (channel spin 3/2), n+4He d wave, E1 into 5He 1/2- (pair 3) and, fed, into the
    # final group's background pole (pair 4)
    L.append(f"1.5 1 {E_IN} 1 1 1 3 0 1 1 1 84837.1 {DT}")
    L.append(f"1.5 1 {E_IN} 1 1 2 1 4 1 1 1 87230.4 {NA}")
    L.append(f"1.5 1 {E_IN} 1 1 3 1 2 1 1 1 1.0 {gam(0.5, E_F)}")
    if feed is not None:
        ex = E_BG if extra_pair_ex is None else extra_pair_ex
        L.append(f"1.5 1 {E_IN} 1 1 4 1 2 1 1 1 {feed} {gam(0.5, ex)}")
    L.append("")
    # the final 1/2- group: the level (n+4He p wave) and its background pole
    L.append(f"0.5 -1 {E_F} 1 1 2 1 2 2 1 1 1500000 {NA}")
    L.append("")
    if bg:
        L.append(f"0.5 -1 {E_BG} 1 1 2 1 2 3 1 1 -40000000 {NA}")
        L.append("")
    shape = "    line_shape     group\n" if group else ""
    ext = f"""<extrapolations>
# <segmentsTest> line 1
extrapolation x1
    reaction       3H(d,g)5He[{E_F}]
    quantity       sigma
    unit           b
    line_window    {window}
{shape}    energies       list 0.05 0.1 0.3 0.6 MeV lab
</extrapolations>
"""
    data = ""
    if fit:  # every width of the capture free (fix flag 0), one data set over the window (check.sh writes its file)
        L = [" ".join(f if i != 10 else "0" for i, f in enumerate(x.split())) if x and x.split()[9] == "1" else x for x in L]
        data = f"""# <segmentsData> line 1
dataset s
    reaction       3H(d,g)5He[{E_F}]
    quantity       sigma
    unit           b
    line_window    {window}
{shape}    file           data/feed_fit.dat
    columns        E_lab[MeV] _ value error
    norm           1 fixed
"""
        ext = "<extrapolations>\n</extrapolations>\n"
    text = CONFIG + "<levels>\n" + "\n".join(L) + "\n</levels>\n<data>\n" + data + "</data>\n" + ext + "<targets>\n</targets>\n"
    open(os.path.join(HERE, "models", name + ".azr"), "w").write(text)

model("one_level", False, False, None)           # the one-level line shape (line_window alone)
model("one_group", True, False, None)            # line_shape group with one level in the group: = one_level
model("bg_level", False, True, None)             # background pole present, one-level shape (it ignores the pole)
model("bg_group", True, True, None)              # the group's matrix, the level alone fed (kappa = 0)
model("bg_feed_p", True, True, 3.0)              # and the pole fed through pair 4
model("bg_feed_m", True, True, -3.0)
model("feed_fit", True, True, 3.0, fit=True)    # a fit over the group line shape (the gradient)
model("bad_pair", True, True, 3.0, extra_pair_ex=20.0)  # pair 4 names no level of the group: refused
