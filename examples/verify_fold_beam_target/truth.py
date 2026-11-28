"""Brute-force folds for examples/verify_fold_beam_target (no AZURE2 code in the integrals).

The bare cross section of 16O(p,g)17F(0.495) through a narrow 1/2- resonance (E_cm = 1.000 MeV, Gamma_p = 100 eV,
Gamma_gamma = 0.1 eV, plus E1 external capture) is read from the engine's extrapolation 'bare' (1 eV steps in the lab,
output/AZUREOut_aa=1_R=3.extrap of 'AZURE2 extrapolate'), and folded here by quadrature on its own nodes, with the
kernel weights evaluated in closed form at the nodes:

  beam_only   <sigma>(E0) = int G(E0 - E) sigma(E) dE / int G,  G Gaussian of sigma_b = 2 keV (lab), cut at 5 sigma_b
  layer_only  <sigma>(E0) = (1/D) int_{E0-D}^{E0} sigma(E) dE,   D = eps N = 1e-20 MeV cm2 x 1e18 cm-2 = 10 keV (lab)
  beam_layer  the layer average under the beam: kernel (1/D) [Phi((E0-E)/s_b) - Phi((E0-E-D)/s_b)], Phi clipped at
              +-5 sigma_b

(constant stopping: the depth integral is a uniform average over [E0 - D, E0]).  Writes data/<name>.dat for 31 beam
energies E0 = 1.055 ... 1.085 MeV (lab), error 1e-3 of the value.
"""
import os
import numpy as np
from scipy.special import erf

here = os.path.dirname(os.path.abspath(__file__))
m1, m2 = 1.007276, 15.99053
a = np.loadtxt(os.path.join(here, 'output', 'AZUREOut_aa=1_R=3.extrap'))
El, s = a[:, 0] * (m1 + m2) / m2, a[:, 3]
D, sb, CUT = 1e-20 * 1e18, 0.002, 5.0


def Phi(x):
    x = np.clip(x, -CUT, CUT)
    return 0.5 * (1 + erf(x / np.sqrt(2)))


def fold(kind, E0):
    if kind == 'layer_only':
        x = np.concatenate([[E0 - D], El[(El > E0 - D) & (El < E0)], [E0]])
        return np.trapezoid(np.interp(x, El, s), x) / D
    if kind == 'beam_only':
        w = np.where(np.abs(El - E0) <= CUT * sb, np.exp(-0.5 * ((El - E0) / sb) ** 2), 0.0)
    else:
        w = Phi((E0 - El) / sb) - Phi((E0 - El - D) / sb)
    return np.trapezoid(w * s, El) / np.trapezoid(w, El)


for kind in ('beam_only', 'layer_only', 'beam_layer'):
    with open(os.path.join(here, 'data', kind + '.dat'), 'w') as f:
        f.write('# %s: brute-force fold of the bare cross section (truth.py), b; error 1e-3 of the value\n' % kind)
        f.write('# E_lab(MeV) 0 sigma(b) error\n')
        for i in range(31):
            E0 = 1.055 + 0.001 * i
            v = fold(kind, E0)
            f.write('%.4f 0 %.10e %.4e\n' % (E0, v, v * 1e-3))
