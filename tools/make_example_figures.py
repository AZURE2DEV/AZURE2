#!/usr/bin/env python3
"""The figures of the example gallery (docs/source/examples/gallery.rst), from the examples' own runs.

Each example of examples/ named below is copied to a scratch directory, run with the engine (calculate, extrapolate
or rate, as the example needs), and its outputs are drawn against the example's independent truth (its data files)
in the PRC style of tools/prcstyle.py.  The PNGs go to docs/source/examples/gallery/ and are committed, so the
documentation builds without the engine.

    python3 tools/make_example_figures.py --binary build/src/AZURE2 [name ...]

Needs numpy and matplotlib.  OMP_NUM_THREADS is taken from the environment (2 when unset).
"""
import argparse
import atexit
import glob
import math
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUT = os.path.join(ROOT, "docs", "source", "examples", "gallery")
sys.path.insert(0, HERE)
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import prcstyle as ps  # noqa: E402

DPI = 150
M_P, M_16O = 1.007276, 15.99053  # u, as in the 16O(p,g) examples


def run(binary, name, command, *flags, extra=None):
    """A scratch copy of examples/<name> (plus files `extra` writes), run with `command`; returns its directory."""
    src = os.path.join(ROOT, "examples", name)
    work = tempfile.mkdtemp(prefix="gallery_%s_" % name)
    atexit.register(shutil.rmtree, work, True)
    for item in os.listdir(src):
        if item in ("output", "checks"):
            continue
        s = os.path.join(src, item)
        (shutil.copytree if os.path.isdir(s) else shutil.copy)(s, os.path.join(work, item))
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    if extra:
        extra(work)
    env = dict(os.environ)
    env.setdefault("OMP_NUM_THREADS", "2")
    cmd = [binary, command, "--no-gui", *flags, name + ".azr"]
    r = subprocess.run(cmd, cwd=work, env=env, stdin=subprocess.DEVNULL, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("%s: %s failed:\n%s" % (name, " ".join(cmd), r.stdout[-2000:] + r.stderr[-2000:]))
    return work


def blocks(path):
    """The segments of an AZUREOut file: a list of arrays, split at blank lines."""
    out, cur = [], []
    for line in open(path):
        if not line.strip():
            if cur:
                out.append(np.array(cur))
            cur = []
            continue
        if line.lstrip().startswith("#"):
            continue
        cur.append([float(x) for x in line.split()])
    if cur:
        out.append(np.array(cur))
    return out


def data_blocks(work):
    """Every data block of every AZUREOut_*.out of a run, in file then segment order (columns: E_cm, E_x, angle,
    model, ..., data (6), error (7))."""
    res = []
    for f in sorted(glob.glob(os.path.join(work, "output", "AZUREOut_*.out"))):
        res += blocks(f)
    return res


def ratio_panel(ax, blks, xcol=0, xlabel="", scale=None, labels=None):
    """(model - truth)/error per point, the agreement in units of the data error, for every block."""
    marks = ["o", "s", "^", "v", "D", "<", ">"]
    allv = np.concatenate([(b[:, 3] - b[:, 5]) / b[:, 6] for b in blks])
    s = scale or 10.0 ** math.floor(math.log10(max(np.max(np.abs(allv)), 1e-300)))
    for i, b in enumerate(blks):
        ax.plot(b[:, xcol], (b[:, 3] - b[:, 5]) / b[:, 6] / s, marks[i % len(marks)], ms=2.5, mfc="none", mew=0.6,
                color=ps.C["data"], label=None if labels is None else labels[i])
    ax.axhline(0, color=ps.C["bkg"], lw=0.6, ls=":")
    exp = int(round(math.log10(s)))
    ax.set_ylabel(r"$\Delta/\sigma_{\rm d}$ ($10^{%d}$)" % exp)
    ax.set_xlabel(xlabel)
    ps.minor(ax)


def two_panels(height=3.6):
    fig, (a, b) = plt.subplots(2, 1, figsize=(ps.COL_1, height), sharex=True, gridspec_kw=dict(height_ratios=[2.4, 1]))
    fig.subplots_adjust(hspace=0.06)
    return fig, a, b


def truth_and_model(ax, x, truth, model, label_truth="independent", label_model="AZURE2", color=None, line="-",
                    marker="o"):
    ax.plot(x, truth, marker, ms=2.8, color=ps.C["data"], mfc="none", mew=0.7, label=label_truth, zorder=3)
    ax.plot(x, model, line, color=color or ps.C["gs"], lw=1.0, label=label_model, zorder=2)


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name + ".png")
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    print("wrote", os.path.relpath(path, ROOT), "%.0f kB" % (os.path.getsize(path) / 1024))


def read_data(path, cols=(0, 2)):
    a = np.loadtxt(path, comments="#")
    return a[:, cols[0]], a[:, cols[1]]


# ------------------------------------------------------------------ the examples


def fig_verify_alpha12c_brune(binary):
    w = run(binary, "verify_alpha12c_brune", "calculate")
    b = data_blocks(w)  # aa=1 R=1: el_60, el_90, el_150; aa=1 R=2: a0a1; aa=2 R=1: a1a0
    el, a01, a10 = b[0:3], b[3], b[4]
    fig, a, r = two_panels(3.8)
    truth_and_model(a, a01[:, 0], a01[:, 5], a01[:, 3], label_truth=r"$\sigma(\alpha,\alpha_1)$ mpmath",
                    label_model="AZURE2")
    a.plot(a10[:, 0] + 7.65407, a10[:, 5], "s", ms=2.8, mfc="none", mew=0.7, color=ps.C["data"],
           label=r"$\sigma(\alpha_1,\alpha)$ mpmath")
    a.plot(a10[:, 0] + 7.65407, a10[:, 3], "--", color=ps.C["sum"], lw=1.0, label=r"inverse, AZURE2")
    a.plot(el[1][:, 0], el[1][:, 5], "^", ms=2.8, mfc="none", mew=0.7, color=ps.C["data"],
           label=r"$d\sigma/d\Omega$ 90$^\circ$ (b/sr)")
    a.plot(el[1][:, 0], el[1][:, 3], "-.", color=ps.C["casc"], lw=1.0, label="elastic, AZURE2")
    a.set_yscale("log")
    a.set_ylabel(r"$\sigma$ (b), $d\sigma/d\Omega$ (b/sr)")
    ps.legend_above(a, ncol=2)
    ratio_panel(r, el + [a01, np.column_stack([a10[:, 0] + 7.65407, a10[:, 1:]])],
                xlabel=r"$E$ (MeV, c.m., $\alpha+^{12}$C)")
    save(fig, "verify_alpha12c_brune")


def spin_figure(binary, name, xs_angles, ay_angles):
    w = run(binary, name, "calculate")
    b = data_blocks(w)
    nx = len(xs_angles)
    xs, ay = b[:nx], b[nx:] if name == "verify_pp_identical" else None
    if name == "verify_p3he_spin":  # data sets alternate xs, ay
        xs, ay = b[0::2], b[1::2]
    fig, (a1, a2, r) = plt.subplots(3, 1, figsize=(ps.COL_1, 4.6), sharex=True,
                                    gridspec_kw=dict(height_ratios=[1.6, 1.6, 1]))
    fig.subplots_adjust(hspace=0.06)
    styles = ["-", "--", "-."]
    for i, (blk, th) in enumerate(zip(xs, xs_angles)):
        a1.plot(blk[:, 0], blk[:, 5], "o", ms=2.6, mfc="none", mew=0.7, color=ps.C["data"],
                label="m-scheme" if i == 0 else None)
        a1.plot(blk[:, 0], blk[:, 3], styles[i], color=ps.C["gs"], lw=1.0, label=r"AZURE2 %d$^\circ$" % th)
    a1.set_yscale("log")
    a1.set_ylabel(r"$d\sigma/d\Omega$ (b/sr)")
    ps.legend_above(a1, ncol=2)
    for i, (blk, th) in enumerate(zip(ay, ay_angles)):
        a2.plot(blk[:, 0], blk[:, 5], "s", ms=2.6, mfc="none", mew=0.7, color=ps.C["data"])
        a2.plot(blk[:, 0], blk[:, 3], styles[i], color=ps.C["sum"], lw=1.0, label=r"$A_y$ %d$^\circ$" % th)
    lo, hi = a2.get_ylim()
    a2.set_ylim(lo, hi + 0.45 * (hi - lo))
    a2.legend(loc="upper left", fontsize=7, ncol=len(ay_angles))
    a2.set_ylabel(r"$A_y$")
    ps.minor(a2)
    ratio_panel(r, list(xs) + list(ay), xlabel=r"$E$ (MeV, c.m.)")
    save(fig, name)


def fig_verify_ec_e1_p16o(binary):
    w = run(binary, "verify_ec_e1_p16o", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=3.extrap"))[0]
    w2 = run(binary, "verify_ec_e1_p16o", "calculate")
    d = data_blocks(w2)[0]
    fig, a, r = two_panels(3.4)
    a.plot(c[:, 0], c[:, 4] * 1000, "-", color=ps.C["gs"], lw=1.0, label="AZURE2")
    # S of the truth at its energies: S = E sigma exp(2 pi eta), with the engine's eta
    mu = M_P * M_16O / (M_P + M_16O) * 931.49410242
    eta = 8 / 137.035999084 * np.sqrt(mu / (2 * d[:, 0]))
    a.plot(d[:, 0], d[:, 5] * d[:, 0] * np.exp(2 * np.pi * eta) * 1000, "o", ms=3, mfc="none", mew=0.7,
           color=ps.C["data"], label="golden rule")
    a.set_ylabel(r"$S(E)$ (keV b)")
    ps.minor(a)
    ps.legend_above(a, ncol=2)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m.)")
    save(fig, "verify_ec_e1_p16o")


def fig_verify_thm_hoes(binary):
    w = run(binary, "verify_thm_hoes", "calculate")
    d = data_blocks(w)[0]
    fig, a, r = two_panels(3.4)
    truth_and_model(a, d[:, 0], d[:, 5], d[:, 3], label_truth="HOES formula (scaled)", label_model="AZURE2")
    a.set_ylabel(r"$\sigma_{\rm HOES}$ (arb. units)")
    ps.minor(a)
    ps.legend_above(a, ncol=2)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m., p+$^{18}$O)")
    save(fig, "verify_thm_hoes")


def fig_verify_fold_beam_target(binary):
    w = run(binary, "verify_fold_beam_target", "extrapolate")
    bare = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=3.extrap"))[0]
    w2 = run(binary, "verify_fold_beam_target", "calculate")
    d = data_blocks(w2)
    f = (M_P + M_16O) / M_16O
    fig, a, r = two_panels(3.6)
    a.plot(bare[:, 0] * f, bare[:, 3], "-", color=ps.C["other"], lw=0.8, label="bare")
    names = ["beam", "layer", "beam + layer"]
    styles = ["-", "--", "-."]
    colors = [ps.C["gs"], ps.C["sum"], ps.C["casc"]]
    for i, blk in enumerate(d):
        a.plot(blk[:, 0] * f, blk[:, 5], "o", ms=2.4, mfc="none", mew=0.6, color=ps.C["data"],
               label="quadrature" if i == 0 else None)
        a.plot(blk[:, 0] * f, blk[:, 3], styles[i], color=colors[i], lw=1.0, label=names[i])
    a.set_yscale("log")
    a.set_xlim(1.054, 1.086)
    a.set_ylim(5e-7, 3e-4)
    a.set_ylabel(r"$\langle\sigma\rangle$ (b)")
    ps.legend_above(a, ncol=3)
    ratio_panel(r, [np.column_stack([b[:, 0] * f, b[:, 1:]]) for b in d], xlabel=r"$E_0$ (MeV, lab)")
    save(fig, "verify_fold_beam_target")


def fig_verify_rate_narrow(binary):
    def temps(work):
        with open(os.path.join(work, "t.dat"), "w") as fh:
            fh.write("".join("%g\n" % t for t in np.geomspace(1.0, 8.0, 15)))
    w = run(binary, "verify_rate_narrow", "rate", "--rate-entrance=1", "--rate-exit=3", "--temperature-file=t.dat",
            extra=temps)
    t = np.loadtxt(os.path.join(w, "output", "reactionrates.out"), skiprows=1)
    T9, R = t[:, 0], t[:, 1]
    NA, hbarc, c, k = 6.02214076e23, 197.3269804, 2.99792458e23, 8.617333262e-11
    mu = M_P * M_16O / (M_P + M_16O) * 931.49410242
    kT = k * T9 * 1e9
    nr = NA * (2 * np.pi * hbarc ** 2 / (mu * kT)) ** 1.5 * 0.1e-6 * np.exp(-1.0 / kT) / (hbarc / c) * 1e-39
    fig, a, r = two_panels(3.4)
    a.plot(T9, nr, "-", color=ps.C["data"], lw=1.0, label="narrow-resonance formula")
    a.plot(T9, R, "o", ms=3, mfc="none", mew=0.7, color=ps.C["gs"], label="AZURE2 rate")
    a.set_yscale("log")
    a.set_ylabel(r"$N_A\langle\sigma v\rangle$ (cm$^3$ mol$^{-1}$ s$^{-1}$)")
    ps.legend_above(a, ncol=2)
    r.plot(T9, (R / nr - 1) * 1e4, "o", ms=3, mfc="none", mew=0.7, color=ps.C["data"])
    r.axhline(0, color=ps.C["bkg"], lw=0.6, ls=":")
    r.set_ylabel(r"ratio $-1$ ($10^{-4}$)")
    r.set_xlabel(r"$T_9$")
    ps.minor(r)
    save(fig, "verify_rate_narrow")


def fig_rmatrix_single_level(binary):
    w = run(binary, "rmatrix_single_level", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=2.extrap"))[0]
    w2 = run(binary, "rmatrix_single_level", "calculate")
    d = data_blocks(w2)[0]
    e, bw = read_data(os.path.join(ROOT, "examples", "rmatrix_single_level", "data", "bw_constant.dat"))
    fig, a, r = two_panels(3.6)
    a.plot(c[:, 0], c[:, 3], "-", color=ps.C["gs"], lw=1.0, label="R-matrix (AZURE2)")
    a.plot(d[:, 0], d[:, 5], "o", ms=2.8, mfc="none", mew=0.7, color=ps.C["data"], label=r"BW, $\Gamma(E)$, $\Delta(E)$")
    a.plot(e, bw, "--", color=ps.C["alt"], lw=1.0, label="BW, constant widths")
    a.set_yscale("log")
    a.set_ylim(1e-9, 0.1)
    a.set_ylabel(r"$\sigma(\alpha,\alpha_1)$ (b)")
    ps.legend_above(a, ncol=2)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m., $\alpha+^{12}$C)")
    save(fig, "rmatrix_single_level")


def fig_rmatrix_interference_sign(binary):
    w = run(binary, "rmatrix_interference_sign", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=2.extrap"))[0]
    w2 = run(binary, "rmatrix_interference_sign", "calculate")
    d = data_blocks(w2)[0]
    e, other = read_data(os.path.join(ROOT, "examples", "rmatrix_interference_sign", "data", "a0a1_other.dat"))
    fig, a, r = two_panels(3.6)
    a.plot(c[:, 0], c[:, 3], "-", color=ps.C["gs"], lw=1.0, label="same sign (AZURE2)")
    a.plot(d[:, 0], d[:, 5], "o", ms=2.8, mfc="none", mew=0.7, color=ps.C["data"], label="same sign (mpmath)")
    a.plot(e, other, "--", color=ps.C["sum"], lw=1.0, label="opposite sign (mpmath)")
    a.set_yscale("log")
    a.set_ylim(1e-6, 0.2)
    a.set_ylabel(r"$\sigma(\alpha,\alpha_1)$ (b)")
    ps.legend_above(a, ncol=2)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m., $\alpha+^{12}$C)")
    save(fig, "rmatrix_interference_sign")


def fig_rmatrix_coulomb_hard_sphere(binary):
    w = run(binary, "rmatrix_coulomb_hard_sphere", "calculate")
    d = data_blocks(w)
    mu = 1.00782 * 12.0 / 13.00782 * 931.49410242
    fig, a, r = two_panels(3.6)
    styles = ["-", "--", "-."]
    for i, blk in enumerate(d):
        e = blk[0, 0]
        th = np.radians(blk[:, 2])
        ruth = (6 / 137.035999084 * 197.3269804 / (4 * e)) ** 2 / np.sin(th / 2) ** 4 / 100  # b/sr
        a.plot(blk[:, 2], blk[:, 5] / ruth, "o", ms=2.6, mfc="none", mew=0.7, color=ps.C["data"],
               label="partial-wave sum" if i == 0 else None)
        a.plot(blk[:, 2], blk[:, 3] / ruth, styles[i], color=ps.C["gs"], lw=1.0,
               label=r"AZURE2, $E_{\rm lab}$ = %d MeV" % (i + 1))
    del mu
    a.axhline(1, color=ps.C["bkg"], lw=0.6, ls=":")
    a.set_ylabel(r"$\sigma/\sigma_{\rm Ruth}$")
    ps.minor(a)
    ps.legend_above(a, ncol=2)
    ratio_panel(r, d, xcol=2, xlabel=r"$\theta$ (deg, c.m.)")
    save(fig, "rmatrix_coulomb_hard_sphere")


def fig_rmatrix_thick_target_step(binary):
    w = run(binary, "rmatrix_thick_target_step", "calculate")
    d = data_blocks(w)[0]
    f = (M_P + M_16O) / M_16O
    head = open(os.path.join(ROOT, "examples", "rmatrix_thick_target_step", "data", "yield.dat")).readline()
    ymax = float(head.split("=")[-1])
    x = (d[:, 0] * f - 1.0 * f) * 1e6  # eV above the resonance, lab
    fig, a, r = two_panels(3.4)
    a.axhline(ymax * 1e11, color=ps.C["bkg"], lw=0.8, ls="--", label=r"$Y_{\max}=\frac{\lambda^2}{2}\frac{\omega\gamma}{\epsilon}\frac{M+m}{M}$")
    a.plot(x, d[:, 5] * 1e11, "o", ms=3, mfc="none", mew=0.7, color=ps.C["data"], label="one-level formula")
    a.plot(x, d[:, 3] * 1e11, "-", color=ps.C["gs"], lw=1.0, label="AZURE2")
    a.set_xscale("symlog", linthresh=100)
    a.set_ylabel(r"yield ($10^{-11}$ per proton)")
    ps.legend_above(a, ncol=2)
    ratio_panel(r, [np.column_stack([x, d[:, 1:]])], xlabel=r"$E_0 - E_R$ (eV, lab)")
    r.set_xscale("symlog", linthresh=100)
    save(fig, "rmatrix_thick_target_step")


def fig_thm_f19pa0_indelicato2017(binary):
    w = run(binary, "thm_f19pa0_indelicato2017", "extrapolate")
    hoes, sf = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=2.extrap"))
    fig, (a, b) = plt.subplots(2, 1, figsize=(ps.COL_1, 3.8), sharex=True)
    fig.subplots_adjust(hspace=0.06)
    a.plot(hoes[:, 0], hoes[:, 3] / hoes[:, 3].max(), "-", color=ps.C["gs"], lw=1.0)
    a.set_ylabel(r"$\sigma_{\rm HOES}$ (arb. units)")
    ps.label(a, "(a) THM, Table 2 levels", loc="upper left")
    ps.minor(a)
    b.plot(sf[:, 0], sf[:, 4], "-", color=ps.C["sum"], lw=1.0)
    b.set_yscale("log")
    b.set_ylabel(r"$S(E)$ (MeV b)")
    b.set_xlabel(r"$E$ (MeV, c.m., p+$^{19}$F)")
    ps.label(b, "(b) on-shell S factor", loc="upper left")
    for ex in (12.957, 13.048, 13.095, 13.226, 13.529, 13.586, 13.642):
        a.axvline(ex - 12.8435, color=ps.C["bkg"], lw=0.5, ls=":")
    save(fig, "thm_f19pa0_indelicato2017")


FIGURES = {
    "verify_alpha12c_brune": fig_verify_alpha12c_brune,
    "verify_pp_identical": lambda b: spin_figure(b, "verify_pp_identical", [40, 90, 140], [60, 120]),
    "verify_p3he_spin": lambda b: spin_figure(b, "verify_p3he_spin", [30, 90, 150], [30, 90, 150]),
    "verify_ec_e1_p16o": fig_verify_ec_e1_p16o,
    "verify_thm_hoes": fig_verify_thm_hoes,
    "verify_fold_beam_target": fig_verify_fold_beam_target,
    "verify_rate_narrow": fig_verify_rate_narrow,
    "rmatrix_single_level": fig_rmatrix_single_level,
    "rmatrix_interference_sign": fig_rmatrix_interference_sign,
    "rmatrix_coulomb_hard_sphere": fig_rmatrix_coulomb_hard_sphere,
    "rmatrix_thick_target_step": fig_rmatrix_thick_target_step,
    "thm_f19pa0_indelicato2017": fig_thm_f19pa0_indelicato2017,
}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--binary", required=True)
    p.add_argument("names", nargs="*")
    a = p.parse_args()
    ps.apply()
    binary = os.path.abspath(a.binary)
    for name in a.names or FIGURES:
        FIGURES[name](binary)


if __name__ == "__main__":
    main()
