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
    big = float(np.max(np.abs(allv)))
    s = scale or (10.0 ** math.floor(math.log10(big)) if big > 0 else 1.0)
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
    save(fig, "thm_f19pa0_indelicato2017_curves")


def fig_rmatrix_formal_vs_brune(binary):
    w = run(binary, "rmatrix_formal_vs_brune", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=2.extrap"))[0]
    w2 = run(binary, "rmatrix_formal_vs_brune", "calculate")
    d = data_blocks(w2)[0]
    fig, a, r = two_panels(3.4)
    a.plot(c[:, 0], c[:, 3], "-", color=ps.C["gs"], lw=1.0, label="formal parameters (AZURE2)")
    a.plot(d[:, 0], d[:, 5], "o", ms=2.8, mfc="none", mew=0.7, color=ps.C["data"], label="observed parameters (mpmath)")
    a.set_yscale("log")
    a.set_ylim(1e-6, 0.2)
    a.set_ylabel(r"$\sigma(\alpha,\alpha_1)$ (b)")
    ps.legend_above(a, ncol=1)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m., $\alpha+^{12}$C)")
    save(fig, "rmatrix_formal_vs_brune")


def fig_rmatrix_gamow_window(binary):
    w = run(binary, "rmatrix_gamow_window", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=3.extrap"))[0]
    w2 = run(binary, "rmatrix_gamow_window", "calculate")
    d = data_blocks(w2)[0]
    E = c[:, 0]
    mu = M_P * M_16O / (M_P + M_16O) * 931.49410242
    eta = 8 / 137.035999084 * np.sqrt(mu / (2 * E))
    fig, (a, b, r) = plt.subplots(3, 1, figsize=(ps.COL_1, 4.4), sharex=True, gridspec_kw=dict(height_ratios=[1.4, 1.4, 0.8]))
    fig.subplots_adjust(hspace=0.06)
    a.plot(E, c[:, 3], "-", color=ps.C["sum"], lw=1.0, label=r"$\sigma$")
    a.set_yscale("log")
    a.set_ylabel(r"$\sigma$ (b)")
    ax2 = a.twinx()
    for T9, ls_ in ((0.5, "--"), (2.0, "-.")):
        kT = 8.617333262e-11 * T9 * 1e9
        g = np.exp(-E / kT - 2 * np.pi * eta)
        ax2.plot(E, g / g.max(), ls_, color=ps.C["alt"], lw=0.9, label=r"Gamow window $T_9$=%g" % T9)
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel(r"$e^{-E/kT-2\pi\eta}$ (norm.)", fontsize=8)
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=7)
    b.plot(E, c[:, 4] * 1000, "-", color=ps.C["gs"], lw=1.0, label="AZURE2")
    b.plot(d[:, 0], d[:, 7] * 1000, "o", ms=3, mfc="none", mew=0.7, color=ps.C["data"], label=r"$E\sigma e^{2\pi\eta}$, golden rule")
    b.set_ylabel(r"$S(E)$ (keV b)")
    b.legend(fontsize=7, loc="upper right")
    ps.minor(b)
    ratio_panel(r, [d], xlabel=r"$E$ (MeV, c.m.)")
    r.set_xlim(0.05, 3.05)
    a.set_ylim(1e-14, 1e-4)
    save(fig, "rmatrix_gamow_window")


def fig_rmatrix_scattering_length(binary):
    w = run(binary, "rmatrix_scattering_length", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=1.extrap"))[0]
    w2 = run(binary, "rmatrix_scattering_length", "calculate")
    d = data_blocks(w2)[0]
    e, ere = read_data(os.path.join(ROOT, "examples", "rmatrix_scattering_length", "data", "ere.dat"))
    a0 = [l.split()[4] for l in open(os.path.join(w2, "output", "scatteringLengths.out")) if l.split()[:2] == ["1", "n+n"]]
    fig, a, r = two_panels(3.4)
    a.plot(c[:, 0] * 2, c[:, 3], "-", color=ps.C["gs"], lw=1.0, label="R-matrix level (AZURE2)")
    a.plot(d[:, 0] * 2, d[:, 5], "o", ms=2.6, mfc="none", mew=0.7, color=ps.C["data"], label="R-matrix level (mpmath)")
    a.plot(e, ere, "--", color=ps.C["sum"], lw=1.0, label=r"$-1/a_0 + r_0k^2/2$")
    a.set_ylabel(r"$\delta(^1S_0)$ (deg)")
    ps.minor(a)
    ps.legend_above(a, ncol=2)
    ps.label(a, r"$a_0$ = %.4f fm (AZURE2)" % float(a0[0]), loc="lower right")
    ratio_panel(r, [np.column_stack([d[:, 0] * 2, d[:, 1:]])], xlabel=r"$E_{\rm lab}$ (MeV)")
    save(fig, "rmatrix_scattering_length")


def fig_x_errors_synthetic(binary):
    on = data_blocks(run(binary, "x_errors_synthetic", "calculate"))[0]
    src = os.path.join(ROOT, "examples", "x_errors_synthetic")
    work = tempfile.mkdtemp(prefix="gallery_xoff_")
    atexit.register(shutil.rmtree, work, True)
    shutil.copy(os.path.join(src, "x_errors_off.azr"), work)
    shutil.copytree(os.path.join(src, "data"), os.path.join(work, "data"))
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    subprocess.run([binary, "calculate", "--no-gui", "x_errors_off.azr"], cwd=work, stdin=subprocess.DEVNULL,
                   capture_output=True, env=dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "2")))
    off = data_blocks(work)[0]
    E, model, y, dy, sE, eff = on[:, 0], on[:, 3], on[:, 5], on[:, 6], on[:, 9], on[:, 11]
    fig, (a, b, c) = plt.subplots(3, 1, figsize=(ps.COL_1, 4.4), sharex=True, gridspec_kw=dict(height_ratios=[2.4, 1, 1]))
    fig.subplots_adjust(hspace=0.06)
    a.errorbar(E * 1e3, y * 1e6, yerr=eff * 1e6, fmt="none", ecolor=ps.C["other"], elinewidth=2.2, zorder=1,
               label=r"effective error $\sqrt{\sigma_y^2+V_x}$")
    a.errorbar(E * 1e3, y * 1e6, yerr=dy * 1e6, xerr=sE * 1e3, fmt="o", ms=2.5, mfc="none", mew=0.6,
               color=ps.C["data"], elinewidth=0.6, zorder=3, label=r"data, $\sigma_y$ and $\sigma_E$")
    a.plot(E * 1e3, model * 1e6, "-", color=ps.C["gs"], lw=1.0, zorder=2, label="model")
    a.set_ylabel(r"$\sigma$ ($\mu$b)")
    ps.minor(a)
    ps.legend_above(a, ncol=2)
    b.plot(off[:, 0] * 1e3, (off[:, 3] - off[:, 5]) / off[:, 6], "o", ms=2.3, mfc="none", mew=0.6, color=ps.C["data"])
    c.plot(E * 1e3, (model - y) / eff, "o", ms=2.3, mfc="none", mew=0.6, color=ps.C["data"])
    for ax, t in ((b, "x errors off"), (c, "x errors on")):
        ax.axhline(0, color=ps.C["bkg"], lw=0.6, ls=":")
        ax.set_ylabel("pull", fontsize=8)
        ax.set_ylim(-6, 6)
        ps.label(ax, t, loc="upper right")
        ps.minor(ax)
    c.set_xlabel(r"$E$ (keV, c.m.)")
    fig.align_ylabels([a, b, c])
    save(fig, "x_errors_synthetic")


def fig_classic_12c_pg_azuma2010(binary):
    w = run(binary, "classic_12c_pg_azuma2010", "extrapolate")
    c = blocks(os.path.join(w, "output", "AZUREOut_aa=1_R=2.extrap"))[0]

    def no_anc(work):  # the ground state's ANC set to 0: no subthreshold contribution, no external capture
        p_ = os.path.join(work, "classic_12c_pg_azuma2010.azr")
        txt = open(p_).read().replace("0.5 -1 0.0 1 1 1 1 2 1 1 1 1.87 ", "0.5 -1 0.0 1 1 1 1 2 1 1 1 0 ")
        open(p_, "w").write(txt)
    c0 = blocks(os.path.join(run(binary, "classic_12c_pg_azuma2010", "extrapolate", extra=no_anc), "output",
                             "AZUREOut_aa=1_R=2.extrap"))[0]
    fig, a = plt.subplots(figsize=(ps.COL_1, 2.8))
    a.plot(c[:, 0] * 1e3, c[:, 4] * 1e3, "-", color=ps.C["gs"], lw=1.1, label="Table I (AZURE2)")
    a.plot(c0[:, 0] * 1e3, c0[:, 4] * 1e3, "--", color=ps.C["sum"], lw=1.0, label="ground-state ANC = 0")
    a.errorbar([25], [1.61], [0.29], fmt="s", ms=4, mfc="none", color=ps.C["data"], label="Azuma et al. 2010, S(25 keV)")
    a.set_yscale("log")
    a.set_ylim(0.3, 200)
    a.set_xlabel(r"$E$ (keV, c.m.)")
    a.set_ylabel(r"$S(E)$ (keV b)")
    ps.legend_above(a, ncol=2)
    save(fig, "classic_12c_pg_azuma2010")


def fig_rmatrix_wigner_limit(binary):
    w = run(binary, "rmatrix_wigner_limit", "extrapolate")
    mu = 4.00260325413 * 12 / 16.00260325413 * 931.49410242
    gw = 3 * 197.3269804 ** 2 / (2 * mu * 25)
    labels, th = [], []
    e = None
    for line in open(os.path.join(w, "output", "parameters.out")):
        t = line.split()
        if "E_level" in line:
            e = "%s\n%.1f" % (t[2], float(t[5]))
        elif t[:1] == ["R"]:
            g = float(t[t.index("g_int") + 2])
            labels.append("%s\n%s" % (e.replace("1.0-", "1$^-$").replace("2.0+", "2$^+$").replace("3.0-", "3$^-$")
                                       .replace("0.0+", "0$^+$"), r"$\alpha_0$" if t[2] == "1" else r"$\alpha_1$"))
            th.append(g * g / gw)
    fig, a = plt.subplots(figsize=(ps.COL_1, 2.6))
    x = np.arange(len(th))
    colors = [ps.C["gs"] if v > 1 else ps.C["sum"] for v in th]
    a.bar(x, th, color=colors, width=0.6)
    a.axhline(1, color=ps.C["data"], lw=0.8, ls="--")
    a.text(len(th) - 0.5, 1.05, "Wigner limit", ha="right", va="bottom", fontsize=7)
    a.set_xticks(x)
    a.set_xticklabels(labels, fontsize=6.5)
    a.set_yscale("log")
    a.set_ylabel(r"$\theta^2=\gamma^2/\gamma_W^2$")
    a.tick_params(axis="x", which="minor", bottom=False, top=False)
    save(fig, "rmatrix_wigner_limit")


def published(binary, name, height_per_row=1.75, xlabels=None, logs=None, folder=None):
    """A project with published data: every data set in its own panel (data x norm with their errors, the model as a
    curve from Session.model_curve, else at the points) over a panel of residuals (f - y n)/(dy n), all from pyazr at
    the stored parameters; writes the figure and gallery/<name>_table.rst (a list-table of the data sets: N, chi^2,
    norm, chi^2/N)."""
    import pyazr  # the engine module (PYAZR_ENGINE_DIR)
    src = os.path.join(ROOT, folder or os.path.join("examples", name))
    work = tempfile.mkdtemp(prefix="gallery_%s_" % name)
    atexit.register(shutil.rmtree, work, True)
    for item in os.listdir(src):
        if item in ("output", "checks"):
            continue
        s_ = os.path.join(src, item)
        (shutil.copytree if os.path.isdir(s_) else shutil.copy)(s_, os.path.join(work, item))
    os.makedirs(os.path.join(work, "output"))
    os.makedirs(os.path.join(work, "checks"))
    thm, cur = set(), None
    for line in open(os.path.join(work, name + ".azr")):
        t = line.split()
        if t[:1] == ["dataset"]:
            cur = t[1]
        elif not t or t[0].startswith("<"):
            cur = None
        elif t[:1] == ["thm"] and cur:
            thm.add(cur)
    ylab = {"sigma": r"$\sigma$ (b)", "dsigma_domega": r"$d\sigma/d\Omega$ (b/sr)", "sfactor": "S (MeV b)"}
    sess = pyazr.Session(os.path.join(work, name + ".azr"), cwd=work)
    ev = sess.evaluate()
    data = [d for d in ev.data if d.n > 0]
    # data sets of three points or fewer of one quantity share a panel (single direct points of c12c12, say)
    panels, few = [], {}
    for d in data:
        if d.n <= 3 and d.name not in thm:
            few.setdefault(d.quantity, []).append(d)
        else:
            panels.append([d])
    panels += list(few.values())
    n = len(panels)
    ncol = 1 if n <= 2 else 2
    nrow = (n + ncol - 1) // ncol
    fig = plt.figure(figsize=(ps.COL_1 if ncol == 1 else ps.COL_2, 0.6 + height_per_row * nrow))
    gs = fig.add_gridspec(nrow * 3, ncol, height_ratios=[1.2, 2.6, 1.3] * nrow, hspace=0.0, wspace=0.34)
    marks = ["o", "s", "^", "v", "D", "<", ">", "p"]
    rows = []
    for k, group in enumerate(panels):
        r, c = divmod(k, ncol)
        a = fig.add_subplot(gs[3 * r + 1, c])
        b = fig.add_subplot(gs[3 * r + 2, c], sharex=a)
        d0 = group[0]
        fixed_e = np.ptp(d0.energies) < 1e-9 and np.ptp(d0.angles) > 0
        ally = np.concatenate([d.values * d.norm for d in group])
        pos = ally[ally > 0]
        log = (logs or {}).get(d0.name)
        if log is None:
            log = len(group) == 1 and len(pos) == len(ally) and pos.max() / pos.min() > 50
        scale = 1.0 if log or not len(pos) else 10.0 ** math.floor(math.log10(np.max(np.abs(ally))))
        for j, d in enumerate(group):
            x = d.angles if fixed_e else d.energies
            y, dy = d.values * d.norm / scale, d.errors * d.norm / scale
            a.errorbar(x, y, dy, fmt=marks[j % len(marks)], ms=2.4, mfc="none", mew=0.6, color=ps.C["data"],
                       elinewidth=0.6, zorder=3, label=d.name if len(group) > 1 else None)
            if len(group) == 1:
                try:
                    cv = sess.model_curve(d.name, points=150)
                    for br in cv.branches:
                        xs = (cv.angles if fixed_e else cv.energies)[br.start:br.stop]
                        a.plot(xs, cv.model[br.start:br.stop] / scale, "-", color=ps.C["gs"], lw=0.9, zorder=2)
                except Exception:  # not one function of one variable: the model at its points
                    o = np.argsort(x)
                    a.plot(x[o], d.model[o] / scale, "-", color=ps.C["gs"], lw=0.9, zorder=2)
            else:
                a.plot(x, d.model / scale, "_", ms=9, mew=1.2, color=ps.C["gs"], zorder=4)
            b.plot(x, d.residuals, marks[j % len(marks)], ms=2.0, mfc="none", mew=0.5, color=ps.C["data"])
            rows.append((d.name, d.n, d.chi2, d.norm))
        if log:
            a.set_yscale("log")
        else:
            ps.minor(a)
        title = d0.name if len(group) == 1 else "single direct points"
        a.set_title(title, fontsize=7, pad=2, loc="left")
        if len(group) > 1:
            a.legend(fontsize=6, loc="best", handlelength=1.0)
        a.tick_params(labelbottom=False)
        lab = "HOES (arb.)" if d0.name in thm else ylab.get(d0.quantity, d0.unit or "")
        if scale != 1.0:
            lab = lab.replace("(", r"($10^{%d}$ " % round(math.log10(scale)), 1) if "(" in lab else lab
        a.set_ylabel(lab, fontsize=7.5)
        b.axhline(0, color=ps.C["bkg"], lw=0.6, ls=":")
        lim = max(3.0, float(np.nanmax(np.abs(np.concatenate([d.residuals for d in group])))) * 1.15)
        b.set_ylim(-lim, lim)
        t = 2 if lim < 5 else int(lim / 2)
        b.set_yticks([-t, 0, t])
        b.tick_params(axis="y", labelsize=7)
        b.set_ylabel("pull", fontsize=7)
        fig.align_ylabels([a, b])
        ps.minor(b)
        b.set_xlabel((xlabels or {}).get(d0.name, r"$\theta$ (deg, c.m.)" if fixed_e else r"$E$ (MeV, c.m.)"),
                     fontsize=8, labelpad=1)
    save(fig, name)
    total = sum(r_[2] for r_ in rows)
    lines = [".. list-table::", "   :header-rows: 1", "   :widths: 40 12 18 14 16", "",
             "   * - data set", "     - N", "     - chi^2", "     - norm", "     - chi^2/N"]
    for nm, nn, ch, no in rows:
        lines += ["   * - ``%s``" % nm, "     - %d" % nn, "     - %.4g" % ch, "     - %.4g" % no, "     - %.3g" % (ch / nn)]
    nn = sum(r_[1] for r_ in rows)
    lines += ["   * - all (data)", "     - %d" % nn, "     - %.6g" % total, "     -", "     - %.3g" % (total / nn)]
    levels = sess.level_scheme.levels
    jpi = []
    for lv in levels:
        t = "%g%s" % (lv.J, "+" if lv.parity > 0 else "-")
        if t not in jpi:
            jpi.append(t)
    radii = ", ".join("%g" % p.channel_radius for p in sess.pairs if not p.is_photon)
    model = ("Model at the stored parameters: %d levels (J^pi %s); particle channel radii %s fm (pairs in key order); "
             "data chi^2 %.6g for %d points (%s)." % (len(levels), " ".join(jpi), radii, total, nn,
                                                      "``AZURE2 calculate``, this build"))
    with open(os.path.join(OUT, name + "_table.rst"), "w") as fh:
        fh.write(model + "\n\n" + "\n".join(lines) + "\n")
    sess.close()


PUBLISHED = ["thm_f19pa0_indelicato2017", "o17_guardo2017_fit", "o17_guardo", "o18_lacognata2008", "o18_lacognata2010", "f19_pag_thm",
             "c12c12_tumino2018", "n15_lacognata2007", "li7_tumino2006", "li6_pizzone2011"]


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
    "thm_f19pa0_indelicato2017_curves": fig_thm_f19pa0_indelicato2017,
    "rmatrix_formal_vs_brune": fig_rmatrix_formal_vs_brune,
    "rmatrix_gamow_window": fig_rmatrix_gamow_window,
    "rmatrix_scattering_length": fig_rmatrix_scattering_length,
    "x_errors_synthetic": fig_x_errors_synthetic,
    "classic_12c_pg_azuma2010": fig_classic_12c_pg_azuma2010,
    "rmatrix_wigner_limit": fig_rmatrix_wigner_limit,
}
for _n in PUBLISHED:
    FIGURES[_n] = (lambda nm: (lambda b: published(b, nm)))(_n)
for _n in ("T1", "T2", "T3"):  # the tutorials: tests/upgrade/T<n>/T<n>.azr
    FIGURES[_n] = (lambda nm: (lambda b: published(b, nm, folder=os.path.join("tests", "upgrade", nm))))(_n)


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
