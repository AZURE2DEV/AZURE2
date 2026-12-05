"""rmfit audit frame-label (2026-12-05): a data file whose name or header names one angle frame while its active segments
use the other.  Engine-free (segment stand-ins carry both the format-2 observable and the format-3 columns, so the test
runs under either backend).  Why: a c.m. file read as lab data (or the reverse) is absorbed by norms and shifts and
was found only by audits; the history is in DESIGN.md (2026-12-05)."""
import os
import sys
import tempfile
from types import SimpleNamespace

sys.path.insert(0, os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
from rmfit.audit import frame_label_findings, file_angle_frame  # noqa: E402

fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def seg(key, f, frame, active=True):
    obs = "differential" if frame == "lab" else "differential-cm"
    cols = f"E_lab[MeV] theta_{'lab' if frame == 'lab' else 'cm'}[deg] value error"
    return SimpleNamespace(key=key, data_file=f, active=active, observable=obs, fields=(("columns", cols),))


def main():
    d = tempfile.mkdtemp(prefix="rmfit_frame_")
    rows = "1.0 30 1.0 0.1\n1.1 30 1.1 0.1\n"
    open(os.path.join(d, "Frawley_pp0_CM.dat"), "w").write(rows)
    open(os.path.join(d, "Ophel_aa0_lab.dat"), "w").write(rows)
    open(os.path.join(d, "plain.dat"), "w").write(rows)
    open(os.path.join(d, "header_cm.dat"), "w").write("# E(lab) MeV, theta_cm deg, dsig/dOmega(cm) mb/sr, err\n" + rows)
    open(os.path.join(d, "both.dat"), "w").write("# theta_lab and theta_cm columns\n" + rows)
    open(os.path.join(d, "units_only.dat"), "w").write("# cross section in mb/sr, energy in the c.m. system\n" + rows)

    check(file_angle_frame(os.path.join(d, "Frawley_pp0_CM.dat"))[0] == "c.m.", "file name token CM -> c.m.")
    check(file_angle_frame(os.path.join(d, "Ophel_aa0_lab.dat"))[0] == "lab", "file name token lab -> lab")
    check(file_angle_frame(os.path.join(d, "header_cm.dat"))[0] == "c.m.", "header theta_cm -> c.m.")
    check(file_angle_frame(os.path.join(d, "both.dat"))[0] is None, "a header naming both frames is no evidence")
    check(file_angle_frame(os.path.join(d, "units_only.dat"))[0] is None, "a generic 'c.m.' (energy) is no angle evidence")
    check(file_angle_frame(os.path.join(d, "plain.dat"))[0] is None, "no name token, no header: no evidence")

    segs = [seg(1, "Frawley_pp0_CM.dat", "lab"), seg(2, "Frawley_pp0_CM.dat", "lab"), seg(3, "Ophel_aa0_lab.dat", "lab"),
            seg(4, "header_cm.dat", "c.m."), seg(5, "plain.dat", "lab"), seg(6, "Ophel_aa0_lab.dat", "c.m.", active=False)]
    f = frame_label_findings(segs, d)
    check(len(f) == 1 and f[0].code == "frame-label" and f[0].severity == "MEDIUM", f"one MEDIUM frame-label finding: {[x.message for x in f]}")
    check(f and "Frawley_pp0_CM.dat" in f[0].message and "seg 1, 2" in f[0].message, "names the file and both segments")
    segs.append(seg(7, "header_cm.dat", "lab"))
    f = frame_label_findings(segs, d)
    check(len(f) == 2 and any("header_cm.dat" in x.message for x in f), "a lab segment on a theta_cm file is flagged")
    check(not any("Ophel" in x.message for x in f), "an inactive segment is not checked")

    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
