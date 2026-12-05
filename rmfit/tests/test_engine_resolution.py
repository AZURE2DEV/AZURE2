"""Which engine rmfit imports pyazr from when nothing pins one (2026-12-04), engine-free.

Why: a site retired its shared ~/AZURE2 build, and rmfit's last fallback (~/AZURE2) then stopped every unpinned run at
import with a bare "pyazr._azure2 is not built".  Order now: $AZURE2_ROOT; the AZURE2 checkout rmfit sits in;
$AZURE2_ENGINE (a frozen engine's use_engine.sh sets it); the site's engine pointer <engines_dir>/current
($RMFIT_ENGINES_DIR or the site file's ``engines_dir``), resolved to the engine it names; ~/AZURE2.  A failed import
names the rule that chose the root and how to choose another.  Each case runs in a fresh interpreter."""
import json
import os
import subprocess
import sys
import tempfile

PKG_PARENT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, PKG_PARENT)
fails = []


def check(cond, msg):
    print(("  ok    " if cond else "  FAIL  ") + msg)
    if not cond:
        fails.append(msg)


def probe(env_set, code="import rmfit, json; print(json.dumps([rmfit.AZURE2_ROOT, rmfit.AZURE2_ROOT_FROM]))"):
    env = {k: v for k, v in os.environ.items()
           if k not in ("AZURE2_ROOT", "AZURE2_ENGINE", "RMFIT_ENGINES_DIR", "RMFIT_SITE", "RMFIT_ENGINE_WARNED")}
    env["PYTHONPATH"] = PKG_PARENT
    env.update(env_set)
    r = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, cwd=PKG_PARENT)
    return r


def main():
    tmp = tempfile.mkdtemp(prefix="rmfit_engres_")
    eng = os.path.join(tmp, "engines")
    frozen = os.path.join(eng, "AZURE2_frozen_0123abcd")
    os.makedirs(os.path.join(frozen, "pyazr"))
    os.symlink(frozen, os.path.join(eng, "current"))
    open(os.path.join(eng, "CURRENT"), "w").write(f"commit 0123abcd\nengine {frozen}\n")
    nosite = os.path.join(tmp, "no_site.json")
    site = os.path.join(tmp, "site.json")
    json.dump({"engines_dir": eng}, open(site, "w"))
    home = os.path.join(tmp, "home")
    os.makedirs(home)

    cases = [
        ("AZURE2_ROOT wins over everything", dict(AZURE2_ROOT="/x/root", AZURE2_ENGINE="/y/eng", RMFIT_ENGINES_DIR=eng),
         "/x/root", "AZURE2_ROOT"),
        ("AZURE2_ENGINE (use_engine.sh) when AZURE2_ROOT is unset", dict(AZURE2_ENGINE="/y/eng", RMFIT_ENGINES_DIR=eng),
         "/y/eng", "AZURE2_ENGINE"),
        ("$RMFIT_ENGINES_DIR/current, resolved to the engine", dict(RMFIT_ENGINES_DIR=eng, RMFIT_SITE=nosite),
         os.path.realpath(frozen), "the site engine pointer"),
        ("site file engines_dir/current, resolved", dict(RMFIT_SITE=site), os.path.realpath(frozen), "the site engine pointer"),
        ("nothing set: ~/AZURE2", dict(RMFIT_SITE=nosite, HOME=home), os.path.join(home, "AZURE2"), "the default ~/AZURE2"),
        ("a pointer that does not exist is skipped", dict(RMFIT_ENGINES_DIR=os.path.join(tmp, "nope"), RMFIT_SITE=nosite, HOME=home),
         os.path.join(home, "AZURE2"), "the default ~/AZURE2"),
    ]
    for name, env, root, how in cases:
        r = probe(env)
        try:
            got = json.loads(r.stdout.strip().splitlines()[-1])
        except Exception:  # noqa: BLE001
            got = None
        check(got == [root, how], f"{name}: {got} (want {[root, how]}){'' if r.returncode == 0 else ' stderr: ' + r.stderr[-300:]}")

    # AZURE2_ENGINE is used now, so the "AZURE2_ENGINE set but not used" warning is not printed for it
    r = probe(dict(AZURE2_ENGINE="/y/eng", RMFIT_SITE=nosite))
    check("WARNING AZURE2_ENGINE" not in r.stderr, f"no AZURE2_ENGINE warning when it is used: {r.stderr.strip()[:200]!r}")

    # a failed import names the rule and the ways out (only when no pyazr is importable from elsewhere)
    r = probe(dict(RMFIT_SITE=nosite, HOME=home), code="import rmfit.backend as b; b._detect(); print('imported')")
    if "imported" in r.stdout:
        print("  skip  backend error message: a pyazr is importable from elsewhere on this interpreter's path")
    else:
        msg = r.stderr
        check("chosen by the default ~/AZURE2" in msg and "rmfit <dir> engine" in msg and "engines_dir" in msg
              and "AZURE2_ENGINE" in msg, f"import error explains the choice: {msg.strip().splitlines()[-1][:300] if msg.strip() else msg!r}")

    # job-script lines for an unpinned campaign no longer force ~/AZURE2
    from rmfit import enginepin
    for f in (enginepin.guard_lines_csh, enginepin.guard_lines_sh):
        txt = f(None)
        check("HOME/AZURE2" not in txt and "${HOME}/AZURE2" not in txt and "AZURE2_ROOT " not in txt.replace("# ", ""),
              f"{f.__name__}(None) sets no AZURE2_ROOT: {txt.strip()!r}")
    # the re-pin check finds the pointer files through the site file too
    old = {k: os.environ.pop(k, None) for k in ("RMFIT_ENGINES_DIR", "RMFIT_SITE")}
    try:
        os.environ["RMFIT_SITE"] = site
        check(enginepin.engines_dir(None) == eng, f"engines_dir from the site file: {enginepin.engines_dir(None)}")
        os.environ["RMFIT_SITE"] = nosite
        check(enginepin.engines_dir(None) is None, "no site file, no pin: engines_dir None")
    finally:
        for k, v in old.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v

    print("FAILED: " + "; ".join(fails) if fails else "ALL OK")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
