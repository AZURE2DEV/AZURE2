"""Parallel lanes: independent polishes and screens of one campaign run at once (2026-12-09).

Why (the evaluator 2026-12-09: "go ahead and parallelize the population and sign stages"): on a drive of 16,257 points
and 547 free parameters POPULATION took 117 of 158 h and SIGN + SIGN_POST another 16 h, all of it one polish or one
screen after another on one sharded evaluator; scaled to a 55,000-point, 2,845-parameter model that is about 11 months
for one drive pass.  Most of that work is independent: the population's control and restarts are separate chains of
polishes, every crossover pattern of a pass is polished on its own, and a sign round's GN screen, its control polish and
its flip polishes do not depend on each other.

What: ``k`` lane processes, each holding its own :class:`rmfit.engine.Sharded` copy of the campaign's evaluator (the
same base model, objective spec, flags and shard plan -- the main evaluator's ``jac_balance.json`` is copied, so every
lane sums the same pieces in the same order and scores a vector exactly as the main evaluator does).  :meth:`Lanes.map`
runs a list of tasks (module-level functions below, given an evaluator) on the free lanes and returns the results in
the order of the list, so every decision taken from them is the one the serial code takes.  Random draws, ledger writes
and everything that depends on an earlier result (the greedy union of accepted flips, a crossover winner's polish)
stay in the parent, in the serial order.

Slots: a lane is ``nshards`` engine processes plus its master (scipy's trust-region step), so a campaign with ``lanes``
L asks for about ``nshards * L`` slots; the main evaluator's own shards wait while the lanes work.  Each lane's master
gets 1/L of the BLAS threads the serial master would take (``rmfit.blas``: $RMFIT_MASTER_BLAS_THREADS or $NSLOTS):
all lanes taking all slots made every polish 20-40x slower on the full-size benchmark of 2026-12-09.  One node only: the
lanes are processes of the job, not separate scheduler jobs.

Failure: a task that raises in a lane is run again in the parent on the main evaluator (a lane failure costs time,
not a result); a lane whose process dies is dropped and its task goes to another lane; with no lane left everything
runs in the parent.

Settings: ``campaign.json["lanes"]`` (``rmfit <dir> lanes L``), overridden by ``$RMFIT_LANES``; 1 (the default) runs
everything in the parent exactly as before.  A campaign whose data covariance has model-scaled (relvector) terms without
a saved reference (``cov_reference``) runs serially: each lane would freeze its own model at its first evaluation.
"""
import multiprocessing as mp
import os
import shutil
import time
import traceback
from multiprocessing.connection import wait as _wait

import numpy as np


def lanes_setting(cfg: dict) -> int:
    """The number of lanes: $RMFIT_LANES, else campaign.json "lanes", else 1."""
    v = os.environ.get("RMFIT_LANES")
    if v not in (None, ""):
        return max(1, int(v))
    return max(1, int((cfg or {}).get("lanes") or 1))


# -- tasks: module-level so a lane can run them; each gets an evaluator, a payload dict and a log function -------------

def _t_objectives(ev, p, log):
    """Objectives of several vectors; None where the engine fails (the serial pre-screen skips those)."""
    from .engine import EvalError
    out = []
    for x in p["xs"]:
        try:
            out.append(float(ev.objective(x)))
        except EvalError:
            out.append(None)
    return out


def _t_screen(ev, p, log):
    """search.screen on a part of a round's proposals; returns [(index in the round, ScreenResult)]."""
    from .search import screen
    res = screen(ev, p["x"], p["moves"], p["bounds"], p["cfg"], log=log, policy=p["policy"], sort=False)
    return [(p["index"][i], r) for i, r in res]


def _t_polish(ev, p, log):
    from .local import polish
    return polish(ev, p["x0"], log=log if p.get("log", True) else None, **p.get("kw", {}))


def _t_polish_flip(ev, p, log):
    from .search import polish_flip
    return polish_flip(ev, p["x_ref"], p["move"], p["policy"], p["cfg"], x_start=p.get("x_start"), log=log)


def _t_chain(ev, p, log):
    """A population member: polish rounds of ``nfev`` until the gain is below ``gain_tol`` (Campaign.run_population),
    optionally after one sign-locked round with ``first_bounds``.  Returns (x, objective, polishes)."""
    from .local import polish, default_bounds
    t0, nfev, tol, policy = p["t0"], p["nfev"], p["gain_tol"], p["policy"]
    npol = 0

    def rounds(x0, label, first_bounds=None, max_rounds=p["rounds_max"]):
        nonlocal npol
        xx = np.asarray(x0, float)
        prev = float(ev.objective(xx))
        for i in range(max_rounds):
            b = first_bounds if (i == 0 and first_bounds is not None) else default_bounds(ev, xx, policy)
            f = polish(ev, xx, bounds=b, policy=policy, max_nfev=nfev)
            npol += 1
            gain = (prev - f.objective) / prev if prev else 0.0
            log(f"    {label} round {i+1}: {prev:.3f} -> {f.objective:.3f} ({100*gain:.3f} %, {f.status}, "
                f"{(time.time()-t0)/60:.0f} min)")
            xx, prev = f.x, float(f.objective)
            if f.status == "crashed" or gain < tol:
                break
        return xx, prev

    x = np.asarray(p["x0"], float)
    if p.get("raw_label"):
        log(f"  {p['raw_label']}: raw {ev.objective(x):.1f}")
    if p.get("locked_bounds") is not None:
        x, _ = rounds(x, f"{p['label']} locked", first_bounds=p["locked_bounds"], max_rounds=1)
    x, o = rounds(x, p["label"], max_rounds=p.get("max_rounds", p["rounds_max"]))
    return x, o, npol


TASKS = dict(objectives=_t_objectives, screen=_t_screen, polish=_t_polish, polish_flip=_t_polish_flip, chain=_t_chain)


def run_local(ev, tasks, log=print):
    """The serial executor: every task in order on ``ev``, logging as it goes."""
    return [TASKS[name](ev, payload, log) for name, payload in tasks]


def pmap(lanes, ev, tasks, log=print):
    """Run ``tasks`` ([(name, payload)]) on the lanes if there are any, else in order on ``ev``; results in order."""
    if lanes is None or not lanes.alive:
        return run_local(ev, tasks, log)
    return lanes.map(tasks, ev, log)


# -- the lane process -----------------------------------------------------------------------------------------------------

def _serve(conn, spec):
    # the master's BLAS threads during the trust-region solve (rmfit.blas): this lane's share of the job's slots, not all
    # of them -- with every lane taking $NSLOTS, four lanes ran 80 threads on 20 slots and each polish was 20-40x slower
    # than the serial one (full-size benchmark, 2026-12-09)
    if spec.get("blas_threads"):
        os.environ["RMFIT_MASTER_BLAS_THREADS"] = str(int(spec["blas_threads"]))
    try:
        from .engine import Sharded
        ev = Sharded(spec["base_azr"], spec["workdir"], nshards=spec["nshards"], flags=spec["flags"],
                     weights=spec["weights"], objective=spec["objective"])
        conn.send(("ready", dict(keys=list(ev.keys), npts=int(ev.npts), pid=os.getpid())))
    except BaseException:
        try:
            conn.send(("dead", traceback.format_exc()))
        finally:
            return
    try:
        while True:
            msg = conn.recv()
            if msg is None:
                break
            tid, name, payload = msg
            lines = []
            try:
                res = TASKS[name](ev, payload, lines.append)
                conn.send(("ok", tid, res, lines))
            except Exception:
                conn.send(("err", tid, traceback.format_exc(), lines))
    except (EOFError, KeyboardInterrupt):
        pass
    finally:
        try:
            ev.close()
        except Exception:
            pass


class Lanes:
    """``k`` lane processes on copies of ``main_ev`` (a Sharded of ``base_azr``)."""

    def __init__(self, base_azr, root, k, nshards, flags, weights, objective, main_ev, log=print):
        self.base_azr = os.path.abspath(base_azr)
        self.k = int(k)
        self.log = log
        self.procs, self.conns, self.names = [], [], []
        ctx = mp.get_context("spawn")
        t0 = time.time()
        balance = os.path.join(getattr(main_ev, "workdir", ""), "jac_balance.json")
        from .blas import wanted as _blas_wanted
        self.blas_threads = max(1, _blas_wanted() // self.k) if _blas_wanted() else 0    # 0: no setting (login node)
        for i in range(self.k):
            wd = os.path.join(root, f"lane{i+1}")
            os.makedirs(wd, exist_ok=True)
            if os.path.exists(balance):
                shutil.copy2(balance, os.path.join(wd, "jac_balance.json"))
            a, b = ctx.Pipe()
            spec = dict(base_azr=self.base_azr, workdir=wd, nshards=int(nshards), flags=dict(flags or {}),
                        weights=weights, objective=objective, blas_threads=self.blas_threads)
            pr = ctx.Process(target=_serve, args=(b, spec), name=f"rmfit-lane{i+1}", daemon=False)
            pr.start()
            b.close()
            self.procs.append(pr)
            self.conns.append(a)
            self.names.append(f"lane {i+1}")
        keys = list(main_ev.keys)
        ok = []
        for i, c in enumerate(self.conns):
            try:
                msg = c.recv()
            except EOFError:
                msg = ("dead", "the process ended before it was ready")
            if msg[0] == "ready" and msg[1]["keys"] == keys and msg[1]["npts"] == int(main_ev.npts):
                ok.append(i)
            else:
                why = msg[1] if msg[0] == "dead" else "its keys or point count differ from the main evaluator's"
                log(f"lanes: {self.names[i]} not used: {str(why).strip().splitlines()[-1] if why else '?'}")
                self._stop(i)
        self.live = ok
        log(f"lanes up: {len(self.live)} of {self.k} (each {int(nshards)} shards"
            + (f", {self.blas_threads} BLAS thread(s) in its trust-region solve" if self.blas_threads else "")
            + f"), {time.time()-t0:.0f}s")

    @property
    def alive(self) -> bool:
        return bool(self.live)

    def _stop(self, i):
        try:
            self.conns[i].send(None)
        except Exception:
            pass
        self.procs[i].join(timeout=30)
        if self.procs[i].is_alive():
            self.procs[i].terminate()
            self.procs[i].join(timeout=10)

    def map(self, tasks, main_ev, log=None):
        """Results of ``tasks`` in order.  Lane log lines are written when a task finishes, under a header naming the
        lane; a task that raised is run again on ``main_ev`` in the parent."""
        log = log or self.log
        n = len(tasks)
        results = [None] * n
        pending = list(range(n))
        busy = {}                                  # lane index -> task index
        retry = []
        t0 = time.time()
        while pending or busy:
            for i in list(self.live):
                if i not in busy and pending:
                    tid = pending.pop(0)
                    try:
                        self.conns[i].send((tid, tasks[tid][0], tasks[tid][1]))
                        busy[i] = tid
                    except (BrokenPipeError, OSError):
                        log(f"lanes: {self.names[i]} is gone; dropped")
                        self.live.remove(i)
                        pending.insert(0, tid)
            if not busy:
                if pending:                        # no lane left
                    log(f"lanes: no lane left; {len(pending)} task(s) run in the parent")
                    for tid in pending:
                        results[tid] = TASKS[tasks[tid][0]](main_ev, tasks[tid][1], log)
                    pending = []
                break
            ready = _wait([self.conns[i] for i in busy])
            for i in list(busy):
                c = self.conns[i]
                if c not in ready:
                    continue
                tid = busy.pop(i)
                try:
                    msg = c.recv()
                except (EOFError, OSError):
                    log(f"lanes: {self.names[i]} died during task {tid + 1} ({tasks[tid][0]}); dropped, task re-queued")
                    self.live.remove(i)
                    self.procs[i].join(timeout=5)
                    pending.insert(0, tid)
                    continue
                kind, _, payload, lines = msg
                if lines:
                    log(f"  [{self.names[i]}, task {tid + 1}/{n} {tasks[tid][0]}]")
                    for ln in lines:
                        log(ln)
                if kind == "ok":
                    results[tid] = payload
                else:
                    log(f"lanes: task {tid + 1} ({tasks[tid][0]}) failed in {self.names[i]}; run again in the parent: "
                        + payload.strip().splitlines()[-1])
                    retry.append(tid)
        for tid in retry:
            results[tid] = TASKS[tasks[tid][0]](main_ev, tasks[tid][1], log)
        if n > 1:
            log(f"  lanes: {n} {tasks[0][0] if len({t[0] for t in tasks}) == 1 else 'mixed'} task(s) on "
                f"{len(self.live)} lane(s) in {(time.time()-t0)/60:.1f} min")
        return results

    def close(self):
        for i in list(self.live):
            self._stop(i)
        self.live = []
