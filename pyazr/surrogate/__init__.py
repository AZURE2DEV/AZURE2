"""Surrogate posteriors: a fast emulator of the engine's objective, trained on engine evaluations, and the engine
correction that makes a posterior drawn on it the engine's own.

The emulator replaces the expensive part of a posterior calculation, the model at every data point, by a smooth fit
to engine evaluations; the objective is still the sum of squares of the engine's rows (``Objective.residuals``), so the
normalisations, priors and covariance files stay the engine's.  Worth it where one engine evaluation is slow (target
integration, external capture, large models); a model that evaluates in a few milliseconds is sampled directly.

Recipe::

    import pyazr, pyazr.surrogate as ps
    s = pyazr.Session("model.azr")
    f = s.objective()
    ref = ps.Reference.from_laplace(f, x_best)          # or ps.Reference.from_chain(f.names, chain_draws)
    design = ps.Design(f, ref, scale=2.5, seed=1)      # coordinates: the parameters; draws outside bounds redrawn
    train = ps.generate(s, design.points(6000), workers=8)
    test = design.points(500, scale=1.0, seed=2)
    sur = ps.fit(design, train)
    print(ps.validate(sur, s, test, workers=8))         # row errors in sigma, objective differences, gates
    g = sur.objective()                                 # the calls of pyazr.Objective: run emcee, iminuit, scipy on it
    ...                                                 # draws = a chain of g.log_prob_batch (emcee, vectorize=True)
    rw = ps.reweight(sur, s, draws, m=2000, workers=8)  # engine weights; report rw.quantiles() only if rw.passed
    if not rw.passed:
        sur = ps.fit(design, train.extend(ps.refine_points(rw, 500)))   # and sample again

``generate(..., out=dir, shard=(k, K))`` evaluates one block of the points (an SGE array task); ``TrainingSet.load(dir)``
joins the blocks.  ``Surrogate.save(path)`` and ``load(path, session)`` keep a surrogate with its provenance; ``load``
refuses another project, data file, engine build, option or parameter list (:class:`SurrogateMismatch`).
Design note: DOE Genesis proposal, Task 2 (2026-12-08).
"""
from .design import Reference, Design
from .generate import SessionSpec, TrainingSet, generate, evaluate_rows
from .surrogate import Surrogate, SurrogateObjective, fit, load
from .validate import GATES, ValidationReport, Reweighting, validate, reweight, refine_points
from .provenance import SurrogateMismatch, provenance_of

__all__ = ["Reference", "Design", "SessionSpec", "TrainingSet", "generate", "evaluate_rows", "Surrogate",
           "SurrogateObjective", "fit", "load", "GATES", "ValidationReport", "Reweighting", "validate", "reweight",
           "refine_points", "SurrogateMismatch", "provenance_of"]
