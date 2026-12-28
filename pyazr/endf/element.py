"""Several evaluations in one AZURE2 project: the isotopes of an element (or the nuclides of any sample), each from
its own ENDF-6 file, as one format-3 project with one compound nucleus per evaluation (docs/upgrade/endf.md,
"Several isotopes in one project").

:func:`to_project_element` converts each record with :func:`pyazr.endf.to_project`'s own code into the same open
project: the engine gives every pair the next free key and every level the next free level ID, so nothing is
renumbered afterwards, and the records of an isotope (``channel_radius``, ``boundary_condition``, ``external_r``)
are named with its pair keys or counted on.  A ``target`` record of the project can then name the isotopes with their
abundances (``isotope 58Ni 0.68 fixed`` ...) and a reaction can sum them (``58Ni(n,n)58Ni + 60Ni(n,n)60Ni``).

The calculation mode of a conversion (``use_rmc``, ``use_mlbw``, ``use_slbw``, ``use_shift``) is a compound nucleus's:
the options most evaluations need are written in ``<config>``, and an isotope that needs others gets a
``nucleus_mode`` record with the ones that differ (natural Ni: Reich-Moore with multilevel Breit-Wigner isotopes;
natural Cu: SHF=1 with SHF=0).

What one project cannot hold is refused before anything is written: the level basis and the form of the input
(``use_brune``, ``transform``) are the project's, not a nucleus's, so every record must need the same two; and each
record needs a compound nucleus of its own.
"""

import os

from ..errors import FormatRefused
from .material import M_NEUTRON_U, Material, read
from .model import EMPTY_PROJECT, _engine, to_project
from .reich_moore import project_mode
from .resonances import LRF7


def _record(item):
    """(LRF7, Material or None) of one item of ``to_project_element``: a record, a Material or a file's path."""
    if isinstance(item, LRF7):
        return item, None
    material = item if isinstance(item, Material) else read(os.fspath(item))
    return material.resonances(), material


def _nuclei(lrf7):
    """((Z, A) of the target, (Z, A) of the compound nucleus) of a record: the target from the material's ZA, the
    compound nucleus with the incident pair's light particle."""
    ent = lrf7.pairs[lrf7.entrance - 1]
    za = int(round(lrf7.za))
    target = (za // 1000, za % 1000)
    return target, (target[0] + int(round(ent.za)), target[1] + int(round(ent.ma * M_NEUTRON_U)))


def _name(lrf7, k):
    return f"record {k + 1} ({lrf7.source})" if lrf7.source else f"record {k + 1}"


def _mode_text(mode):
    return ", ".join(f"{k}={v}" for k, v in sorted(mode.items())) or "the defaults (Brune basis)"


#: The options a ``nucleus_mode`` record can state for a compound nucleus, with the value of a ``<config>`` without
#: the key; the other two of a conversion (use_brune, transform; 1 without the key) are the project's.
_NUCLEUS_OPTIONS = {"use_rmc": 0, "use_shift": 1, "use_mlbw": 0, "use_slbw": 0}
_PROJECT_OPTIONS = {"use_brune": 1, "transform": 1}


def _nucleus_options(mode):
    return {k: int(mode.get(k, default)) for k, default in _NUCLEUS_OPTIONS.items()}


def _project_options(mode):
    return {k: int(mode.get(k, default)) for k, default in _PROJECT_OPTIONS.items()}


def to_project_element(evaluations, path, *, separation_energy="ame2020", overwrite=False):
    """One new format-3 project at ``path`` holding every evaluation of ``evaluations`` as a compound nucleus of its
    own; returns ``(Project, conversions)``, ``conversions`` the :class:`~pyazr.endf.Conversion` of each evaluation in
    the order given (its pairs with their keys in the project, its levels, what was skipped, its notes).  The project
    is saved; when anything is refused nothing is written.

    ``evaluations``: one item per nuclide -- an :class:`~pyazr.endf.resonances.LRF7` record
    (:meth:`pyazr.endf.Material.resonances`, where a reading other than the default is wanted), a
    :class:`~pyazr.endf.Material`, or the path of an ENDF-6 file (read, its MF=2/MT=151 with the defaults).  A
    Material or a path also gives :func:`~pyazr.endf.to_project` its ``material`` (the residual excitations of MF=3).
    ``separation_energy``: ``"ame2020"`` for every incident pair, or one entry per evaluation (``"ame2020"`` or MeV).
    ``overwrite``: as :func:`~pyazr.endf.to_project`.

    Each evaluation is converted as :func:`~pyazr.endf.to_project` converts it alone, into the one project: pair keys
    and level IDs run on from the evaluation before (``Conversion.pairs`` has the keys).  Nothing in the project
    weights the nuclei: that is a ``target`` record's ``isotope`` lines, added afterwards.

    Evaluations that need different calculation modes (Reich-Moore with Breit-Wigner, multilevel with single-level
    Breit-Wigner, SHF=0 with SHF=1) are one project: ``<config>`` takes the options most of them need (the first
    of them at a tie), and each evaluation that needs others a ``nucleus_mode`` record ``mode_<nuclide>`` of its
    compound nucleus with the options that differ (named in its conversion's notes).

    Refused (:class:`pyazr.FormatRefused`, naming the files): evaluations that need a different level basis or
    form of the input (``use_brune``, ``transform``: the Brune basis of LRF=7 KRM=4 with Reich-Moore or
    Breit-Wigner; the two are the project's); a target nuclide or a compound nucleus given twice; a record name an
    earlier evaluation took; a level count of a compound nucleus in the project that is not its conversion's (levels
    of two evaluations joined)."""
    from ..project import Project
    items = list(evaluations)
    if not items:
        raise ValueError("to_project_element needs at least one evaluation")
    path = os.path.abspath(path)
    if os.path.exists(path) and not overwrite:
        raise FormatRefused(what=f"{path} exists", allowed="a new file (to_project_element never writes over a "
                            "project)", fix="write to a file name that does not exist yet, or ask for the existing "
                            "file to be replaced (overwrite)")
    seps = [separation_energy] * len(items) if isinstance(separation_energy, (str, int, float)) else \
        list(separation_energy)
    if len(seps) != len(items):
        raise ValueError(f"separation_energy has {len(seps)} entries for {len(items)} evaluations")
    records = [_record(item) for item in items]
    # one compound nucleus per record, one target nuclide per record
    seen_target, seen_compound = {}, {}
    for k, (r, _) in enumerate(records):
        target, compound = _nuclei(r)
        for what, seen, key in (("target nuclide", seen_target, target), ("compound nucleus", seen_compound, compound)):
            if key in seen:
                raise FormatRefused(
                    what=f"{_name(r, k)} and {seen[key]} have the same {what} (Z = {key[0]}, A = {key[1]})",
                    allowed="one evaluation per nuclide: each compound nucleus of the project from one file",
                    fix="give each nuclide once (the levels of two evaluations of one nucleus would be one R-matrix)")
            seen[key] = _name(r, k)
    # the level basis and the form of the input (use_brune, transform) are the project's
    modes = [project_mode(r) for r, _ in records]
    for k, mode in enumerate(modes[1:], start=1):
        if _project_options(mode) != _project_options(modes[0]):
            raise FormatRefused(
                what=f"{_name(records[k][0], k)} needs the <config> options {_mode_text(mode)}; "
                     f"{_name(records[0][0], 0)} needs {_mode_text(modes[0])}",
                allowed="evaluations that need the same use_brune and transform (Reich-Moore and Breit-Wigner "
                        "evaluations together, or LRF=7 KRM=4 ones together): the level basis and the form of the "
                        "input are the project's, not a compound nucleus's (a nucleus_mode record states use_rmc, "
                        "use_shift, use_mlbw, use_slbw only)",
                fix="convert the evaluations that differ into projects of their own (pyazr.endf.to_project)")
    # the calculation mode is a compound nucleus's: <config> takes the one most evaluations need (the first at a
    # tie), the others a nucleus_mode record each
    own = [_nucleus_options(mode) for mode in modes]
    common = max(own, key=lambda o: (sum(1 for x in own if x == o), -own.index(o)))
    shared = modes[own.index(common)]
    project = Project(EMPTY_PROJECT, path)
    if shared:
        project.set_config(**shared)
    conversions = []
    for k, ((r, material), sep) in enumerate(zip(records, seps)):
        before = set(project.records())
        try:
            _, conv = to_project(r, path, separation_energy=sep, material=material, into=project)
        except FormatRefused:
            raise
        except ValueError as e:  # the engine's refusal of an edit (pyazr.FormatError): a name or a row in use
            raise FormatRefused(what=f"{_name(r, k)} could not be added to the project of the "
                                f"{k} evaluation(s) before it: {e}",
                                allowed="records, pairs and levels that do not collide with an earlier evaluation's",
                                fix="convert this evaluation into a project of its own") from None
        conversions.append(conv)
        _, compound = _nuclei(r)
        in_project = sum(1 for lv in project.levels() if tuple(lv.nucleus) == compound)
        if in_project != len(conv.levels):
            raise FormatRefused(what=f"{_name(r, k)}: the project has {in_project} level(s) of the compound nucleus "
                                f"(Z = {compound[0]}, A = {compound[1]}) for the {len(conv.levels)} converted",
                                allowed="every converted level a level of its own compound nucleus",
                                fix="convert this evaluation into a project of its own and report the files")
        if own[k] != common:
            symbol = _engine().element_symbols()[compound[0]]
            differ = {name: v for name, v in own[k].items() if v != common[name]}
            project.add("nucleus_mode", f"mode_{compound[1]}{symbol}", nucleus=f"{compound[1]}{symbol}", **differ)
            conv = _with_note(conv, f"calculation mode of the compound nucleus {compound[1]}{symbol} (nucleus_mode "
                              f"mode_{compound[1]}{symbol}): {_mode_text(differ)}; <config> has {_mode_text(common)}")
        added = set(project.records()) - before
        conversions[-1] = conv if not added else _with_note(conv, f"records of this evaluation: "
                                                            f"{', '.join(sorted(added))}")
    project.save()
    return project, tuple(conversions)


def _with_note(conv, note):
    import dataclasses
    return dataclasses.replace(conv, notes=conv.notes + (note,))
