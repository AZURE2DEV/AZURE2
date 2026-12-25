"""Several evaluations in one AZURE2 project: the isotopes of an element (or the nuclides of any sample), each from
its own ENDF-6 file, as one format-3 project with one compound nucleus per evaluation (docs/upgrade/endf.md,
"Several isotopes in one project").

:func:`to_project_element` converts each record with :func:`pyazr.endf.to_project`'s own code into the same open
project: the engine gives every pair the next free key and every level the next free level ID, so nothing is
renumbered afterwards, and the records of an isotope (``channel_radius``, ``boundary_condition``, ``external_r``)
are named with its pair keys or counted on.  A ``target`` record of the project can then name the isotopes with their
abundances (``isotope 58Ni 0.68 fixed`` ...) and a reaction can sum them (``58Ni(n,n)58Ni + 60Ni(n,n)60Ni``).

What one project cannot hold is refused before anything is written: the ``<config>`` options of a conversion
(``use_rmc``, ``use_mlbw``, ``use_slbw``, ``use_brune``, ``use_shift``, ``transform``) are the project's, not a
nucleus's, so every record must need the same ones; and each record needs a compound nucleus of its own.
"""

import os

from ..errors import FormatRefused
from .material import M_NEUTRON_U, Material, read
from .model import EMPTY_PROJECT, to_project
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

    Refused (:class:`pyazr.FormatRefused`, naming the files): evaluations that need different ``<config>`` options
    (Reich-Moore with Breit-Wigner or with the Brune basis of LRF=7 KRM=4, multilevel with single-level
    Breit-Wigner, SHF=0 with SHF=1: the options are the project's); a target nuclide or a compound nucleus given
    twice; a record name an earlier evaluation took; a level count of a compound nucleus in the project that is not
    its conversion's (levels of two evaluations joined)."""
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
    # the <config> options are the project's
    modes = [project_mode(r) for r, _ in records]
    for k, mode in enumerate(modes[1:], start=1):
        if mode != modes[0]:
            raise FormatRefused(
                what=f"{_name(records[k][0], k)} needs the <config> options {_mode_text(mode)}; "
                     f"{_name(records[0][0], 0)} needs {_mode_text(modes[0])}",
                allowed="evaluations that need the same project-wide options (all Reich-Moore with the same SHF, or "
                        "all multilevel Breit-Wigner, or all single-level Breit-Wigner, or all LRF=7 KRM=4): the "
                        "options are the project's, not a compound nucleus's",
                fix="convert the evaluations that differ into projects of their own (pyazr.endf.to_project)")
    project = Project(EMPTY_PROJECT, path)
    if modes[0]:
        project.set_config(**modes[0])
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
        added = set(project.records()) - before
        conversions[-1] = conv if not added else _with_note(conv, f"records of this evaluation: "
                                                            f"{', '.join(sorted(added))}")
    project.save()
    return project, tuple(conversions)


def _with_note(conv, note):
    import dataclasses
    return dataclasses.replace(conv, notes=conv.notes + (note,))
