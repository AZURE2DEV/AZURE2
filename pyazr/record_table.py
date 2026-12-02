"""The records of a :class:`pyazr.Project` as the engine resolves them, resolved once per document text.

``Project`` reads every record, field, kind and line through the engine's ``_azure2.record_sections``, which resolves
the whole document.  Asked once per lookup it made reading all records of a project quadratic in their number (590
data sets: 7 s for the fields alone).  :func:`record_table` keeps the result for the project's own document and gives
it again for as long as the document's text is the same.  The text is compared on every call (a fraction of a
millisecond, against several for a resolution), so an edit made in any way, also in place on the document, is seen
and nothing has to be told that the document changed.
"""
from .described import _engine as _engine_module
from .nuclear_part import _text


def record_table(project, doc=None):
    """``(sections, {record name: (section dict, record dict)})`` of ``doc``, by default the project's own document;
    of two records of one name the index holds the first.  The dicts are shared between calls: read, never change."""
    own = doc is None or doc is project._doc
    if own:
        doc, text = project._doc, project._doc.write()
        kept = getattr(project, "_records_kept", None)
        if kept is not None and kept[0] == text:
            return kept[1], kept[2]
    sections = _engine_module().record_sections(doc)
    index = {}
    for s in sections:
        for r in s["records"]:
            index.setdefault(_text(r["name"]), (s, r))
    if own:
        project._records_kept = (text, sections, index)
    return sections, index
