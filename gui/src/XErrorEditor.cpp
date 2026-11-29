// The x error of a data set as one row of the Segments tab's form (XErrorEditor.h; docs/upgrade/qt_gui.md section 11).
#include "XErrorEditor.h"

#include <QComboBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QRegularExpressionValidator>

namespace front = azure2::front;

namespace {

QString Q(const std::string &s) { return QString::fromStdString(s); }
std::string S(const QString &s) { return s.toStdString(); }

/// The alternative of keyword `keyword`, nullptr when the form has none.
const front::AlternativeInfo *AlternativeOf(const front::ValueInfo &info, const QString &keyword) {
  for (const front::AlternativeInfo &a : info.alternatives)
    if (Q(a.keyword) == keyword) return &a;
  return nullptr;
}

/// The energy units of the form (those of its first part with units).
QStringList EnergyUnits(const front::ValueInfo &info) {
  QStringList out;
  for (const front::AlternativeInfo &a : info.alternatives)
    for (const front::PartInfo &p : a.parts)
      if (out.isEmpty())
        for (const std::string &u : p.value.units) out << Q(u);
  return out;
}

void Select(QComboBox *combo, const QString &word) {
  int at = combo->findData(word);
  if (at < 0 && !word.isEmpty()) {
    combo->addItem(word, word);
    at = combo->count() - 1;
  }
  if (at >= 0) combo->setCurrentIndex(at);
}

}  // namespace

XErrorEditor::XErrorEditor(const front::ValueInfo &info, QWidget *parent) : PieceEditor(parent), info_(info) {
  QHBoxLayout *h = new QHBoxLayout(this);
  h->setContentsMargins(0, 0, 0, 0);
  source_ = new QComboBox;
  source_->setObjectName("xErrorSource");
  source_->addItem(tr("none"), QString());
  for (const front::AlternativeInfo &a : info.alternatives)
    source_->addItem(a.keyword == "column" ? tr("file column") : Q(a.keyword), Q(a.keyword));
  value_ = new QLineEdit;
  value_->setObjectName("xErrorValue");
  value_->setValidator(new QRegularExpressionValidator(QRegularExpression("(\\d+\\.?\\d*|\\.\\d*)?([eE][-+]?\\d*)?"), value_));
  value_->setMaximumWidth(value_->fontMetrics().horizontalAdvance("0.000000e-00") + 12);
  unit_ = new QComboBox;
  unit_->setObjectName("xErrorUnit");
  for (const QString &u : EnergyUnits(info)) unit_->addItem(u, u);
  // an energy uncertainty is keV-sized: the unit first shown (a column energy_error[keV], a constant in keV)
  if (unit_->findData("keV") >= 0) unit_->setCurrentIndex(unit_->findData("keV"));
  percent_ = new QLabel("%");
  h->addWidget(source_);
  h->addWidget(value_);
  h->addWidget(unit_);
  h->addWidget(percent_);
  h->addStretch(1);
  connect(source_, QOverload<int>::of(&QComboBox::activated), this, [this]() {
    showSource();
    emit changed();
  });
  connect(value_, &QLineEdit::textEdited, this, &PieceEditor::changed);
  connect(unit_, QOverload<int>::of(&QComboBox::activated), this, &PieceEditor::changed);
  showSource();
}

void XErrorEditor::showSource() {
  const QString s = source();
  const front::AlternativeInfo *a = AlternativeOf(info_, s);
  bool number = false, units = false;
  if (a)
    for (const front::PartInfo &p : a->parts) {
      number = true;
      units = units || !p.value.units.empty();
    }
  value_->setVisible(number);
  // the unit of a constant, or of the data file's column
  unit_->setVisible(units || (a && a->parts.empty()));
  percent_->setVisible(number && !units);
}

bool XErrorEditor::set(const front::ValueParts &parts) {
  const int at = source_->findData(Q(parts.alternative));
  if (at < 0) return false;
  source_->setCurrentIndex(at);
  value_->clear();
  if (!parts.parts.empty()) {
    const front::ValueParts &v = parts.parts.front().value;
    value_->setText(Q(v.number.empty() ? v.text : v.number));
    if (!v.unit.empty()) Select(unit_, Q(v.unit));
  }
  showSource();
  return true;
}

front::ValueParts XErrorEditor::get() const {
  front::ValueParts p;
  p.type = info_.type;
  p.alternative = S(source());
  if (const front::AlternativeInfo *a = AlternativeOf(info_, source()))
    for (const front::PartInfo &part : a->parts) {
      front::ValueParts v;
      v.type = part.value.type;
      if (!part.value.units.empty()) {
        v.number = S(value_->text().trimmed());
        v.unit = S(unit_->currentData().toString());
      } else {
        v.text = S(value_->text().trimmed());
      }
      p.parts.push_back({part.name, v});
    }
  return p;
}

bool XErrorEditor::isEmpty() const { return source().isEmpty(); }

QString XErrorEditor::source() const { return source_->currentIndex() >= 0 ? source_->currentData().toString() : QString(); }

void XErrorEditor::chooseSource(const QString &keyword) {
  const int at = source_->findData(keyword);
  if (at < 0) return;
  source_->setCurrentIndex(at);
  emit source_->activated(at);
}

void XErrorEditor::typeValue(const QString &number, const QString &unit) {
  value_->setText(number);
  if (!unit.isEmpty()) Select(unit_, unit);
  emit changed();
}

QString XErrorEditor::columnUnit() const { return unit_->currentData().toString(); }

void XErrorEditor::setColumnUnit(const QString &unit) {
  if (!unit.isEmpty()) Select(unit_, unit);
}

bool IsXErrorField(const front::FieldInfo &field) {
  if (field.value.type != "structured" || field.required || field.repeatable) return false;
  for (const auto &role : front::ColumnRoles())
    if (role.first == field.key) return true;
  return false;
}

QString XErrorToolTip() {
  return QObject::tr("For point-to-point energy scatter. A common calibration offset of a whole data set is an energy "
                     "shift; beam spread and target thickness are experimental effects.");
}

namespace {

bool ColumnsParts(const std::string &kind, const std::string &key, const QString &columns, front::ValueParts &parts) {
  std::string why;
  return !columns.trimmed().isEmpty() && front::ParseFieldValue(kind, key, S(columns), "", parts, why) && !parts.fromFile;
}

}  // namespace

QString XErrorColumns(const std::string &kind, const std::string &key, const QString &columns, const QString &role, const QString &unit) {
  front::ValueParts parts;
  if (!ColumnsParts(kind, key, columns, parts)) return columns;
  bool found = false;
  for (auto &c : parts.columns)
    if (Q(c.first) == role) {
      if (Q(c.second) == unit) return columns;
      c.second = S(unit);
      found = true;
    }
  if (!found) {
    while (parts.columns.size() < 4) parts.columns.push_back({"_", ""});
    parts.columns.push_back({S(role), S(unit)});
  }
  return Q(front::FieldValueText(kind, key, parts));
}

QString XErrorColumnUnit(const std::string &kind, const std::string &key, const QString &columns, const QString &role) {
  front::ValueParts parts;
  if (!ColumnsParts(kind, key, columns, parts)) return QString();
  for (const auto &c : parts.columns)
    if (Q(c.first) == role) return Q(c.second);
  return QString();
}

void LinkXErrorColumns(FieldEditor *xError, FieldEditor *columns, const std::string &kind) {
  XErrorEditor *x = xError ? qobject_cast<XErrorEditor *>(xError->piece()) : nullptr;
  if (!x || !columns) return;
  const QString role = Q(xError->field().key), key = Q(columns->field().key);
  x->setColumnUnit(XErrorColumnUnit(kind, S(key), columns->text(), role));
  QObject::connect(xError, &FieldEditor::changed, x, [x, xError, columns, kind, role, key]() {
    if (xError->textMode() || x->source() != "column") return;
    const QString now = columns->text(), wanted = XErrorColumns(kind, S(key), now, role, x->columnUnit());
    if (wanted != now) columns->replaceText(wanted);
  });
}
