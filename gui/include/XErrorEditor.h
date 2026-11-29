#ifndef XERROREDITOR_H
#define XERROREDITOR_H

#include <QString>

#include "ValueEditor.h"

QT_BEGIN_NAMESPACE
class QComboBox;
class QLabel;
class QLineEdit;
QT_END_NAMESPACE

/*!
 * The x error of a data set (its field energy_error: sigma_E per point, added to the y error as an effective
 * variance; docs/upgrade/qt_gui.md section 11) as one row: a drop-down none / file column / constant / percent, then
 * the number and, for a constant, its energy unit.  "none" leaves the field out.  The choices are the schema's
 * alternatives (the facade's ValueInfo); "file column" reads sigma_E from the data file's column whose role is named
 * like the field (energy_error[<unit>]): the unit drop-down then gives that column's unit, and the records panel keeps
 * the record's columns holding such a role (XErrorColumns).  One tooltip, XErrorToolTip(), for the whole row.
 */
class XErrorEditor : public PieceEditor {
  Q_OBJECT
 public:
  XErrorEditor(const azure2::front::ValueInfo &info, QWidget *parent = nullptr);
  bool set(const azure2::front::ValueParts &parts) override;
  azure2::front::ValueParts get() const override;
  bool isEmpty() const override;
  /// The alternative chosen: its keyword ("" for none).
  QString source() const;
  /// Choose an alternative by its keyword ("" none) as the user would: an edit.
  void chooseSource(const QString &keyword);
  /// The value's number and unit as the user types them: an edit.
  void typeValue(const QString &number, const QString &unit = QString());
  /// With "file column": the unit of the column (the unit drop-down).
  QString columnUnit() const;
  void setColumnUnit(const QString &unit);
  QComboBox *sourceCombo() const { return source_; }

 private:
  void showSource();
  azure2::front::ValueInfo info_;
  QComboBox *source_;
  QLineEdit *value_;
  QComboBox *unit_;
  QLabel *percent_;
};

/// Whether `field` is a data set's x error: a structured field named like a column role of the data files
/// (front::ColumnRoles), whose alternative "column" reads that column.
bool IsXErrorField(const azure2::front::FieldInfo &field);
/// The one tooltip of the x error's row.
QString XErrorToolTip();
/// The columns text `columns` (field `key`) of a record of `kind` with a role `role[<unit>]`: the unit of an existing such role set
/// to `unit`, or the role appended (after the fourth column, "_" filling the places before); the engine's grammar
/// (front::ParseFieldValue, FieldValueText).  `columns` itself when it already holds the role in that unit, when it
/// reads the roles from the file's header, or when the parser refuses it.
QString XErrorColumns(const std::string &kind, const std::string &key, const QString &columns, const QString &role, const QString &unit);
/// Tie the x error's editor to the record's columns editor: the unit drop-down shows the unit of the columns' role,
/// and while "file column" is chosen every change makes the columns hold that role in that unit (an edit of
/// `columns`).  "none" leaves the columns as they are.
void LinkXErrorColumns(FieldEditor *xError, FieldEditor *columns, const std::string &kind);
/// The unit of the role `role` in the columns text ("" when it has none).
QString XErrorColumnUnit(const std::string &kind, const std::string &key, const QString &columns, const QString &role);

#endif
