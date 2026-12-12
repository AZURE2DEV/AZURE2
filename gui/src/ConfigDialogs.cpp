#include "ConfigDialogs.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDialogButtonBox>
#include <QFormLayout>
#include <QGroupBox>
#include <QJsonArray>
#include <QJsonDocument>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QScrollArea>
#include <QSpinBox>
#include <QVBoxLayout>

ConfigDialog::ConfigDialog(ProjectHolder *holder, const QString &title, const QStringList &groups,
                           const QStringList &exclude, QWidget *parent)
    : QDialog(parent), holder_(holder) {
  setWindowTitle(title);
  const QJsonArray table = QJsonDocument::fromJson(QByteArray::fromStdString(azure2::front::ConfigTableJson())).array();
  QMap<QString, QFormLayout *> forms;
  QStringList order;
  QWidget *host = new QWidget;
  QVBoxLayout *hostLayout = new QVBoxLayout(host);
  for (const QJsonValue &v : table) {
    const QJsonObject row = v.toObject();
    const QString name = row["name"].toString(), group = row["group"].toString(), kind = row["kind"].toString();
    if (kind == "version") continue;  // the file's format: written by the converter, not edited
    if (!groups.isEmpty() && !groups.contains(group)) continue;
    if (groups.isEmpty() && exclude.contains(group)) continue;
    if (!forms.contains(group)) {
      QGroupBox *box = new QGroupBox(group);
      forms.insert(group, new QFormLayout(box));
      hostLayout->addWidget(box);
    }
    const bool option = row["option"].toBool();
    const bool absent = holder_->configValue(name, "\x01") == "\x01";
    QString value = holder_->configValue(name);
    QWidget *editor = nullptr;
    if (kind == "bool") {
      QCheckBox *box = new QCheckBox;
      bool on = option ? row["default"].toBool() : false;
      if (!absent) on = value == "1" || value == "true";
      box->setChecked(on);
      value = on ? "1" : "0";
      editor = box;
    } else if (kind == "word") {
      QComboBox *combo = new QComboBox;
      for (const QJsonValue &w : row["values"].toArray()) combo->addItem(w.toString());
      combo->setCurrentText(value);
      editor = combo;
    } else if (kind == "int") {
      QSpinBox *spin = new QSpinBox;
      spin->setRange(row["minimum"].toInt(), 1000000);
      spin->setValue(absent ? row["minimum"].toInt() : value.toInt());
      value = QString::number(spin->value());
      editor = spin;
    } else {
      QLineEdit *edit = new QLineEdit(value);
      editor = edit;
    }
    QString tip = "<b>" + name + "</b>: " + row["doc"].toString().toHtmlEscaped();
    if (!row["absent"].toString().isEmpty()) tip += "<br>Without the entry: " + row["absent"].toString().toHtmlEscaped();
    if (option) tip += QString("<br>Also the program's flag %1 / %2 and pyazr's keyword %3.")
                           .arg(row["flag"].toString(), row["negation"].toString(), name);
    if (name == "transform")
      tip += tr("<br><b>On</b> (the usual): the level energies, widths and ANCs of the Levels tab are the observed ones, "
                "turned at start into the amplitudes of the level parametrization chosen above (Brune, Park or "
                "formal), the external capture subtracted from the photon widths.<br><b>Off</b>: the values of the "
                "Levels tab are taken as those amplitudes as they stand (reduced width amplitudes, MeV^1/2), in any "
                "parametrization.");
    editor->setToolTip(tip);
    editor->setObjectName("config_" + name);
    QLabel *label = new QLabel(row["title"].toString().isEmpty() ? name : row["title"].toString());
    label->setToolTip(tip);
    editors_.insert(name, editor);
    initial_.insert(name, absent ? QString("\x01") + value : value);
    rows_.insert(name, row);
    // use_brune and use_park are one choice of three (Park needs Brune): one drop-down in use_brune's row, the two
    // check boxes kept unseen as the entries it writes
    if (name == "use_park" && basisForm_ == forms.value(group)) {
      editor->setParent(this);
      editor->hide();
      label->deleteLater();
      addBasisRow(forms.value(group));
      basisForm_ = nullptr;
      continue;
    }
    if (name == "use_brune") {
      editor->setParent(this);
      editor->hide();
      label->deleteLater();
      basisForm_ = forms.value(group);
      basisRow_ = forms.value(group)->rowCount();
      continue;
    }
    forms.value(group)->addRow(label, editor);
  }
  // the Reich-Moore capture is computed with constant boundary conditions only: its box with the formal choice only
  if (QCheckBox *rmc = qobject_cast<QCheckBox *>(editors_.value("use_rmc")); rmc && basisCombo_) {
    auto follow = [this, rmc]() {
      const bool formal = basisCombo_->currentData().toString() == "formal";
      if (!formal) rmc->setChecked(false);
      rmc->setEnabled(formal);
      rmc->setToolTip(formal ? rows_.value("use_rmc")["doc"].toString()
                             : tr("The Reich-Moore capture needs the formal level parametrization (constant boundary "
                                  "conditions): choose Formal above."));
    };
    connect(basisCombo_, qOverload<int>(&QComboBox::currentIndexChanged), this, follow);
    follow();
  }
  // use_brune without use_park (a group filter): its own check box after all
  if (basisForm_) {
    editors_.value("use_brune")->show();
    basisForm_->insertRow(basisRow_, rows_.value("use_brune")["title"].toString(), editors_.value("use_brune"));
  }
  hostLayout->addStretch(1);
  QScrollArea *scroll = new QScrollArea;
  scroll->setWidgetResizable(true);
  scroll->setWidget(host);
  QDialogButtonBox *buttons = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  connect(buttons, &QDialogButtonBox::accepted, this, &ConfigDialog::accept);
  connect(buttons, &QDialogButtonBox::rejected, this, &ConfigDialog::reject);
  QVBoxLayout *layout = new QVBoxLayout(this);
  layout->addWidget(scroll, 1);
  machine_ = new QFormLayout;
  layout->addLayout(machine_);
  layout->addWidget(buttons);
  resize(640, 520);
}

void ConfigDialog::addBasisRow(QFormLayout *form) {
  QCheckBox *brune = qobject_cast<QCheckBox *>(editors_.value("use_brune"));
  QCheckBox *park = qobject_cast<QCheckBox *>(editors_.value("use_park"));
  if (!brune || !park) return;
  QComboBox *combo = new QComboBox;
  combo->setObjectName("config_basis");
  combo->addItem(tr("Brune"), "brune");
  combo->addItem(tr("Park"), "park");
  combo->addItem(tr("Formal (Lane-Thomas)"), "formal");
  combo->setCurrentIndex(!brune->isChecked() ? 2 : park->isChecked() ? 1 : 0);
  basisCombo_ = combo;
  combo->setToolTip(tr("<b>The level parametrization</b> (use_brune, use_park):<br>"
                       "<b>Brune</b>: Brune's alternative level matrix; the level energies and widths are the observed "
                       "ones (use_brune 1, use_park 0; the default).<br>"
                       "<b>Park</b>: Brune's, with the fit's amplitudes the observed reduced width amplitudes "
                       "(T.-S. Park, PRC 104, 064612) (use_brune 1, use_park 1).<br>"
                       "<b>Formal</b>: Lane and Thomas's constant boundary conditions (use_brune 0, use_park 0).<br>"
                       "Also the program's flags --use-brune / --no-brune, --use-park."));
  connect(combo, qOverload<int>(&QComboBox::currentIndexChanged), this, [brune, park, combo]() {
    const QString basis = combo->currentData().toString();
    brune->setChecked(basis != "formal");
    park->setChecked(basis == "park");
  });
  QLabel *label = new QLabel(tr("Level parametrization"));
  label->setToolTip(combo->toolTip());
  form->insertRow(basisRow_, label, combo);
}

void ConfigDialog::addMachineRow(const QString &label, QWidget *editor) { machine_->addRow(label, editor); }

bool ConfigDialog::write(QString &why) {
  // use_park and use_rmc are written first when they go off, last otherwise: the project never holds use_park 1 with
  // use_brune 0 nor use_rmc 1 with use_brune 1, which the engine refuses
  QStringList names = editors_.keys();
  for (const QString &first : {"use_rmc", "use_park"})  // use_rmc off before use_brune on (formal to Brune), likewise
    if (QCheckBox *box = qobject_cast<QCheckBox *>(editors_.value(first)); box && !box->isChecked()) {
      names.removeAll(first);
      names.prepend(first);
    }
  for (const QString &key : names) {
    const auto it = editors_.constFind(key);
    QString value;
    if (QCheckBox *b = qobject_cast<QCheckBox *>(it.value())) value = b->isChecked() ? "1" : "0";
    else if (QComboBox *c = qobject_cast<QComboBox *>(it.value())) value = c->currentText();
    else if (QSpinBox *s = qobject_cast<QSpinBox *>(it.value())) value = QString::number(s->value());
    else if (QLineEdit *e = qobject_cast<QLineEdit *>(it.value())) value = e->text().trimmed();
    QString was = initial_.value(it.key());
    const bool absent = was.startsWith(QChar(1));
    if (absent) was = was.mid(1);
    if (value == was) continue;  // unchanged: the file keeps its line, or keeps having none
    if (absent && value.isEmpty()) continue;
    if (!holder_->setConfig(it.key(), value, why, value.isEmpty() && rows_.value(it.key())["kind"].toString() == "path")) {
      why = it.key() + ": " + why;
      return false;
    }
  }
  return true;
}

void ConfigDialog::accept() {
  QString why;
  if (!write(why)) {
    QMessageBox::warning(this, tr("Not written"), why);
    return;
  }
  QDialog::accept();
}
