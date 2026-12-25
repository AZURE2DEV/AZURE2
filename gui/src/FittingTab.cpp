#include "FittingTab.h"
#include "Notation.h"
#include "ExpertMode.h"

#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QFile>
#include <QFileInfo>
#include <QHeaderView>
#include <QMessageBox>
#include <QPushButton>
#include <QRegularExpression>
#include <QTableWidget>
#include <algorithm>
#include <cmath>
#include <QDir>
#include <QFileDialog>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QSpinBox>
#include <QTabWidget>
#include <QToolButton>
#include <QTemporaryDir>
#include <QVBoxLayout>
#include <QDateTime>

#include "SectionTextPanel.h"

#include <map>

FittingTab::FittingTab(ProjectHolder *holder, QWidget *parent) : QWidget(parent), holder_(holder) {
  fitter_ = new QComboBox;
  fitter_->setObjectName("fitterCombo");
  for (const azure2::front::Fitter &f : azure2::front::Fitters()) {
    fitter_->addItem(QString::fromStdString(f.name), QString::fromStdString(f.option));
    fitter_->setItemData(fitter_->count() - 1, QString::fromStdString(f.doc), Qt::ToolTipRole);
  }
  // the program's own choice without a switch (the row with no option: MIGRAD), not the table's first row
  fitter_->setCurrentIndex(std::max(0, fitter_->findData(QString())));
  maxCalls_ = new QSpinBox;
  maxCalls_->setRange(0, 1000000000);
  maxCalls_->setSpecialValueText(tr("none"));
  maxCalls_->setToolTip(tr("The fit's call limit (--max-calls); a fit stopped by it ends at the lowest objective seen."));
  refreeze_ = new QSpinBox;
  refreeze_->setRange(0, 1000);
  refreeze_->setSpecialValueText(tr("none"));
  refreeze_->setToolTip(tr("Refit up to N times with relvector covariance terms re-frozen at the fitted parameters "
                           "(--refreeze-covariance)."));
  expert_ = expert::Enabled();
  QFormLayout *fitForm = new QFormLayout;
  fitForm_ = fitForm;
  fitForm->addRow(tr("Minimizer:"), fitter_);
  fitForm->addRow(tr("Call limit:"), maxCalls_);
  fitForm->addRow(tr("Covariance refreeze passes:"), refreeze_);
  QGroupBox *fitBox = new QGroupBox(tr("Fit"));
  fitBox->setLayout(fitForm);

  priorCovariance_ = new QLineEdit;
  priorCovariance_->setObjectName("priorCovariance");
  priorCovariance_->setPlaceholderText(tr("none"));
  priorCovariance_->setToolTip(tr("The prior parameter covariance file, relative to the project: a correlated Gaussian prior on named parameters."));
  QToolButton *browse = new QToolButton;
  browse->setText("...");
  connect(browse, &QToolButton::clicked, this, [this]() {
    const QString f = QFileDialog::getOpenFileName(this, tr("Prior covariance file"), holder_->directory());
    if (!f.isEmpty()) priorCovariance_->setText(QDir(holder_->directory()).relativeFilePath(f));
  });
  QHBoxLayout *priorRow = new QHBoxLayout;
  priorRow->addWidget(priorCovariance_, 1);
  priorRow->addWidget(browse);
  QVBoxLayout *priorLayout = new QVBoxLayout;
  QFormLayout *priorForm = new QFormLayout;
  priorForm->addRow(tr("Prior covariance file:"), priorRow);
  priorLayout->addLayout(priorForm);
  QGroupBox *priorBox = new QGroupBox(tr("Priors"));
  priorBox->setLayout(priorLayout);
  // where a single parameter's prior is written: the box's tip, not a paragraph (qt_gui.md section 19.6)
  priorBox->setToolTip(tr("A Gaussian prior on one parameter is written on the parameter's own field: \"norm 1 fit "
                          "prior 1 0.05\" on a data set, \"areal_density ... fit prior ...\" on a target, an energy "
                          "scale's or a normalization record's value.  Nuisance parameters are the fields written "
                          "\"fit\"."));
  priorBox_ = priorBox;

  parameterSettings_ = new SectionTextPanel(
      holder, "parameterSettings",
      tr("Parameter settings: per parameter, by its name, the limits and whether it is fixed, "
         "overriding the levels' and records' flags."));
  mcmc_ = new SectionTextPanel(holder, "mcmc",
                               tr("The sampler's priors and settings, read by the command mcmc where the build "
                                  "has the sampler."));
  // the parameter table
  table_ = new QTableWidget(0, 13);
  table_->setObjectName("parameterTable");
  table_->setHorizontalHeaderLabels({tr("Name"), tr("Kind"), tr("Start"), tr("Fixed"), tr("Lower Limit"),
                                     tr("Upper Limit"), tr("Prior"), tr("Prior Centre"), tr("Prior Sigma"),
                                     tr("Fitted"), tr("Fit Error"), tr("MINOS - / +"), tr("Parameter")});
  // the parameter in words first, then its name as param.sav and the parameter settings write it
  table_->horizontalHeader()->moveSection(12, 0);
  table_->horizontalHeaderItem(12)->setToolTip(tr("The parameter in words; its tip gives its name in param.sav and the "
                                                  "parameter settings."));
  table_->horizontalHeaderItem(11)->setToolTip(tr("The MINOS interval of the last run of the command minos "
                                                  "(param.errors): the lower and the upper error."));
  table_->setColumnHidden(11, true);  // shown when a MINOS run wrote its errors
  // the Parameter label says what the Name and Kind say; the name stays in its tip (and in the hidden column the
  // table's code reads)
  table_->setColumnHidden(0, true);
  table_->setColumnHidden(1, true);
  table_->horizontalHeader()->setSectionResizeMode(QHeaderView::Interactive);
  table_->horizontalHeader()->setStretchLastSection(true);
  table_->verticalHeader()->setVisible(false);
  table_->setToolTip(tr("Every parameter of a fit as the engine sets it up.  Start, Fitted and Fit Error are in the "
                        "fit's units (as param.sav: a width as its reduced-width amplitude, MeV^1/2).  Limits and "
                        "the prior are the parameter's row of the parameter settings: a level width's in eV (partial "
                        "width), converted by the engine; empty limits: none.  Fixed or free is set where the "
                        "parameter is written (the Levels tab, a record's 'fixed'/'fit')."));
  connect(table_, &QTableWidget::itemChanged, this, [this](QTableWidgetItem *item) {
    if (filling_ || item->column() < 4 || item->column() > 8) return;
    QString why;
    if (!applyRow(item->row(), why)) QMessageBox::warning(this, tr("Parameter settings"), why);
  });
  tableNote_ = new QLabel(tr("Read the parameters to fill the table (the project is saved first)."));
  tableNote_->setObjectName("parameterNote");
  tableNote_->setWordWrap(true);
  QPushButton *read = new QPushButton(tr("&Read Parameters"));
  read->setObjectName("readParameters");
  read->setToolTip(tr("Save the project and set up a session of it to list its parameters."));
  connect(read, &QPushButton::clicked, this, &FittingTab::parametersRequested);
  QPushButton *fitted = new QPushButton(tr("Show &Fitted Values"));
  fitted->setObjectName("showFitted");
  fittedButton_ = fitted;
  fitted->setToolTip(tr("The values and errors of the last fit's param.sav, beside the start values."));
  connect(fitted, &QPushButton::clicked, this, [this]() {
    QString why;
    if (!readFitted(fittedFile(), why)) QMessageBox::warning(this, tr("Fitted values"), why);
  });
  // the fit's values into the project's levels and records (Save keeps them): front::WriteFittedValues, the
  // implementation pyazr's save_fit uses (qt_gui.md section 21)
  QPushButton *take = new QPushButton(tr("&Take the Fitted Values as the New Start"));
  take->setObjectName("writeFitted");
  takeButton_ = take;
  connect(take, &QPushButton::clicked, this, &FittingTab::writeFittedRequested);
  // the earlier way, without a change of the project: the next run started from a copy of param.sav (expert view)
  QPushButton *start = new QPushButton(tr("Start the Next Run from param.sav"));
  start->setObjectName("takeFitted");
  startButton_ = start;
  connect(start, &QPushButton::clicked, this, [this]() {
    QString why;
    if (!takeFittedAsStart(fittedFile(), why)) QMessageBox::warning(this, tr("New start"), why);
  });
  QHBoxLayout *tableButtons = new QHBoxLayout;
  tableButtons->addWidget(read);
  tableButtons->addWidget(fitted);
  tableButtons->addWidget(take);
  tableButtons->addWidget(start);
  tableButtons->addStretch(1);
  QWidget *tablePage = new QWidget;
  QVBoxLayout *tableLayout = new QVBoxLayout(tablePage);
  tableLayout->addLayout(tableButtons);
  tableLayout->addWidget(table_, 1);
  tableLayout->addWidget(tableNote_);

  QTabWidget *texts = new QTabWidget;
  pages_ = texts;
  texts->setObjectName("fittingPages");
  texts->addTab(tablePage, tr("Parameters"));
  texts->addTab(parameterSettings_, tr("Parameter Settings (text)"));
  texts->addTab(mcmc_, tr("Sampler (MCMC)"));

  QHBoxLayout *top = new QHBoxLayout;
  top->addWidget(fitBox);
  top->addWidget(priorBox, 1);
  QVBoxLayout *layout = new QVBoxLayout(this);
  layout->addLayout(top);
  layout->addWidget(texts, 1);
  connect(holder_, &ProjectHolder::opened, this, &FittingTab::reload);
  // a row of the Parameters table writes <parameterSettings>: its text page shown at once in standard view (a hidden
  // page must never hold lines in effect)
  connect(holder_, &ProjectHolder::sectionEdited, this, [this](const QString &s) {
    if (s == "parameterSettings" || s == "mcmc" || s == "config") updateExpertRows();
  });
  reload();
}

void FittingTab::reload() {
  priorCovariance_->setText(holder_->configValue("priorCovariance"));
  // another project: the table of the one before is not this project's
  table_->setRowCount(0);
  table_->setColumnHidden(11, true);
  tableNote_->setText(tr("Read the parameters to fill the table (the project is saved first)."));
  updateExpertRows();
  updateFittedButtons();
}

void FittingTab::updateFittedButtons() {
  const bool have = QFileInfo::exists(fittedFile());
  const QString none = tr("No fit has written %1 yet.").arg(QFileInfo(fittedFile()).fileName());
  fittedButton_->setEnabled(have);
  takeButton_->setEnabled(have);
  startButton_->setEnabled(have);
  fittedButton_->setToolTip(have ? tr("The values and errors of the last fit's param.sav, beside the start values.") : none);
  takeButton_->setToolTip(have ? tr("Write the last fit's values into the levels and records (Save keeps them)") : none);
  startButton_->setToolTip(have ? tr("Copy param.sav beside the project and start the next run from it "
                                     "(--parameter-file); the project is not changed")
                                : none);
}

void FittingTab::setRunning(bool running) { running_ = running; }

void FittingTab::showEvent(QShowEvent *event) {
  QWidget::showEvent(event);
  updateFittedButtons();
  // the table filled on its own when the project on disk is what the window holds (nothing to save first) and no run
  // goes on; what the set-up writes goes to a scratch folder, not into the outputs a run may be writing
  if (table_->rowCount() > 0 || running_ || holder_->project().Modified() || !QFileInfo::exists(holder_->path())) return;
  QTemporaryDir scratch;
  QString why;
  if (scratch.isValid() && readParameters(holder_->path(), why, scratch.path()) && QFileInfo::exists(fittedFile()))
    readFitted(fittedFile(), why);
}

void FittingTab::runEnded(const QString &command, int exitCode) {
  updateFittedButtons();
  if (exitCode != 0 || (command != "fit" && command != "minos")) return;
  QString why;
  if (table_->rowCount() > 0) readFitted(fittedFile(), why);  // the new fit's values beside the start
}

void FittingTab::setExpertMode(bool on) {
  expert_ = on;
  updateExpertRows();
}

void FittingTab::updateExpertRows() {
  auto row = [this](QWidget *field, bool shown) {
    field->setVisible(shown);
    if (QWidget *label = fitForm_->labelForField(field)) label->setVisible(shown);
  };
  row(maxCalls_, expert_ || maxCalls_->value() > 0);
  row(refreeze_, expert_ || refreeze_->value() > 0);
  priorBox_->setVisible(expert_ || !priorCovariance_->text().trimmed().isEmpty());
  // a text page with lines other than comments is in effect: shown in either view
  auto inUse = [this](const QString &section) {
    for (const QString &line : holder_->sectionBody(section)) {
      const QString t = line.trimmed();
      if (!t.isEmpty() && !t.startsWith('#')) return true;
    }
    return false;
  };
  startButton_->setVisible(expert_);
  pages_->setTabVisible(pages_->indexOf(parameterSettings_), expert_ || inUse("parameterSettings"));
  pages_->setTabVisible(pages_->indexOf(mcmc_), expert_ || inUse("mcmc"));
}

QStringList FittingTab::programOptions(const QString &command) const {
  QStringList out;
  if (command != "fit" && command != "minos") return out;
  const QString option = fitter_->currentData().toString();
  if (!option.isEmpty()) out << option;
  if (maxCalls_->value() > 0) out << QString("--max-calls=%1").arg(maxCalls_->value());
  if (refreeze_->value() > 0) out << QString("--refreeze-covariance=%1").arg(refreeze_->value());
  return out;
}

bool FittingTab::apply(QString &why) {
  parameterSettings_->apply();
  mcmc_->apply();
  const QString value = priorCovariance_->text().trimmed();
  if (value == holder_->configValue("priorCovariance")) return true;
  return holder_->setConfig("priorCovariance", value, why, value.isEmpty());
}

namespace {

QTableWidgetItem *Fixed(const QString &text) {
  QTableWidgetItem *i = new QTableWidgetItem(text);
  i->setFlags(i->flags() & ~Qt::ItemIsEditable);
  return i;
}

QString Num(double v) { return std::isfinite(v) ? QString::number(v, 'g', 8) : QString(); }

/// A parameter in words for the table's first column: "E: 1/2⁻ at 2.3682 MeV", "Γ: 1/2⁻ at 2.3682 MeV, p+12C, l = 1",
/// "Normalization of artemov"; the engine's name (as param.sav writes it) stays in the Name column.
QString Readable(const azure2::front::Parameter &p, const std::map<int, QString> &pairs) {
  QString d = QString::fromStdString(p.description);
  // the J^pi as the Levels tab writes it (1/2⁻), and the pair by its label instead of its key
  static const QRegularExpression jpi("^(\\d+(?:/2)?)([+-])");
  if (const QRegularExpressionMatch j = jpi.match(d); j.hasMatch())
    d.replace(0, j.capturedLength(), j.captured(1) + (j.captured(2) == "+" ? QString::fromUtf8("\u207A") : QString::fromUtf8("\u207B")));
  static const QRegularExpression pair("pair (\\d+)");
  const QRegularExpressionMatch m = pair.match(d);
  if (m.hasMatch() && pairs.count(m.captured(1).toInt()))  // p+12C as p+¹²C, g+13N as γ+¹³N
    d.replace(m.capturedStart(), m.capturedLength(), notation::Nuclides(pairs.at(m.captured(1).toInt())));
  d.replace(", l = ", QString::fromUtf8(", \u2113 = "));  // the orbital angular momentum as ℓ
  if (p.kind == "energy" && !d.isEmpty()) return QString::fromUtf8("E: ") + d;
  if ((p.kind == "width" || p.kind == "gamma") && !d.isEmpty()) return QString::fromUtf8("\u0393: ") + d;
  static const std::map<std::string, QString> words = {{"norm", "Normalization"},      {"shift", "Energy shift"},
                                                       {"shift_sqrt", QString::fromUtf8("Energy shift (\u221AE)")},
                                                       {"shift_fn", "Energy-scale parameter"},
                                                       {"abundance", "Abundance"},       {"screening", "Screening potential"},
                                                       {"density", "Areal density"},     {"thickness", "Thickness"},
                                                       {"doppler", "Doppler temperature"},
                                                       {"angle_shift", "Angle offset"},
                                                       {"thickness_spread", "Thickness spread"}};
  const QString name = QString::fromStdString(p.name);
  const auto w = words.find(p.kind);
  const QString word = w != words.end() ? w->second : QString::fromStdString(p.kind);
  const int dot = name.lastIndexOf('.');
  // an energy scale's function parameter by its symbol (G.a0: "Energy-scale parameter a₀ of G")
  if (dot > 0 && p.kind == "shift_fn") return word + " " + notation::Plain("a_" + name.mid(dot + 2)) + " of " + name.left(dot);
  if (dot > 0) return word + " of " + name.left(dot);
  return d.isEmpty() ? word + " (" + name + ")" : word + ": " + d;
}

}  // namespace

QString FittingTab::fittedFile() const {
  return QDir(QDir(holder_->directory()).filePath(holder_->configValue("output_dir"))).filePath("param.sav");
}

bool FittingTab::readParameters(const QString &projectFile, QString &why, const QString &scratch) {
  std::vector<azure2::front::Parameter> params;
  std::string reason;
  QApplication::setOverrideCursor(Qt::WaitCursor);
  const bool ok = scratch.isEmpty()
                      ? azure2::front::ReadParameters(projectFile.toStdString(), params, reason)
                      : azure2::front::ReadParameters(projectFile.toStdString(), scratch.toStdString(), params, reason);
  QApplication::restoreOverrideCursor();
  if (!ok) {
    why = QString::fromStdString(reason);
    tableNote_->setText(why);
    return false;
  }
  std::map<int, QString> pairs;
  for (const azure2::front::PairChoice &c : azure2::front::Pairs(holder_->project()))
    pairs[c.key] = QString::fromStdString(c.label);
  std::map<std::string, azure2::front::ParameterSetting> settings;
  for (const azure2::front::ParameterSetting &r : azure2::front::ParameterSettings(holder_->project())) settings[r.name] = r;
  filling_ = true;
  table_->setRowCount(0);
  int free = 0;
  for (const azure2::front::Parameter &p : params) {
    const int row = table_->rowCount();
    table_->insertRow(row);
    table_->setItem(row, 0, Fixed(QString::fromStdString(p.name)));
    table_->setItem(row, 1, Fixed(QString::fromStdString(p.kind)));
    QTableWidgetItem *start = Fixed(Num(p.value));
    start->setToolTip(QString::fromStdString(p.unit));
    table_->setItem(row, 2, start);
    table_->setItem(row, 3, Fixed(p.fixed ? tr("fixed") : tr("free")));
    free += !p.fixed;
    const auto s = settings.find(p.name);
    const bool has = s != settings.end();
    const bool limits = has && (s->second.lower != 0 || s->second.upper != 0);
    QTableWidgetItem *lower = new QTableWidgetItem(limits ? Num(s->second.lower) : QString());
    QTableWidgetItem *upper = new QTableWidgetItem(limits ? Num(s->second.upper) : QString());
    const QString now = tr("the fit's limits now (fit units): %1 .. %2")
                            .arg(std::isfinite(p.lower) ? Num(p.lower) : tr("none"),
                                 std::isfinite(p.upper) ? Num(p.upper) : tr("none"));
    lower->setToolTip(now);
    upper->setToolTip(now);
    table_->setItem(row, 4, lower);
    table_->setItem(row, 5, upper);
    QTableWidgetItem *prior = new QTableWidgetItem;
    prior->setFlags((prior->flags() | Qt::ItemIsUserCheckable) & ~Qt::ItemIsEditable);
    prior->setCheckState(has && s->second.nuisance ? Qt::Checked : Qt::Unchecked);
    table_->setItem(row, 6, prior);
    table_->setItem(row, 7, new QTableWidgetItem(has && s->second.nuisance ? Num(s->second.nominal) : QString()));
    table_->setItem(row, 8, new QTableWidgetItem(has && s->second.nuisance ? Num(s->second.error) : QString()));
    table_->setItem(row, 9, Fixed(QString()));
    table_->setItem(row, 10, Fixed(QString()));
    table_->setItem(row, 11, Fixed(QString()));
    QTableWidgetItem *words = Fixed(Readable(p, pairs));
    words->setToolTip(tr("%1 (%2): its name in param.sav and the parameter settings")
                          .arg(QString::fromStdString(p.name), QString::fromStdString(p.kind)));
    table_->setItem(row, 12, words);
    if (!p.description.empty()) table_->item(row, 0)->setToolTip(QString::fromStdString(p.description));
  }
  table_->setColumnHidden(11, true);
  filling_ = false;
  table_->resizeColumnsToContents();
  tableNote_->setText(tr("%1 parameters, %2 free.  Limits and prior: the parameter's row of the parameter settings (a level "
                         "width's in eV); they apply to free parameters.")
                          .arg(params.size())
                          .arg(free));
  return true;
}

bool FittingTab::readFitted(const QString &file, QString &why) {
  std::vector<azure2::front::ParameterValue> values;
  std::string reason;
  if (!azure2::front::ReadParameterFile(file.toStdString(), values, reason)) {
    why = QString::fromStdString(reason) + tr(" (no fit has written it yet)");
    return false;
  }
  // MINOS's interval when the run that wrote param.sav was a MINOS run (its param.errors written with it, not older)
  std::vector<azure2::front::ParameterInterval> minos;
  const QFileInfo sav(file), errors(sav.dir().filePath("param.errors"));
  if (errors.exists() && errors.lastModified().secsTo(sav.lastModified()) <= 60) {
    std::string ignored;
    azure2::front::ReadParameterErrors(errors.absoluteFilePath().toStdString(), minos, ignored);
  }
  filling_ = true;
  int shown = 0, intervals = 0;
  for (int row = 0; row < table_->rowCount(); row++) table_->item(row, 11)->setText(QString());
  for (const azure2::front::ParameterValue &v : values)
    for (int row = 0; row < table_->rowCount(); row++)
      if (table_->item(row, 0)->text().toStdString() == v.name) {
        // a fixed parameter's third column is its step, not an error: not shown as one
        const bool fixed = table_->item(row, 3)->text() == tr("fixed");
        table_->item(row, 9)->setText(Num(v.value));
        table_->item(row, 10)->setText(fixed ? QString() : Num(v.error));
        shown++;
      }
  for (const azure2::front::ParameterInterval &m : minos)
    for (int row = 0; row < table_->rowCount(); row++)
      if (table_->item(row, 0)->text().toStdString() == m.name && table_->item(row, 3)->text() != tr("fixed")) {
        table_->item(row, 11)->setText(QString("-%1 / +%2").arg(Num(m.lower), Num(m.upper)));
        intervals++;
      }
  filling_ = false;
  table_->setColumnHidden(11, intervals == 0);
  table_->resizeColumnsToContents();
  tableNote_->setText(tr("%1 fitted values of %2 beside the start values%3.")
                          .arg(shown)
                          .arg(file)
                          .arg(intervals ? tr("; MINOS intervals of %1 parameters").arg(intervals) : QString()));
  return true;
}

bool FittingTab::takeFittedAsStart(const QString &fitted, QString &why) {
  if (!QFileInfo::exists(fitted)) {
    why = tr("%1: no fit has written it yet").arg(fitted);
    return false;
  }
  const QFileInfo project(holder_->path());
  const QString start = project.dir().filePath(project.completeBaseName() + ".start.sav");
  QFile::remove(start);
  if (!QFile::copy(fitted, start)) {
    why = tr("cannot write %1").arg(start);
    return false;
  }
  emit startFileChosen(start);
  tableNote_->setText(tr("The next run starts from %1 (--parameter-file).").arg(start));
  return true;
}

bool FittingTab::applyRow(int row, QString &why) {
  if (row < 0 || row >= table_->rowCount()) return false;
  auto number = [this, row](int column, bool &ok) {
    const QString t = table_->item(row, column)->text().trimmed();
    ok = true;
    if (t.isEmpty()) return 0.0;
    return t.toDouble(&ok);
  };
  bool okLow, okHigh, okCentre, okSigma;
  azure2::front::ParameterSetting s;
  s.name = table_->item(row, 0)->text().toStdString();
  s.lower = number(4, okLow);
  s.upper = number(5, okHigh);
  s.nuisance = table_->item(row, 6)->checkState() == Qt::Checked;
  s.nominal = number(7, okCentre);
  s.error = number(8, okSigma);
  if (!okLow || !okHigh || !okCentre || !okSigma) {
    why = tr("%1: a limit or a prior number does not read as a number").arg(QString::fromStdString(s.name));
    return false;
  }
  const QString kind = table_->item(row, 1)->text();
  s.category = kind == "energy" || kind == "width" ? "level" : kind.toStdString();
  const bool empty = s.lower == 0 && s.upper == 0 && !s.nuisance;
  std::string reason;
  if (!azure2::front::SetParameterSetting(holder_->project(), s, reason, empty)) {
    why = QString::fromStdString(reason);
    return false;
  }
  emit holder_->sectionEdited("parameterSettings");
  parameterSettings_->reload();
  return true;
}
