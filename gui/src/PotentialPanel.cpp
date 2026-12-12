// The Potential panel of the Particle Pairs tab (PotentialPanel.h, docs/upgrade/qt_gui.md section 20).
#include "PotentialPanel.h"
#include "Notation.h"

#include <cmath>
#include <map>

#include <QCheckBox>
#include <QComboBox>
#include <QDialog>
#include <QDialogButtonBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QHeaderView>
#include <QLabel>
#include <QLineEdit>
#include <QMessageBox>
#include <QPushButton>
#include <QRegularExpression>
#include <QScrollArea>
#include <QSpinBox>
#include <QSplitter>
#include <QTabWidget>
#include <QTableWidget>
#include <QTimer>
#include <QVBoxLayout>

#include "ButtonSizes.h"
#include "ExpertMode.h"
#include "InfoDialog.h"
#include "PhysicsForms.h"
#include "PhysicsWorker.h"
#include "PlotWidget.h"
#include "ProjectHolder.h"
#include "RecordDialog.h"
#include "ValueEditor.h"

namespace front = azure2::front;

namespace {

const char *const kSection = "potentials";
const char *const kRed = "<font color='#b00020'>%1</font>";

QString Q(const std::string &s) { return QString::fromStdString(s); }

QString Num(double x, int digits = 6) { return QString::number(x, 'g', digits); }

QString Red(const QString &plain) { return QString(kRed).arg(plain.toHtmlEscaped()); }

QString Spin(int twoJ) { return twoJ % 2 ? QString("%1/2").arg(twoJ) : QString::number(twoJ / 2); }

/// A number typed by the user: '.' or ',' as the decimal sign (a decimal-comma locale), finite, optionally followed by
/// a unit token (kept in `unit`).  `out` is the number as the file writes it ('.'); false for anything else.
bool TypedNumber(const QString &typed, QString &out, QString *unit = nullptr) {
  const QStringList parts = typed.simplified().split(' ', Qt::SkipEmptyParts);
  if (parts.isEmpty() || parts.size() > 2 || (parts.size() == 2 && !unit)) return false;
  QString t = parts[0];
  if (t.count(',') == 1 && !t.contains('.')) t.replace(',', '.');
  bool ok = false;
  const double v = t.toDouble(&ok);
  if (!ok || !std::isfinite(v)) return false;
  out = t;
  if (unit) *unit = parts.size() == 2 ? parts[1] : QString();
  return true;
}

/// The number and unit of a field written "<number> <unit>" (coulomb_radius, matching_radius, step).
void SplitLength(const std::string &text, QString &number, QString &unit) {
  const QStringList parts = Q(text).simplified().split(' ', Qt::SkipEmptyParts);
  number = parts.value(0);
  unit = parts.value(1, "fm");
}

/// A small label for a field of the potential's row ("Depth"), its unit after the field.
QLabel *Caption(const QString &text, const QString &tip) {
  QLabel *l = new QLabel(text);
  l->setToolTip(tip);
  return l;
}

}  // namespace

PotentialPanel::PotentialPanel(ProjectHolder *holder, Hooks hooks, QWidget *parent)
    : QWidget(parent), holder_(holder), hooks_(std::move(hooks)), worker_(new PhysicsWorker(this)), debounce_(new QTimer(this)) {
  setObjectName("potentialPanel");
  expert_ = expert::Enabled();
  debounce_->setSingleShot(true);
  debounce_->setInterval(250);
  connect(debounce_, &QTimer::timeout, this, &PotentialPanel::refresh);

  // the head: the pair, on/off, the record's buttons
  title_ = new QLabel;
  title_->setTextFormat(Qt::RichText);
  title_->setToolTip(tr("The nuclear potential of the pair selected above: it gives the pair's channel functions "
                        "outside the channel radius and, wave by wave, can add its interior as a background.  \"?\" "
                        "explains the parts."));
  onCheck_ = new QCheckBox(tr("On"));
  onCheck_->setObjectName("potentialOn");
  onCheck_->setToolTip(tr("Off: the record stays in the file as comment lines and does nothing; on again gives it back "
                          "exactly as it was."));
  connect(onCheck_, &QCheckBox::toggled, this, &PotentialPanel::switchOn);
  create_ = new QPushButton(tr("Add potential"));
  create_->setObjectName("potentialCreate");
  create_->setToolTip(tr("A potential for this pair: a Woods-Saxon well (50 MeV, radius 1.25 (A1^1/3 + A2^1/3) fm, "
                         "diffuseness 0.65 fm) to edit below"));
  connect(create_, &QPushButton::clicked, this, &PotentialPanel::createPotential);
  edit_ = new QPushButton(tr("All fields..."));
  edit_->setObjectName("potentialAllFields");
  edit_->setToolTip(tr("The whole record in its form: also the spin-orbit term, the matching radius and the step"));
  connect(edit_, &QPushButton::clicked, this, &PotentialPanel::editRecord);
  QPushButton *helpButton = new QPushButton(tr("?"));
  helpButton->setObjectName("potentialHelpButton");
  helpButton->setToolTip(tr("What the modes, the poles and the tuning are"));
  connect(helpButton, &QPushButton::clicked, this, [this]() {
    InfoDialog d(helpText, this, tr("The potential of a pair"));
    d.exec();
  });
  busy_ = new QLabel;
  const int rowHeight = buttons::RowHeight(create_);
  for (QPushButton *b : {create_, edit_}) buttons::FitText(b, rowHeight);
  buttons::FitGlyph(helpButton, rowHeight);
  QHBoxLayout *head = new QHBoxLayout;
  head->addWidget(title_);
  head->addWidget(onCheck_);
  head->addStretch(1);
  head->addWidget(busy_);
  head->addWidget(create_);
  head->addWidget(edit_);
  head->addWidget(helpButton);

  // the potential itself: form, depth, geometry, Coulomb radius (and, expert, matching radius and step)
  potentialBox_ = new QWidget;
  potentialBox_->setObjectName("potentialCentral");
  QHBoxLayout *pr = new QHBoxLayout(potentialBox_);
  pr->setContentsMargins(0, 0, 0, 0);
  form_ = new QComboBox;
  form_->setObjectName("potentialForm");
  form_->addItem(tr("Woods-Saxon"), "woods_saxon");
  form_->addItem(tr("Gaussian"), "gaussian");
  form_->setItemData(0, tr("V(r) = -V0 / (1 + exp((r - R)/a))"), Qt::ToolTipRole);
  form_->setItemData(1, tr("V(r) = -V0 exp(-(r/r0)^2)"), Qt::ToolTipRole);
  form_->setToolTip(tr("The central nuclear term, in every partial wave without a depth of its own"));
  connect(form_, QOverload<int>::of(&QComboBox::activated), this, [this](int) { potentialEdited(); });
  auto edit = [this](const QString &name, int chars) {
    QLineEdit *e = new QLineEdit;
    e->setObjectName(name);
    // wide enough for a number of 12 digits (the most a number is shown with), narrower for the short ones
    e->setMinimumWidth(fontMetrics().horizontalAdvance(QString(chars, '0')) + 12);
    e->setMaximumWidth(fontMetrics().horizontalAdvance(QString(13, '0')) + 12);
    e->setSizePolicy(QSizePolicy::Preferred, QSizePolicy::Fixed);
    connect(e, &QLineEdit::editingFinished, this, &PotentialPanel::potentialEdited);
    return e;
  };
  depthC_ = edit("potentialDepth", 9);
  radiusC_ = edit("potentialRadius", 7);
  diffC_ = edit("potentialDiffuseness", 6);
  widthC_ = edit("potentialWidth", 7);
  coulombC_ = edit("potentialCoulombRadius", 7);
  matchC_ = edit("potentialMatchingRadius", 5);
  stepC_ = edit("potentialStep", 7);
  depthC_->setToolTip(tr("V0 > 0 (attractive), MeV"));
  radiusC_->setToolTip(tr("R of the Woods-Saxon term, fm"));
  diffC_->setToolTip(tr("a of the Woods-Saxon term, fm"));
  widthC_->setToolTip(tr("r0 of the Gaussian term, fm"));
  coulombC_->setToolTip(tr("R_C of the uniformly charged sphere of the Coulomb term, fm"));
  matchC_->setToolTip(tr("Beyond it the potential is the point-Coulomb one; above every channel radius of the pair "
                         "(default 15 fm)"));
  stepC_->setToolTip(tr("The step of the radial integration (default 0.0275 fm)"));
  auto add = [pr](QList<QWidget *> &group, const QString &label, const QString &tip, QLineEdit *e, const QString &unit) {
    QLabel *l = Caption(label, tip), *u = new QLabel(unit);
    pr->addWidget(l);
    pr->addWidget(e);
    pr->addWidget(u);
    pr->addSpacing(8);
    group << l << e << u;
  };
  QList<QWidget *> always;
  pr->addWidget(form_);
  pr->addSpacing(8);
  add(always, tr("Depth"), depthC_->toolTip(), depthC_, tr("MeV"));
  add(wsWidgets_, tr("Radius"), radiusC_->toolTip(), radiusC_, tr("fm"));
  add(wsWidgets_, tr("Diffuseness"), diffC_->toolTip(), diffC_, tr("fm"));
  add(gaussWidgets_, tr("Width"), widthC_->toolTip(), widthC_, tr("fm"));
  add(always, tr("Coulomb radius"), coulombC_->toolTip(), coulombC_, tr("fm"));
  add(matchWidgets_, tr("Matching radius"), matchC_->toolTip(), matchC_, tr("fm"));
  add(stepWidgets_, tr("Step"), stepC_->toolTip(), stepC_, tr("fm"));
  spinOrbit_ = new QLabel;
  spinOrbit_->setObjectName("potentialSpinOrbit");
  pr->addWidget(spinOrbit_);
  pr->addStretch(1);

  // the waves
  waves_ = new QTableWidget(0, kColumns);
  notation::RichHeader(waves_);
  waves_->setObjectName("potentialWaves");
  waves_->setHorizontalHeaderLabels({tr("l"), tr("J"), tr("Mode"), tr("Depth (MeV)"), tr("Width (fm)"), tr("Radius (fm)"),
                                     tr("Diffuseness (fm)"), tr("B_bg"), tr("Subtract"), tr("Capture"), tr("q E1"),
                                     tr("q E2"), tr("In the calculation")});
  waves_->horizontalHeaderItem(kMode)->setToolTip(
      tr("Central: the central potential acts beyond a_c.  Exterior: a depth of its own beyond a_c.  Exterior + "
         "interior: also the potential inside a_c, as the background of the wave's R-matrix.  Point Coulomb: no "
         "nuclear potential in the channel functions; the depth gives only the bound-state shape of interior capture."));
  waves_->horizontalHeaderItem(kDepth)->setToolTip(tr("The wave's own V0 (empty: the central depth)"));
  waves_->horizontalHeaderItem(kWidth)->setToolTip(tr("The wave's own Gaussian r0 (empty: the central width)"));
  waves_->horizontalHeaderItem(kRadius)->setToolTip(tr("The wave's own Woods-Saxon R (empty: the central radius)"));
  waves_->horizontalHeaderItem(kDiffuseness)->setToolTip(tr("The wave's own Woods-Saxon a (empty: the central one)"));
  waves_->horizontalHeaderItem(kBoundary)->setToolTip(tr("B_bg, the boundary condition the background is defined with "
                                                          "(dimensionless): the split level/background depends on it"));
  waves_->horizontalHeaderItem(kSubtract)->setToolTip(tr("The node number of a box state whose pole is taken out of the "
                                                          "background: a state a level of the project stands for"));
  waves_->horizontalHeaderItem(kCapture)->setToolTip(tr("Interior direct capture of the background (needs an external "
                                                         "capture final state)"));
  waves_->horizontalHeaderItem(kChargeE1)->setToolTip(tr("An interior charge q (units of e) added to the E1 operator "
                                                          "inside a_c (needs Capture)"));
  waves_->horizontalHeaderItem(kChargeE2)->setToolTip(tr("As q E1, for the E2 operator"));
  waves_->horizontalHeaderItem(kIncluded)->setToolTip(tr("A Jπ is in the calculation only when an active level "
                                                          "carries it, or with hard-sphere scattering in every Jπ "
                                                          "(Levels tab) on"));
  waves_->verticalHeader()->setVisible(false);
  waves_->setSelectionBehavior(QAbstractItemView::SelectRows);
  waves_->setSelectionMode(QAbstractItemView::SingleSelection);
  waves_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  waves_->horizontalHeader()->setStretchLastSection(true);
  connect(waves_, &QTableWidget::itemChanged, this, [this](QTableWidgetItem *item) {
    if (!filling_) cellEdited(item->row(), item->column());
  });
  connect(waves_, &QTableWidget::currentCellChanged, this, [this](int row, int, int previous, int) {
    if (!filling_ && row != previous) schedule();
  });
  addWave_ = new QPushButton(tr("Add wave..."));
  addWave_->setToolTip(tr("A line of its own for a partial wave (l, and J when it depends on J)"));
  connect(addWave_, &QPushButton::clicked, this, &PotentialPanel::addWaveAsked);
  removeWave_ = new QPushButton(tr("Remove wave"));
  removeWave_->setToolTip(tr("The selected wave back to the central potential (its line removed)"));
  connect(removeWave_, &QPushButton::clicked, this, &PotentialPanel::removeWaveLine);
  apply_ = new QPushButton(tr("Apply"));
  apply_->setObjectName("potentialApply");
  apply_->setProperty("primary", true);
  apply_->setToolTip(tr("Write the potential into the project (also done on leaving the pair, saving and running)"));
  connect(apply_, &QPushButton::clicked, this, [this]() {
    QString why;
    if (!apply(why)) QMessageBox::warning(this, tr("Potential"), why);
  });
  revert_ = new QPushButton(tr("Revert"));
  revert_->setToolTip(tr("Drop the edits not applied"));
  connect(revert_, &QPushButton::clicked, this, &PotentialPanel::revert);
  for (QPushButton *b : {addWave_, removeWave_, apply_, revert_}) buttons::FitText(b, rowHeight);
  QHBoxLayout *waveButtons = new QHBoxLayout;
  waveButtons->addWidget(addWave_);
  waveButtons->addWidget(removeWave_);
  waveButtons->addStretch(1);
  waveButtons->addWidget(revert_);
  waveButtons->addWidget(apply_);
  messages_ = new QLabel;
  messages_->setObjectName("potentialMessages");
  messages_->setWordWrap(true);
  messages_->setTextFormat(Qt::RichText);
  messages_->setTextInteractionFlags(Qt::TextSelectableByMouse);

  // the poles of the selected wave and the levels of its J^pi
  waveTitle_ = new QLabel;
  waveTitle_->setContentsMargins(4, 0, 16, 0);
  waveTitle_->setObjectName("potentialWaveTitle");
  waveTitle_->setTextFormat(Qt::RichText);
  eMax_ = new QDoubleSpinBox;
  eMax_->setRange(0.0, 500.0);
  eMax_->setValue(30.0);
  eMax_->setSuffix(tr(" MeV"));
  eMax_->setToolTip(tr("The highest pole listed (E_c, c.m. of the pair)"));
  connect(eMax_, QOverload<double>::of(&QDoubleSpinBox::valueChanged), this, &PotentialPanel::schedule);
  poles_ = new QTableWidget(0, 6);
  notation::RichHeader(poles_);
  poles_->setObjectName("potentialPoles");
  poles_->setHorizontalHeaderLabels({tr("Nodes"), tr("E_c (MeV)"), tr("E_x (MeV)"), tr("γ² (MeV)"), tr("θ²"), tr("")});
  poles_->horizontalHeaderItem(4)->setToolTip(tr("γ_p² / γ_W², γ_W² = 3ħ²/(2μa²) (the engine's Wigner limit)"));
  poles_->verticalHeader()->setVisible(false);
  poles_->setEditTriggers(QAbstractItemView::NoEditTriggers);
  poles_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  poles_->horizontalHeader()->setStretchLastSection(true);
  levels_ = new QTableWidget(0, 5);
  notation::RichHeader(levels_);
  levels_->setObjectName("potentialLevels");
  levels_->setHorizontalHeaderLabels({tr("Level"), tr("E_x (MeV)"), tr("E_c (MeV)"), tr("Channel value"), tr("Active")});
  levels_->verticalHeader()->setVisible(false);
  levels_->setEditTriggers(QAbstractItemView::NoEditTriggers);
  levels_->horizontalHeader()->setSectionResizeMode(QHeaderView::ResizeToContents);
  levels_->horizontalHeader()->setStretchLastSection(true);
  poles_->setToolTip(tr("Poles inside a_c: the box states of the selected wave, the poles its interior brings as a "
                        "background (deep ones: the potential's forbidden states)"));
  levels_->setToolTip(tr("The project's levels of the wave's J\u03c0 with a channel of this pair and l: a level near a "
                         "pole that is not subtracted counts that state twice"));
  levels_->horizontalHeaderItem(0)->setText(tr("Level"));
  poles_->horizontalHeaderItem(5)->setText(tr("Pole"));
  // tuning
  readOut_ = new QLabel;
  readOut_->setObjectName("potentialReadOut");
  readOut_->setWordWrap(true);
  readOut_->setTextFormat(Qt::RichText);
  auto numberEdit = [this](const QString &hint) {
    QLineEdit *e = new QLineEdit;
    e->setPlaceholderText(hint);
    e->setMaximumWidth(fontMetrics().horizontalAdvance(QString(12, '0')) + 12);
    return e;
  };
  lengthEdit_ = numberEdit(tr("a"));
  lengthButton_ = new QPushButton(tr("Find depth"));
  lengthButton_->setObjectName("potentialFindLength");
  lengthButton_->setToolTip(tr("The depth of this wave that gives the scattering length a, with the number of bound "
                               "states it has now"));
  connect(lengthButton_, &QPushButton::clicked, this, &PotentialPanel::findLength);
  connect(lengthEdit_, &QLineEdit::returnPressed, lengthButton_, &QPushButton::click);
  rangeA_ = numberEdit(tr("a"));
  rangeR_ = numberEdit(tr("r"));
  rangeButton_ = new QPushButton(tr("Find depth and width"));
  rangeButton_->setObjectName("potentialFindRange");
  rangeButton_->setToolTip(tr("The depth and the Gaussian width r0 that give both a and r, with the number of bound "
                              "states it has now.  a is the more robust input; r depends more on the potential's shape."));
  connect(rangeButton_, &QPushButton::clicked, this, &PotentialPanel::findRange);
  bindCombo_ = new QComboBox;
  bindCombo_->setMinimumContentsLength(18);
  bindCombo_->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
  bindCombo_->setToolTip(tr("A level of this Jπ below the pair's threshold: its E_x is taken"));
  bindEnergy_ = numberEdit(tr("E_x"));
  bindEnergy_->setObjectName("potentialBindEnergy");
  bindEnergy_->setToolTip(tr("The excitation energy to bind the wave at (below the pair's threshold), MeV"));
  connect(bindCombo_, QOverload<int>::of(&QComboBox::activated), this, [this](int) {
    const QVariant v = bindCombo_->currentData();
    if (!v.isNull() && v.toInt() < (int)report_.levels.size()) bindEnergy_->setText(Num(report_.levels[v.toInt()].excitation, 9));
  });
  bindButton_ = new QPushButton(tr("Find depth"));
  bindButton_->setObjectName("potentialFindBinding");
  bindButton_->setToolTip(tr("The depth (within ±30 % of the present one) that binds this wave at E_x, with the "
                             "potential's own ANC"));
  connect(bindButton_, &QPushButton::clicked, this, &PotentialPanel::findBinding);
  connect(bindEnergy_, &QLineEdit::returnPressed, bindButton_, &QPushButton::click);
  tuning_ = new QLabel;
  tuning_->setObjectName("potentialTuning");
  tuning_->setWordWrap(true);
  tuning_->setTextFormat(Qt::RichText);
  useDepth_ = new QPushButton(tr("Use this depth"));
  useDepth_->setEnabled(false);
  useDepth_->setToolTip(tr("Put it into the wave (then Apply)"));
  connect(useDepth_, &QPushButton::clicked, this, &PotentialPanel::useDepth);
  for (QPushButton *b : {lengthButton_, rangeButton_, bindButton_, useDepth_}) buttons::FitText(b, rowHeight);
  QGroupBox *tuneBox = new QGroupBox(tr("Tuning the wave's depth"));
  QFormLayout *tl = new QFormLayout(tuneBox);
  tl->addRow(tr("Alone:"), readOut_);
  QHBoxLayout *lengthRow = new QHBoxLayout;
  lengthRow->addWidget(lengthEdit_);
  lengthRow->addWidget(new QLabel(tr("fm")));
  lengthRow->addWidget(lengthButton_);
  lengthRow->addStretch(1);
  tl->addRow(tr("For a ="), lengthRow);
  QHBoxLayout *rangeRow = new QHBoxLayout;
  rangeRow->addWidget(rangeA_);
  rangeRow->addWidget(new QLabel(tr("fm,  r =")));
  rangeRow->addWidget(rangeR_);
  rangeRow->addWidget(new QLabel(tr("fm")));
  rangeRow->addWidget(rangeButton_);
  rangeRow->addStretch(1);
  tl->addRow(tr("For a ="), rangeRow);
  QHBoxLayout *bindRow = new QHBoxLayout;
  bindRow->addWidget(bindEnergy_);
  bindRow->addWidget(new QLabel(tr("MeV")));
  bindRow->addWidget(bindCombo_, 1);
  bindRow->addWidget(bindButton_);
  tl->addRow(tr("Bind at E_x ="), bindRow);
  QHBoxLayout *resultRow = new QHBoxLayout;
  resultRow->addWidget(tuning_, 1);
  resultRow->addWidget(useDepth_);
  tl->addRow(resultRow);

  // below the waves, the selected wave: its poles and levels side by side, and the tuning, as two pages (the panel
  // shares the tab's height with the pairs' table)
  QWidget *polesPage = new QWidget;
  QHBoxLayout *pp = new QHBoxLayout(polesPage);
  pp->setContentsMargins(4, 4, 4, 4);
  pp->addWidget(poles_, 3);
  pp->addWidget(levels_, 2);
  QWidget *tunePage = new QWidget;
  QVBoxLayout *tp = new QVBoxLayout(tunePage);
  tp->setContentsMargins(4, 4, 4, 4);
  tp->addWidget(tuneBox);
  tp->addStretch(1);
  tuneBox->setFlat(true);
  tuneBox->setTitle(QString());
  lowerTabs_ = new QTabWidget;
  lowerTabs_->setObjectName("potentialWavePages");
  lowerTabs_->addTab(polesPage, tr("Poles and levels"));
  lowerTabs_->addTab(tunePage, tr("Tuning"));
  lowerTabs_->setTabToolTip(1, tr("The wave's own scattering length and the depth for a scattering length, an effective "
                                  "range or a bound state"));
  wavePlot_ = new PlotWidget;
  wavePlot_->setObjectName("potentialWavePlot");
  wavePlot_->setAxisTitles(tr("r (fm)"), tr("u(r) (fm^-1/2)"));
  wavePlot_->setShowLegend(true);
  wavePlot_->setToolTip(tr("The selected pole's box state, normalised inside a_c, and the potential's bound state with "
                           "the same number of nodes when it has one, normalised over all r (its tail is the ANC times "
                           "the Whittaker function)"));
  wavePlot_->setMinimumHeight(6 * fontMetrics().height());
  lowerTabs_->addTab(wavePlot_, tr("Wave function"));
  connect(poles_, &QTableWidget::currentCellChanged, this, [this](int row, int, int previous, int) {
    if (row != previous) drawWave();
  });
  connect(lowerTabs_, &QTabWidget::currentChanged, this, [this](int index) {
    if (lowerTabs_->widget(index) == wavePlot_ && waveCurves_.isEmpty()) drawWave();
  });
  QWidget *lower = new QWidget;
  QVBoxLayout *lg = new QVBoxLayout(lower);
  lg->setContentsMargins(0, 0, 0, 0);
  // the wave's title left of the pages' tabs and the poles' limit right of them: no row of their own
  QWidget *limit = new QWidget;
  QHBoxLayout *limitRow = new QHBoxLayout(limit);
  limitRow->setContentsMargins(0, 0, 0, 0);
  limitRow->addWidget(new QLabel(notation::Rich(tr("Poles up to E_c"))));
  limitRow->addWidget(eMax_);
  lowerTabs_->setCornerWidget(waveTitle_, Qt::TopLeftCorner);
  lowerTabs_->setCornerWidget(limit, Qt::TopRightCorner);
  lg->addWidget(lowerTabs_, 1);

  QWidget *upper = new QWidget;
  QVBoxLayout *ul = new QVBoxLayout(upper);
  ul->setContentsMargins(0, 0, 0, 0);
  ul->addWidget(waves_, 1);
  ul->addLayout(waveButtons);
  ul->addWidget(messages_);
  QSplitter *split = new QSplitter(Qt::Vertical);
  split->addWidget(upper);
  split->addWidget(lower);
  split->setStretchFactor(0, 3);  // the waves first: about five or six rows at 1280x800
  split->setStretchFactor(1, 2);
  split->setChildrenCollapsible(false);
  waves_->setMinimumHeight(5 * waves_->verticalHeader()->defaultSectionSize() + waves_->horizontalHeader()->sizeHint().height());
  poles_->setMinimumHeight(3 * poles_->verticalHeader()->defaultSectionSize());
  levels_->setMinimumHeight(3 * levels_->verticalHeader()->defaultSectionSize());

  // the whole panel scrolls when the window is too small for it, rather than squeezing its parts over each other
  QWidget *content = new QWidget;
  QVBoxLayout *layout = new QVBoxLayout(content);
  layout->setContentsMargins(0, 0, 0, 0);
  layout->addLayout(head);
  layout->addWidget(potentialBox_);
  layout->addWidget(split, 1);
  QScrollArea *scroll = new QScrollArea;
  scroll->setObjectName("potentialScroll");
  scroll->setWidgetResizable(true);
  scroll->setFrameShape(QFrame::NoFrame);
  scroll->setWidget(content);
  QVBoxLayout *outer = new QVBoxLayout(this);
  outer->setContentsMargins(0, 0, 0, 0);
  outer->addWidget(scroll);

  connect(worker_, &PhysicsWorker::busyChanged, this, [this](bool on) { busy_->setText(on ? tr("computing...") : QString()); });
  connect(holder_, &ProjectHolder::opened, this, [this]() { setPair(0, QString()); });
  connect(holder_, &ProjectHolder::sectionEdited, this, [this](const QString &section) {
    if (section == kSection && !filling_) reload();
  });
  setPair(0, QString());
}

PotentialPanel::~PotentialPanel() = default;

bool PotentialPanel::busy() const { return worker_->busy() || debounce_->isActive(); }

void PotentialPanel::setExpertMode(bool on) {
  expert_ = on;
  fillPotential();
  updateColumns();
  showMessages();
}

void PotentialPanel::setPair(int pairKey, const QString &label) {
  pair_ = pairKey;
  pairLabel_ = label;
  reload();
}

bool PotentialPanel::leave(QString &why) {
  if (!hasPendingEdits()) return true;
  if (apply(why)) return true;
  inputError_ = tr("Not applied: %1").arg(why);
  showMessages();
  return false;
}

void PotentialPanel::reload() {
  hasRecord_ = false;
  on_ = true;
  record_ = front::Record();
  fieldEdits_.clear();
  inputError_.clear();
  if (pair_ > 0) {
    QString why;
    if (hooks_.commitLevels) hooks_.commitLevels(why);
    const front::PairPotential p = front::PotentialOfPair(holder_->project(), pair_);
    hasRecord_ = p.found;
    on_ = p.on;
    record_ = p.record;
  }
  title_->setText(pair_ <= 0 ? tr("<b>No particle pair selected</b>")
                             : tr("<b>%1</b>: %2").arg(pairLabel_.toHtmlEscaped(),
                                   hasRecord_ ? tr("potential <i>%1</i>").arg(Q(record_.name).toHtmlEscaped()) : tr("no potential")));
  filling_ = true;
  onCheck_->setChecked(on_);
  filling_ = false;
  onCheck_->setVisible(hasRecord_);
  create_->setVisible(pair_ > 0 && !hasRecord_);
  edit_->setVisible(hasRecord_);
  edit_->setEnabled(hasRecord_ && on_);
  reportOk_ = false;
  reportRow_ = -1;
  reportWhy_.clear();
  depth_ = front::PotentialDepth();
  depthRow_ = -1;
  depthTicket_++;
  recordMessages_.clear();
  central_ = front::PotentialCentral();
  std::string centralWhy;
  if (hasRecord_) front::ParsePotentialCentral(record_.Value("central"), central_, centralWhy);
  buildRows();
  fillPotential();
  fillTable();
  showReport();
  showMessages();
  edited();
  if (hasRecord_) schedule();
}

void PotentialPanel::buildRows() {
  rows_.clear();
  if (!hasRecord_) return;
  // the record's wave lines by l, and one row of the central potential for each l without a line, up to the larger of
  // the Levels tab's maximum l and the lines' l
  std::map<int, QList<Row>> byL;
  int maxL = hooks_.maxL ? hooks_.maxL() : 2;
  for (std::size_t i = 0; i < record_.fields.size(); i++) {
    const front::Field &f = record_.fields[i];
    if (f.key != "wave") continue;
    Row r;
    r.line = true;
    r.field = (int)i;
    r.original = Q(f.value);
    std::string why;
    front::ParsePotentialWave(f.value, r.wave, why);
    maxL = std::max(maxL, r.wave.l);
    byL[r.wave.l] << r;
  }
  for (int l = 0; l <= maxL; l++) {
    if (byL.count(l)) {
      rows_ << byL[l];
      continue;
    }
    // an l the pair cannot have (two identical bosons with odd l) is not listed
    if (hooks_.levelRows && front::PartialWaveStates(hooks_.levelRows(), false, -1, pair_, l, -1).empty()) continue;
    Row r;
    r.wave.l = l;
    rows_ << r;
  }
}

void PotentialPanel::fillPotential() {
  // the potential's own fields as edited (fieldEdits_) or as read
  const front::Record r = editedRecord();
  const front::PotentialCentral &c = central_;
  const bool editable = hasRecord_ && on_;
  potentialBox_->setVisible(hasRecord_);
  form_->setCurrentIndex(c.form == "gaussian" ? 1 : 0);
  // a number is shown with at most 12 digits; the field keeps the text it was given until the user edits it
  auto show = [](QLineEdit *e, const std::string &number, const std::string &unit, const std::string &usual) {
    e->setText(RoundedNumbers(Q(number)) + (unit == usual || number.empty() ? QString() : " " + Q(unit)));
    e->setModified(false);
  };
  show(depthC_, c.depth, c.depthUnit, "MeV");
  show(radiusC_, c.radius, c.radiusUnit, "fm");
  show(diffC_, c.diffuseness, c.diffusenessUnit, "fm");
  show(widthC_, c.width, c.widthUnit, "fm");
  QString number, unit;
  SplitLength(r.Value("coulomb_radius"), number, unit);
  show(coulombC_, number.toStdString(), unit.toStdString(), "fm");
  const QString matching = Q(r.Value("matching_radius")), step = Q(r.Value("step"));
  SplitLength(matching.toStdString(), number, unit);
  show(matchC_, number.toStdString(), unit.toStdString(), "fm");
  matchC_->setPlaceholderText("15");
  SplitLength(step.toStdString(), number, unit);
  show(stepC_, number.toStdString(), unit.toStdString(), "fm");
  stepC_->setPlaceholderText("0.0275");
  const bool gauss = c.form == "gaussian";
  for (QWidget *w : wsWidgets_) w->setVisible(!gauss);
  for (QWidget *w : gaussWidgets_) w->setVisible(gauss);
  // expert fields: shown in expert view, or when the record gives a value other than the default
  const bool showMatching = expert_ || (!matching.isEmpty() && matching.simplified() != "15 fm");
  const bool showStep = expert_ || (!step.isEmpty() && step.simplified() != "0.0275 fm");
  for (QWidget *w : matchWidgets_) {
    w->setVisible(showMatching);
    w->setToolTip(expert_ ? matchC_->toolTip() : matchC_->toolTip() + "\n" + expert::ShownBecauseSet());
  }
  for (QWidget *w : stepWidgets_) w->setVisible(showStep);
  for (QWidget *w : potentialBox_->findChildren<QWidget *>()) w->setEnabled(editable);
  const std::string so = r.Value("spin_orbit");
  spinOrbit_->setVisible(!so.empty());
  spinOrbit_->setText(so.empty() ? QString() : tr("+ spin-orbit"));
  spinOrbit_->setToolTip(so.empty() ? QString() : tr("Spin-orbit term: %1 (All fields... edits it)").arg(Q(so)));
}

void PotentialPanel::potentialEdited() {
  if (filling_ || !hasRecord_ || !on_) return;
  inputError_.clear();
  // the central term from its fields (a number typed with ',' taken as '.'); one not a number is refused here
  // the panel's own copy of the central term (central_): a field refused keeps its last number
  front::PotentialCentral &c = central_;
  const QString form = form_->currentData().toString();
  bool centralTouched = form != Q(c.form);
  struct Part {
    QLineEdit *edit;
    std::string *number, *unit;
    QString name;
    std::string usual;
  };
  const QList<Part> parts = {{depthC_, &c.depth, &c.depthUnit, tr("Depth"), "MeV"},
                             {radiusC_, &c.radius, &c.radiusUnit, tr("Radius"), "fm"},
                             {diffC_, &c.diffuseness, &c.diffusenessUnit, tr("Diffuseness"), "fm"},
                             {widthC_, &c.width, &c.widthUnit, tr("Width"), "fm"}};
  for (const Part &p : parts) {
    if (!p.edit->isModified()) continue;
    centralTouched = true;
    QString number, unit;
    if (!TypedNumber(p.edit->text(), number, &unit)) {
      inputError_ = p.edit->text().trimmed().isEmpty() ? tr("%1: a number is needed.").arg(p.name)
                                                       : tr("%1: \"%2\" is not a number.").arg(p.name, p.edit->text());
      continue;
    }
    *p.number = number.toStdString();
    *p.unit = unit.isEmpty() ? p.usual : unit.toStdString();  // no unit typed: the one the field names
  }
  if (form != Q(c.form)) {
    // the other form: its geometry from the one there is (a Gaussian's width from R; a Woods-Saxon's R from r0, a 0.65 fm)
    if (form == "gaussian" && c.width.empty()) c.width = c.radius.empty() ? "2.5" : c.radius;
    if (form == "woods_saxon" && c.radius.empty()) c.radius = c.width.empty() ? "3" : c.width;
    if (form == "woods_saxon" && c.diffuseness.empty()) c.diffuseness = "0.65";
    c.form = form.toStdString();
  }
  if (centralTouched) setFieldEdit("central", Q(front::PotentialCentralText(c)));
  struct Length {
    QLineEdit *edit;
    const char *key;
    QString name;
  };
  for (const Length &f : QList<Length>{{coulombC_, "coulomb_radius", tr("Coulomb radius")},
                                       {matchC_, "matching_radius", tr("Matching radius")},
                                       {stepC_, "step", tr("Step")}}) {
    if (!f.edit->isModified()) continue;
    QString number, unit;
    if (f.edit->text().trimmed().isEmpty() && QString(f.key) != "coulomb_radius") {
      setFieldEdit(f.key, QString());  // the default
      continue;
    }
    if (!TypedNumber(f.edit->text(), number, &unit)) {
      inputError_ = tr("%1: \"%2\" is not a number.").arg(f.name, f.edit->text());
      continue;
    }
    setFieldEdit(f.key, number + " " + (unit.isEmpty() ? QString("fm") : unit));
  }
  filling_ = true;
  fillPotential();
  filling_ = false;
  updateColumns();
  edited();
  showMessages();
  schedule();
}

void PotentialPanel::setFieldEdit(const QString &key, const QString &value) {
  QString was;
  bool present = false;
  for (const front::Field &f : record_.fields)
    if (Q(f.key) == key) {
      was = Q(f.value);
      present = true;
      break;
    }
  if ((present && value == was) || (!present && value.isEmpty())) fieldEdits_.remove(key);
  else fieldEdits_[key] = value;
}

QString PotentialPanel::jpiText(int twoJ, int parity) const {
  return QString("%1%2").arg(Spin(twoJ), parity > 0 ? "+" : "-");
}

QString PotentialPanel::waveName(const Row &row) const {
  return row.wave.J.empty() ? tr("l = %1").arg(row.wave.l) : tr("l = %1, J = %2").arg(row.wave.l).arg(Q(row.wave.J));
}

std::vector<front::PartialWaveState> PotentialPanel::waveStates(int row) const {
  if (row < 0 || row >= rows_.size() || !hooks_.levelRows) return {};
  const Row &r = rows_[row];
  return front::PartialWaveStates(hooks_.levelRows(), hooks_.includeAllJPi ? hooks_.includeAllJPi() : false,
                                  hooks_.maxOrbitalMomentum ? hooks_.maxOrbitalMomentum() : -1, pair_, r.wave.l, r.wave.twoJ);
}

void PotentialPanel::fillTable() {
  filling_ = true;
  const int keep = std::max(0, waves_->currentRow());
  waves_->clearContents();
  waves_->setRowCount(rows_.size());
  for (int i = 0; i < rows_.size(); i++) fillRow(i);
  if (!rows_.isEmpty()) waves_->setCurrentCell(std::min(keep, (int)rows_.size() - 1), kMode);
  const bool editable = hasRecord_ && on_;
  waves_->setVisible(hasRecord_);
  waves_->setEnabled(hasRecord_);
  for (QPushButton *b : {addWave_, removeWave_, apply_, revert_}) {
    b->setVisible(hasRecord_);
    b->setEnabled(editable);
  }
  filling_ = false;
  updateColumns();
  updateStates();
}

void PotentialPanel::updateColumns() {
  // a column no row uses is an expert column (shown in expert view only); a column some row uses is always shown
  bool background = false, capture = false, width = false, radius = false, diffuseness = false, e1 = false, e2 = false;
  for (const Row &r : rows_) {
    background = background || (r.line && r.wave.background);
    capture = capture || (r.line && r.wave.capture);
    width = width || !r.wave.width.empty();
    radius = radius || !r.wave.radius.empty();
    diffuseness = diffuseness || !r.wave.diffuseness.empty();
    e1 = e1 || !r.wave.chargeE1.empty();
    e2 = e2 || !r.wave.chargeE2.empty();
  }
  const bool gauss = form_->currentData().toString() == "gaussian";
  waves_->setColumnHidden(kWidth, !(width || (expert_ && gauss)));
  waves_->setColumnHidden(kRadius, !(radius || (expert_ && !gauss)));
  waves_->setColumnHidden(kDiffuseness, !(diffuseness || (expert_ && !gauss)));
  waves_->setColumnHidden(kBoundary, !(background || expert_));
  waves_->setColumnHidden(kSubtract, !(background || expert_));
  waves_->setColumnHidden(kCapture, !(background || expert_));
  waves_->setColumnHidden(kChargeE1, !(e1 || (expert_ && capture)));
  waves_->setColumnHidden(kChargeE2, !(e2 || (expert_ && capture)));
}

void PotentialPanel::fillRow(int i) {
  const bool was = filling_;
  filling_ = true;
  const Row &r = rows_[i];
  const front::PotentialWave &w = r.wave;
  const bool editable = hasRecord_ && on_;
  const Mode mode = !r.line ? Central : w.background ? ExteriorInterior : w.boundStateOnly ? PointCoulomb : Exterior;
  const QColor plain = palette().color(QPalette::Text), grey = palette().color(QPalette::Disabled, QPalette::Text);
  auto item = [&](int column, const QString &text, bool canEdit, const QString &tip = QString()) {
    QTableWidgetItem *it = new QTableWidgetItem(text);
    Qt::ItemFlags flags = Qt::ItemIsSelectable | Qt::ItemIsEnabled;
    if (canEdit && editable) flags |= Qt::ItemIsEditable;
    it->setFlags(flags);
    if (!tip.isEmpty()) it->setToolTip(tip);
    it->setForeground(canEdit ? plain : grey);
    waves_->setItem(i, column, it);
    return it;
  };
  item(kL, QString::number(w.l), false)->setForeground(plain);
  item(kJ, w.J.empty() ? tr("every J") : Q(w.J), false)->setForeground(plain);
  const QString central = tr("central");
  const front::PotentialWave units;  // the units the columns' headers name
  // a number: at most 12 digits shown (the row keeps the text as written until the cell is edited); a unit other than
  // the header's after it
  auto value = [&](int column, const std::string &number, const std::string &unit, const std::string &usual, const QString &tip) {
    QTableWidgetItem *it = item(column, number.empty() ? central : RoundedNumbers(Q(number)) + (unit == usual ? QString() : " " + Q(unit)),
                                true, tip);
    if (number.empty()) it->setForeground(grey);
  };
  value(kDepth, w.depth, w.depthUnit, units.depthUnit, tr("This wave's own V0 (empty: the central depth)"));
  value(kWidth, w.width, w.widthUnit, units.widthUnit, tr("This wave's own Gaussian r0 (empty: the central width)"));
  value(kRadius, w.radius, w.radiusUnit, units.radiusUnit, tr("This wave's own Woods-Saxon R (empty: the central radius)"));
  value(kDiffuseness, w.diffuseness, w.diffusenessUnit, units.diffusenessUnit,
        tr("This wave's own Woods-Saxon a (empty: the central diffuseness)"));
  const bool bg = mode == ExteriorInterior;
  item(kBoundary, bg ? RoundedNumbers(Q(w.boundary)) : QString(), bg);
  item(kSubtract, bg ? Q(w.subtract) : QString(), bg, tr("A node number of the poles below (empty: none)"));
  QTableWidgetItem *cap = item(kCapture, QString(), false);
  cap->setFlags(bg && editable ? (Qt::ItemIsEnabled | Qt::ItemIsSelectable | Qt::ItemIsUserCheckable) : Qt::ItemIsSelectable);
  cap->setCheckState(bg && w.capture ? Qt::Checked : Qt::Unchecked);
  cap->setToolTip(tr("Interior direct capture of the background (needs an external capture final state)"));
  const bool charges = bg && w.capture;
  item(kChargeE1, charges ? RoundedNumbers(Q(w.chargeE1)) : QString(), charges, tr("Interior charge q of E1 (empty: 0)"));
  item(kChargeE2, charges ? RoundedNumbers(Q(w.chargeE2)) : QString(), charges, tr("Interior charge q of E2 (empty: 0)"));
  item(kIncluded, QString(), false);
  QComboBox *combo = new QComboBox;
  combo->addItems({tr("Central"), tr("Exterior"), tr("Exterior + interior"), tr("Point Coulomb")});
  combo->setItemData(Central, tr("No line of its own: the central potential acts beyond a_c in this wave"), Qt::ToolTipRole);
  combo->setItemData(Exterior, tr("A depth of its own, acting beyond a_c"), Qt::ToolTipRole);
  combo->setItemData(ExteriorInterior, tr("Also the potential inside a_c, as the background of the wave's R-matrix "
                                          "(background interior)"), Qt::ToolTipRole);
  combo->setItemData(PointCoulomb, tr("Point-Coulomb channel functions; the depth gives only the bound-state shape of "
                                      "interior capture (only bound_state; needs a wave with Capture)"), Qt::ToolTipRole);
  combo->setCurrentIndex(mode);
  combo->setEnabled(editable);
  connect(combo, QOverload<int>::of(&QComboBox::activated), this, [this, combo](int index) {
    for (int row = 0; row < waves_->rowCount(); row++)
      if (waves_->cellWidget(row, kMode) == combo) modeChosen(row, index);
  });
  waves_->setCellWidget(i, kMode, combo);
  filling_ = was;
}

void PotentialPanel::updateStates() {
  // whether each wave is in the calculation (the Levels tab's levels as they stand, the key)
  const bool was = filling_;
  filling_ = true;
  for (int i = 0; i < rows_.size() && i < waves_->rowCount(); i++) {
    QTableWidgetItem *it = waves_->item(i, kIncluded);
    if (!it) continue;
    QStringList in, out;
    for (const front::PartialWaveState &s : waveStates(i))
      (s.included ? in : out) << jpiText(s.twoJ, s.parity);
    if (out.isEmpty()) {
      it->setText(in.isEmpty() ? QString() : tr("yes"));
      it->setForeground(palette().color(QPalette::Text));
      it->setToolTip(tr("%1: an active level, or hard-sphere scattering in every Jπ").arg(in.join(", ")));
    } else {
      it->setText(tr("left out: %1").arg(out.join(", ")));
      it->setForeground(QColor(0xb0, 0x00, 0x20));
      it->setToolTip(tr("No active level carries %1 and hard-sphere scattering in every Jπ is off (or does not reach "
                        "this l): the Jπ is not in the calculation, and this wave's potential does nothing.")
                         .arg(out.join(", ")));
    }
  }
  filling_ = was;
}

int PotentialPanel::currentRow() const {
  const int r = waves_->currentRow();
  return r >= 0 && r < rows_.size() ? r : (rows_.isEmpty() ? -1 : 0);
}

int PotentialPanel::requestTwoJ(const Row &row) const { return row.wave.twoJ; }

QString PotentialPanel::rowText(const Row &row) const {
  return row.edited ? Q(front::PotentialWaveText(row.wave)) : row.original;
}

front::Record PotentialPanel::editedRecord() const {
  bool changed = !fieldEdits_.isEmpty();
  for (const Row &r : rows_) changed = changed || r.edited || (r.line != (r.field >= 0));
  if (!changed) return record_;
  front::Record out = record_;
  out.fields.clear();
  std::map<int, const Row *> byField;
  QList<const Row *> fresh;
  for (const Row &r : rows_) {
    if (r.line && r.field >= 0) byField[r.field] = &r;
    else if (r.line) fresh << &r;
  }
  int lastWave = -1, firstTail = -1;
  for (std::size_t i = 0; i < record_.fields.size(); i++) {
    if (record_.fields[i].key == "wave") lastWave = (int)i;
    if (firstTail < 0 && (record_.fields[i].key == "matching_radius" || record_.fields[i].key == "step")) firstTail = (int)i;
  }
  // new lines after the last wave line, or before matching_radius and step, or at the end
  const int insertAfter = lastWave >= 0 ? lastWave : (firstTail >= 0 ? firstTail - 1 : (int)record_.fields.size() - 1);
  auto addFresh = [&]() {
    for (const Row *r : fresh) out.fields.push_back({"wave", rowText(*r).toStdString(), ""});
  };
  if (insertAfter < 0) addFresh();
  QMap<QString, QString> pendingFields = fieldEdits_;
  for (std::size_t i = 0; i < record_.fields.size(); i++) {
    const front::Field &f = record_.fields[i];
    if (f.key == "wave") {
      const auto it = byField.find((int)i);
      if (it != byField.end()) out.fields.push_back({"wave", rowText(*it->second).toStdString(), f.comment});
    } else if (pendingFields.contains(Q(f.key))) {
      // a field of the potential edited in the panel; emptied: the default (the line removed)
      const QString v = pendingFields.take(Q(f.key));
      if (!v.isEmpty()) out.fields.push_back({f.key, v.toStdString(), f.comment});
    } else {
      out.fields.push_back(f);
    }
    if ((int)i == insertAfter) addFresh();
  }
  // a field the record did not give (matching_radius, step): at the end
  for (auto it = pendingFields.constBegin(); it != pendingFields.constEnd(); ++it)
    if (!it.value().isEmpty()) out.fields.push_back({it.key().toStdString(), it.value().toStdString(), ""});
  return out;
}

bool PotentialPanel::hasPendingEdits() const {
  if (!hasRecord_ || !on_) return false;
  const front::Record r = editedRecord();
  if (r.fields.size() != record_.fields.size()) return true;
  for (std::size_t i = 0; i < r.fields.size(); i++)
    if (r.fields[i].key != record_.fields[i].key || r.fields[i].value != record_.fields[i].value) return true;
  return false;
}

void PotentialPanel::edited() {
  const bool pending = hasPendingEdits();
  apply_->setEnabled(hasRecord_ && on_ && pending);
  revert_->setEnabled(hasRecord_ && on_ && pending);
  if (pending != pendingShown_) {
    pendingShown_ = pending;
    emit pendingChanged();
  }
}

void PotentialPanel::cellEdited(int row, int column) {
  if (row < 0 || row >= rows_.size()) return;
  Row &r = rows_[row];
  front::PotentialWave &w = r.wave;
  const QString text = waves_->item(row, column) ? waves_->item(row, column)->text().trimmed() : QString();
  const QString central = tr("central");
  inputError_.clear();
  auto number = [&](std::string &value, std::string *unit, const QString &what, const std::string &usual = std::string()) {
    if (text.isEmpty() || text == central) {
      value.clear();
      return true;
    }
    QString n, u;
    if (!TypedNumber(text, n, unit ? &u : nullptr)) {
      inputError_ = tr("%1, %2: \"%3\" is not a number.").arg(waveName(r), what, text);
      return false;
    }
    value = n.toStdString();
    if (unit) *unit = u.isEmpty() ? usual : u.toStdString();  // no unit typed: the column's
    return true;
  };
  bool ok = true;
  if (column == kDepth) ok = number(w.depth, &w.depthUnit, tr("depth"), "MeV");
  else if (column == kWidth) ok = number(w.width, &w.widthUnit, tr("width"), "fm");
  else if (column == kRadius) ok = number(w.radius, &w.radiusUnit, tr("radius"), "fm");
  else if (column == kDiffuseness) ok = number(w.diffuseness, &w.diffusenessUnit, tr("diffuseness"), "fm");
  else if (column == kBoundary) {
    ok = number(w.boundary, nullptr, tr("B_bg"));
    if (ok && w.boundary.empty()) w.boundary = "0";  // the background needs its B
  } else if (column == kSubtract) {
    bool isInt = false;
    const int n = text.toInt(&isInt);
    ok = text.isEmpty() || (isInt && n >= 0);
    if (ok) w.subtract = text.toStdString();
    else inputError_ = tr("%1, subtract: \"%2\" is not a node number (0, 1, 2, ...).").arg(waveName(r), text);
  } else if (column == kCapture) w.capture = waves_->item(row, column)->checkState() == Qt::Checked;
  else if (column == kChargeE1) ok = number(w.chargeE1, nullptr, tr("q E1"));
  else if (column == kChargeE2) ok = number(w.chargeE2, nullptr, tr("q E2"));
  else return;
  if (ok) {
    // a value of its own makes a central row a line of its own
    if (!r.line && (!w.depth.empty() || !w.width.empty() || !w.radius.empty() || !w.diffuseness.empty())) r.line = true;
    r.edited = true;
  }
  fillRow(row);
  updateColumns();
  updateStates();
  edited();
  showMessages();
  if (ok) schedule();
}

void PotentialPanel::modeChosen(int row, int index) { setMode(row, (Mode)index); }

void PotentialPanel::setMode(int row, Mode mode) {
  if (row < 0 || row >= rows_.size()) return;
  Row &r = rows_[row];
  front::PotentialWave &w = r.wave;
  r.line = mode != Central;
  w.background = mode == ExteriorInterior;
  w.boundStateOnly = mode == PointCoulomb;
  if (mode == ExteriorInterior && w.boundary.empty()) w.boundary = "0";  // the background needs its B (start: 0)
  if (mode != ExteriorInterior) {
    w.capture = false;
    w.subtract.clear();
  }
  r.edited = true;
  fillRow(row);
  waves_->setCurrentCell(row, kMode);
  updateColumns();
  updateStates();
  edited();
  showMessages();
  schedule();
}

int PotentialPanel::addWave(int l, const QString &J) {
  // the record's line for this l and J, when it has one: selected, not doubled (the engine refuses two)
  for (int i = 0; i < rows_.size(); i++)
    if (rows_[i].line && rows_[i].wave.l == l && Q(rows_[i].wave.J) == J) {
      waves_->setCurrentCell(i, kMode);
      return i;
    }
  Row r;
  r.line = true;
  r.edited = true;
  r.wave.l = l;
  r.wave.J = J.toStdString();
  if (!J.isEmpty()) {
    const QStringList p = J.split('/');
    r.wave.twoJ = p.size() == 2 ? p[0].toInt() * 2 / p[1].toInt() : 2 * J.toInt();
  }
  // after the rows of its l; a central row of that l (every J) gives way to it when it names every J
  int at = rows_.size();
  for (int i = 0; i < rows_.size(); i++) {
    if (rows_[i].wave.l == l && !rows_[i].line && J.isEmpty()) {
      rows_[i] = r;
      fillTable();
      waves_->setCurrentCell(i, kMode);
      edited();
      schedule();
      return i;
    }
    if (rows_[i].wave.l <= l) at = i + 1;
  }
  rows_.insert(at, r);
  fillTable();
  waves_->setCurrentCell(at, kMode);
  edited();
  schedule();
  return at;
}

void PotentialPanel::addWaveAsked() {
  QDialog d(this);
  d.setWindowTitle(tr("Add a wave"));
  QFormLayout *f = new QFormLayout(&d);
  QSpinBox *l = new QSpinBox;
  l->setRange(0, 20);
  QComboBox *j = new QComboBox;
  auto fillJ = [this, l, j]() {
    j->clear();
    j->addItem(tr("every J"), QString());
    // the J the pair's channel spins make with l (the <levels> row's spins)
    const int c1 = front::LevelColumnIndex("j1"), c2 = front::LevelColumnIndex("j2"), ck = front::LevelColumnIndex("ir");
    for (const front::LevelRow &row : holder_->project().Levels()) {
      if ((int)row.tokens.size() <= std::max(c1, std::max(c2, ck)) || row.tokens[ck] != std::to_string(pair_)) continue;
      bool ok1 = false, ok2 = false;
      const double s1 = Q(row.tokens[c1]).toDouble(&ok1), s2 = Q(row.tokens[c2]).toDouble(&ok2);
      if (!ok1 || !ok2) continue;
      const int a = (int)std::lround(2 * s1), b = (int)std::lround(2 * s2);
      QList<int> seen;
      for (int s = std::abs(a - b); s <= a + b; s += 2)
        for (int tj = std::abs(2 * l->value() - s); tj <= 2 * l->value() + s; tj += 2)
          if (!seen.contains(tj)) {
            seen << tj;
            j->addItem(Spin(tj), Spin(tj));
          }
      break;
    }
  };
  fillJ();
  connect(l, QOverload<int>::of(&QSpinBox::valueChanged), &d, fillJ);
  f->addRow(tr("l"), l);
  f->addRow(tr("J"), j);
  QDialogButtonBox *b = new QDialogButtonBox(QDialogButtonBox::Ok | QDialogButtonBox::Cancel);
  connect(b, &QDialogButtonBox::accepted, &d, &QDialog::accept);
  connect(b, &QDialogButtonBox::rejected, &d, &QDialog::reject);
  f->addRow(b);
  if (d.exec() == QDialog::Accepted) addWave(l->value(), j->currentData().toString());
}

void PotentialPanel::removeWaveLine() {
  const int row = currentRow();
  if (row >= 0) setMode(row, Central);
}

void PotentialPanel::revert() { reload(); }

bool PotentialPanel::apply(QString &why) {
  if (!hasRecord_ || !on_) {
    why = tr("no potential switched on to write");
    return false;
  }
  if (!hasPendingEdits()) return true;  // nothing changed: not a byte moves
  // the record as the engine reads it: an error refuses it (the engine's words, naming the field), so that the file
  // never holds a potential the engine will not run
  const front::Record record = editedRecord();
  front::Project copy = front::Project::FromText(holder_->project().Text(), holder_->project().Path());
  std::string refused;
  QStringList errors;
  if (!copy.SetRecord(kSection, record, refused)) errors << Q(refused);
  else
    for (const front::Diagnostic &d : copy.Validate().diagnostics)
      if (d.severity == "error" && d.record == record.name) errors << Q(d.message);
  if (!errors.isEmpty()) {
    why = errors.join("; ");
    return false;
  }
  filling_ = true;
  const bool ok = holder_->setRecord(kSection, record, why);
  filling_ = false;
  if (ok) reload();
  return ok;
}

void PotentialPanel::switchOn(bool on) {
  if (filling_ || !hasRecord_ || on == on_) return;
  QString why;
  filling_ = true;
  const bool ok = holder_->setRecordOn(kSection, Q(record_.name), on, why);
  filling_ = false;
  if (!ok) QMessageBox::warning(this, tr("Potential"), why);
  reload();
}

void PotentialPanel::createPotential() {
  if (pair_ <= 0) return;
  // a first record the engine takes (front::NewPotentialRecord), written at once and then edited in the panel
  QString commitWhy;
  if (hooks_.commitLevels && !hooks_.commitLevels(commitWhy)) {
    QMessageBox::warning(this, tr("Potential"), commitWhy);
    return;
  }
  front::Record r;
  std::string why;
  QString setWhy;
  if (!front::NewPotentialRecord(holder_->project(), pair_, r, why)) {
    QMessageBox::warning(this, tr("Potential"), Q(why));
    return;
  }
  filling_ = true;
  const bool ok = holder_->setRecord(kSection, r, setWhy);
  filling_ = false;
  if (!ok) QMessageBox::warning(this, tr("Potential"), setWhy);
  reload();
}

void PotentialPanel::editRecord() {
  if (!hasRecord_ || !on_) return;
  const front::Record shown = editedRecord();
  RecordDialog dialog(holder_, kSection, {"potential"},
                      [this, shown](const front::Record &rec, QString &why) {
                        front::Record same = rec;
                        same.name = shown.name;
                        return holder_->setRecord(kSection, same, why);
                      },
                      this);
  dialog.setWindowTitle(tr("Potential %1").arg(Q(shown.name)));
  dialog.setRecord(shown);
  dialog.exec();
  reload();
}

void PotentialPanel::levelsChanged() {
  if (!hasRecord_) return;
  updateStates();
  showMessages();
  schedule();
}

void PotentialPanel::schedule() {
  if (hasRecord_) debounce_->start();
}

void PotentialPanel::refresh() {
  const int row = currentRow();
  if (!hasRecord_ || row < 0) return;
  QString commitWhy;
  if (hooks_.commitLevels) hooks_.commitLevels(commitWhy);
  updateStates();
  const std::string text = holder_->project().Text(), path = holder_->project().Path();
  const front::Record record = editedRecord();
  const int key = pair_, l = rows_[row].wave.l, twoJ = requestTwoJ(rows_[row]);
  const double eMax = eMax_->value();
  const bool validate = on_;
  const int ticket = ++ticket_;
  auto report = std::make_shared<front::PotentialWaveReport>();
  auto ok = std::make_shared<bool>(false);
  auto why = std::make_shared<std::string>();
  auto messages = std::make_shared<QList<QPair<QString, QString>>>();  // (code, words) of each error and warning
  worker_->submit(
      "wave",
      [=](PhysicsSessionState &, const std::atomic<bool> &) {
        const front::Project copy = front::Project::FromText(text, path);
        *ok = front::PotentialWaveOf(copy, record, key, l, twoJ, -1000.0, eMax, *report, *why);
        if (!validate) return;
        // the engine's diagnostics of the record as edited (Validate of a copy with it written)
        front::Project v = front::Project::FromText(text, path);
        std::string w;
        if (!v.SetRecord(kSection, record, w)) {
          *messages << qMakePair(QString("error"), Q(w));
          return;
        }
        for (const front::Diagnostic &d : v.Validate().diagnostics)
          if (d.record == record.name) *messages << qMakePair(Q(d.severity), Q(d.code) + "\t" + Q(d.message));
      },
      [=]() {
        if (ticket != ticket_) return;
        reportOk_ = *ok;
        report_ = *report;
        reportWhy_ = Q(*why);
        reportRow_ = row;
        // the engine's words; its code in expert view (the code stays in the line's tool tip)
        recordMessages_.clear();
        for (const auto &m : *messages) {
          const QString code = m.second.section('\t', 0, 0), words = m.second.section('\t', 1);
          const QString line = words.isEmpty() ? code : (expert_ ? code + ": " + words : words);
          recordMessages_ << (m.first == "error" ? Red(line) : line.toHtmlEscaped());
        }
        showReport();
        showMessages();
        emit computed();
      });
}

void PotentialPanel::showMessages() {
  QStringList lines;
  if (!hasRecord_) {
    if (pair_ > 0) lines << tr("No potential: the channels take the point-Coulomb functions.");
  } else if (!on_) {
    lines << tr("The potential is switched off: kept in the file as comments.");
  }
  if (!inputError_.isEmpty()) lines << Red(inputError_);
  lines << recordMessages_;
  if (reportOk_) {
    if (!report_.radiusError.empty()) lines << Red(Q(report_.radiusError));
    if (!report_.subtractError.empty()) lines << Red(Q(report_.subtractError));
  } else if (!reportWhy_.isEmpty() && recordMessages_.isEmpty()) {
    lines << Red(reportWhy_);
  }
  // the trap: a wave whose J^pi is not in the calculation does nothing
  if (hasRecord_ && on_) {
    QStringList left;
    for (int i = 0; i < rows_.size(); i++) {
      if (!rows_[i].line) continue;
      for (const front::PartialWaveState &s : waveStates(i))
        if (!s.included) left << tr("l = %1 (%2)").arg(rows_[i].wave.l).arg(jpiText(s.twoJ, s.parity));
    }
    if (!left.isEmpty())
      lines << tr("<font color='#b00020'><b>Left out of the calculation:</b> %1.</font> Add a level of that "
                  "J<sup>π</sup> (Levels tab, \"Partial waves...\") or switch on hard-sphere scattering in every "
                  "J<sup>π</sup>.").arg(left.join(", "));
  }
  messages_->setText(lines.join("<br>"));
  messages_->setVisible(!lines.isEmpty());
}

void PotentialPanel::showReport() {
  poles_->setRowCount(0);
  levels_->setRowCount(0);
  bindCombo_->clear();
  const bool ok = reportOk_ && reportRow_ >= 0 && reportRow_ < rows_.size();
  lengthButton_->setEnabled(ok && report_.effectiveRange);
  rangeButton_->setEnabled(ok && report_.effectiveRange && report_.width > 0);
  rangeButton_->setToolTip(ok && report_.width <= 0 ? tr("The range is solved for a Gaussian central term only")
                                                    : tr("The depth and the Gaussian width r0 that give both a and r, "
                                                         "with the number of bound states it has now.  a is the more "
                                                         "robust input; r depends more on the potential's shape."));
  bindButton_->setEnabled(false);
  waveCurves_.clear();
  wavePlot_->setSeries({});
  wavePlot_->setMarkers({});
  if (!ok) {
    waveTitle_->setText(hasRecord_ && on_ ? tr("<i>Select a wave.</i>") : QString());
    readOut_->setText(QString());
    tuning_->setText(QString());
    useDepth_->setEnabled(false);
    return;
  }
  const front::PotentialWaveReport &r = report_;
  const QString jpi = jpiText(r.twoJ >= 0 ? r.twoJ : 2 * r.l + 1, r.parity);
  waveTitle_->setText(tr("<b>%1</b>: V0 = %2 MeV%3, a<sub>c</sub> = %4 fm%5")
                          .arg(r.twoJ >= 0 ? tr("l = %1, J<sup>π</sup> = %2").arg(r.l).arg(jpi)
                                           : tr("l = %1 (π = %2)").arg(r.l).arg(r.parity > 0 ? "+" : "-"))
                          .arg(Num(r.depth))
                          .arg(r.width > 0 ? tr(", r0 = %1 fm").arg(Num(r.width)) : QString())
                          .arg(Num(r.radius))
                          .arg(r.background ? tr(", B<sub>bg</sub> = %1").arg(Num(r.boundary)) : QString()));
  QStringList notes;
  if (rows_[reportRow_].wave.J.empty() && r.twoJ >= 0) notes << tr("Shown for J = %1 (the potential depends on J).").arg(Spin(r.twoJ));
  if (!r.background) notes << tr("No background in this wave: the poles are those B = 0 would give.");
  if (!r.radiusNote.empty()) notes << Q(r.radiusNote) + ".";
  waveTitle_->setToolTip(notes.join("\n"));
  if (!notes.isEmpty() && !r.radiusNote.empty()) waveTitle_->setText(waveTitle_->text() + tr(" (own radius)"));
  poles_->setRowCount((int)r.poles.size());
  for (int i = 0; i < (int)r.poles.size(); i++) {
    const front::PotentialPole &p = r.poles[i];
    poles_->setItem(i, 0, new QTableWidgetItem(QString::number(p.nodes)));
    poles_->setItem(i, 1, new QTableWidgetItem(Num(p.energy, 7)));
    poles_->setItem(i, 2, new QTableWidgetItem(Num(p.excitation, 7)));
    poles_->setItem(i, 3, new QTableWidgetItem(Num(p.gamma2, 5)));
    poles_->setItem(i, 4, new QTableWidgetItem(Num(p.wignerRatio, 4)));
    poles_->setItem(i, 5, new QTableWidgetItem(p.subtracted ? tr("subtracted") : (p.energy < 0 ? tr("bound") : QString())));
    if (p.subtracted) {
      poles_->item(i, 5)->setToolTip(tr("Taken out of the background: a level of the project stands for it"));
      for (int c = 0; c < 6; c++) {
        QFont f = poles_->item(i, c)->font();
        f.setBold(true);
        poles_->item(i, c)->setFont(f);
      }
    }
  }
  if (!r.poles.empty()) {
    poles_->setCurrentCell(0, 0);
    drawWave();
  }
  levels_->setRowCount((int)r.levels.size());
  for (int i = 0; i < (int)r.levels.size(); i++) {
    const front::PotentialLevel &lv = r.levels[i];
    const QString unit = lv.kind == "closed" ? tr("ANC %1 fm^-1/2") : lv.kind == "open" ? tr("Γ %1 eV")
                         : lv.kind == "amplitude" ? tr("γ %1 MeV^1/2") : tr("%1");
    levels_->setItem(i, 0, new QTableWidgetItem(jpiText((int)std::lround(2 * lv.J), lv.parity) + tr(" s = %1").arg(lv.s)));
    levels_->setItem(i, 1, new QTableWidgetItem(Num(lv.excitation, 7)));
    levels_->setItem(i, 2, new QTableWidgetItem(Num(lv.energy, 7)));
    levels_->setItem(i, 3, new QTableWidgetItem(unit.arg(Num(lv.value, 7))));
    levels_->setItem(i, 4, new QTableWidgetItem(lv.active ? tr("yes") : tr("no")));
    if (lv.energy < 0 && lv.active)
      bindCombo_->addItem(tr("level %1 at %2 MeV").arg(jpiText((int)std::lround(2 * lv.J), lv.parity), Num(lv.excitation)),
                          QVariant::fromValue(i));
  }
  if (bindCombo_->count() == 0) bindCombo_->addItem(tr("(no level below threshold)"));
  else if (bindEnergy_->text().trimmed().isEmpty())
    bindEnergy_->setText(Num(r.levels[bindCombo_->itemData(0).toInt()].excitation, 9));
  bindButton_->setEnabled(true);
  // the potential alone: one line, the details in its tip
  QString a;
  if (r.effectiveRange) {
    const QString unitA = r.l == 0 ? tr("fm") : tr("fm^%1").arg(2 * r.l + 1), unitR = r.l == 0 ? tr("fm") : tr("fm^%1").arg(1 - 2 * r.l);
    a = tr("a = <b>%1</b> ± %2 %3, r = %4 ± %5 %6").arg(Num(r.a, 7), Num(r.aSpread, 2), unitA, Num(r.r, 5), Num(r.rSpread, 2), unitR);
  } else {
    a = tr("a, r: %1").arg(Q(r.effectiveRangeWhy).toHtmlEscaped());
  }
  readOut_->setText(tr("%1; %2 bound state(s)").arg(a).arg(r.boundStates));
  readOut_->setToolTip(tr("The potential alone in this wave: a and r from the effective-range expansion of its own phase "
                          "shifts between %1 and %2 MeV; %3 bound state(s), forbidden ones included; the zero-energy "
                          "wave has %4 node(s) inside the matching radius.")
                           .arg(Num(r.eLow, 3), Num(r.eHigh, 3))
                           .arg(r.boundStates)
                           .arg(r.zeroEnergyNodes));
  if (depthRow_ != reportRow_) {
    tuning_->setText(QString());
    useDepth_->setEnabled(false);
  }
}

void PotentialPanel::findLength() {
  const int row = currentRow();
  QString typed;
  if (row < 0 || !TypedNumber(lengthEdit_->text(), typed)) {
    tuning_->setText(Red(tr("Type the scattering length a in fm.")));
    return;
  }
  const double a = typed.toDouble();
  const std::string text = holder_->project().Text(), path = holder_->project().Path();
  const front::Record record = editedRecord();
  const int key = pair_, l = rows_[row].wave.l, twoJ = requestTwoJ(rows_[row]);
  auto out = std::make_shared<front::PotentialDepth>();
  auto ok = std::make_shared<bool>(false);
  auto why = std::make_shared<std::string>();
  tuning_->setText(tr("searching..."));
  useDepth_->setEnabled(false);
  const int ticket = ++depthTicket_;  // a reload or a newer solve drops this answer
  worker_->submit(
      "depth",
      [=](PhysicsSessionState &, const std::atomic<bool> &) {
        *ok = front::PotentialDepthForScatteringLength(front::Project::FromText(text, path), record, key, l, twoJ, a, *out, *why);
      },
      [=]() {
        if (ticket != depthTicket_) return;
        depth_ = *out;
        depthRow_ = row;
        depthWithWidth_ = false;
        if (!*ok || !out->found) {
          tuning_->setText(Red(tr("No depth found for a = %1 fm: %2").arg(Num(a), Q(*ok ? out->why : *why))));
          useDepth_->setEnabled(false);
        } else {
          tuning_->setText(tr("V0 = <b>%1 MeV</b>: a = %2, r = %3 (%4 bound state(s), as now).")
                               .arg(Num(out->depth, 10), Num(out->a, 7), Num(out->r, 5))
                               .arg(out->boundStates));
          tuning_->setToolTip(tr("The zero-energy wave has %1 node(s) at this depth.").arg(out->nodes));
          useDepth_->setEnabled(true);
        }
        emit computed();
      });
}

void PotentialPanel::findBinding() {
  const int row = currentRow();
  QString typed;
  if (row < 0 || !reportOk_ || !TypedNumber(bindEnergy_->text(), typed)) {
    tuning_->setText(Red(tr("Type the excitation energy E_x in MeV, below the pair's threshold (%1 MeV).")
                             .arg(Num(report_.threshold, 7))));
    return;
  }
  const double ex = typed.toDouble(), ec = ex - report_.threshold;
  if (!(ec < 0)) {
    tuning_->setText(Red(tr("E_x = %1 MeV is not below the pair's threshold (%2 MeV): a bound state needs E_x below it.")
                             .arg(Num(ex, 7), Num(report_.threshold, 7))));
    return;
  }
  // the level at that energy, if the energy is a level's: its ANC beside the potential's
  int level = -1;
  for (int i = 0; i < (int)report_.levels.size(); i++)
    if (std::fabs(report_.levels[i].excitation - ex) < 1e-9 * std::max(1.0, std::fabs(ex))) level = i;
  const front::PotentialLevel lv = level >= 0 ? report_.levels[level] : front::PotentialLevel();
  const std::string text = holder_->project().Text(), path = holder_->project().Path();
  const front::Record record = editedRecord();
  const int key = pair_, l = rows_[row].wave.l, twoJ = requestTwoJ(rows_[row]);
  const int bindTwoJ = twoJ >= 0 ? twoJ : (level >= 0 ? (int)std::lround(2 * lv.J) : report_.twoJ);
  auto out = std::make_shared<front::PotentialDepth>();
  auto ok = std::make_shared<bool>(false);
  auto why = std::make_shared<std::string>();
  tuning_->setText(tr("searching..."));
  useDepth_->setEnabled(false);
  const int ticket = ++depthTicket_;  // a reload or a newer solve drops this answer
  worker_->submit(
      "depth",
      [=](PhysicsSessionState &, const std::atomic<bool> &) {
        *ok = front::PotentialDepthForBinding(front::Project::FromText(text, path), record, key, l, bindTwoJ, ec, *out, *why);
      },
      [=]() {
        if (ticket != depthTicket_) return;
        depth_ = *out;
        depthRow_ = row;
        depthWithWidth_ = false;
        if (!*ok || !out->found) {
          tuning_->setText(Red(tr("No depth found: %1").arg(Q(*ok ? out->why : *why))));
          useDepth_->setEnabled(false);
        } else {
          const QString levelAnc = level < 0 ? QString()
                                   : lv.kind == "closed" ? tr("; the level's %1").arg(Num(lv.value, 6))
                                                         : tr("; the level gives no ANC (%1)").arg(Q(lv.kind));
          tuning_->setText(tr("V0 = <b>%1 MeV</b> binds at E_c = %2 MeV (%3 node(s)).  ANC <b>%4 fm^-1/2</b>%5.")
                               .arg(Num(out->depth, 10), Num(out->energy, 9))
                               .arg(out->nodes)
                               .arg(Num(out->anc, 6), levelAnc));
          tuning_->setToolTip(tr("%1 bound state(s) in all at this depth; the ANC is the potential's own, of its "
                                 "normalised bound state.").arg(out->boundStates));
          useDepth_->setEnabled(true);
        }
        emit computed();
      });
}

void PotentialPanel::findRange() {
  const int row = currentRow();
  QString typedA, typedR;
  if (row < 0 || !TypedNumber(rangeA_->text(), typedA) || !TypedNumber(rangeR_->text(), typedR)) {
    tuning_->setText(Red(tr("Type the scattering length a and the effective range r in fm.")));
    return;
  }
  const double a = typedA.toDouble(), r = typedR.toDouble();
  const std::string text = holder_->project().Text(), path = holder_->project().Path();
  const front::Record record = editedRecord();
  const int key = pair_, l = rows_[row].wave.l, twoJ = requestTwoJ(rows_[row]);
  auto out = std::make_shared<front::PotentialDepth>();
  auto ok = std::make_shared<bool>(false);
  auto why = std::make_shared<std::string>();
  tuning_->setText(tr("searching (a few seconds)..."));
  useDepth_->setEnabled(false);
  const int ticket = ++depthTicket_;  // a reload or a newer solve drops this answer
  worker_->submit(
      "depth",
      [=](PhysicsSessionState &, const std::atomic<bool> &) {
        *ok = front::PotentialDepthForEffectiveRange(front::Project::FromText(text, path), record, key, l, twoJ, a, r,
                                                     *out, *why);
      },
      [=]() {
        if (ticket != depthTicket_) return;
        depth_ = *out;
        depthRow_ = row;
        depthWithWidth_ = true;
        if (!*ok || !out->found) {
          tuning_->setText(Red(tr("No depth and width with %1 bound state(s) give a = %2 and r = %3: %4")
                                   .arg(out->boundStates)
                                   .arg(Num(a), Num(r), Q(*ok ? out->why : *why))));
          useDepth_->setEnabled(false);
        } else {
          tuning_->setText(tr("V0 = <b>%1 MeV</b>, r0 = <b>%2 fm</b>: a = %3 (asked %4), r = %5 (asked %6).")
                               .arg(Num(out->depth, 10), Num(out->width, 10), Num(out->a, 8), Num(a, 8), Num(out->r, 7),
                                    Num(r, 7)));
          tuning_->setToolTip(tr("%1 bound state(s), as now; the zero-energy wave has %2 node(s).")
                                  .arg(out->boundStates)
                                  .arg(out->nodes));
          useDepth_->setEnabled(true);
        }
        emit computed();
      });
}

void PotentialPanel::useDepth() {
  if (depthRow_ < 0 || depthRow_ >= rows_.size() || !depth_.found) return;
  Row &r = rows_[depthRow_];
  r.line = true;
  r.wave.depth = QString::number(depth_.depth, 'g', 10).toStdString();
  r.wave.depthUnit = front::PotentialWave().depthUnit;  // the facade's unit of the depth found
  if (depthWithWidth_) {
    r.wave.width = QString::number(depth_.width, 'g', 10).toStdString();
    r.wave.widthUnit = front::PotentialWave().widthUnit;
  }
  r.edited = true;
  fillRow(depthRow_);
  waves_->setCurrentCell(depthRow_, kDepth);
  useDepth_->setEnabled(false);
  updateColumns();
  updateStates();
  edited();
  schedule();
}

void PotentialPanel::drawWave() {
  // only when the page is shown, or about to be: the curves of the selected pole (a worker computes them)
  const int pole = poles_->currentRow();
  if (!reportOk_ || pole < 0 || pole >= (int)report_.poles.size() || reportRow_ < 0 || reportRow_ >= rows_.size()) return;
  if (lowerTabs_->currentWidget() != wavePlot_ && !waveCurves_.isEmpty()) waveCurves_.clear();
  if (lowerTabs_->currentWidget() != wavePlot_) return;
  const std::string text = holder_->project().Text(), path = holder_->project().Path();
  const front::Record record = editedRecord();
  const int key = pair_, l = rows_[reportRow_].wave.l, twoJ = report_.twoJ;
  const front::PotentialPole p = report_.poles[pole];
  const double radius = report_.radius, rMax = std::max(20.0, 3.0 * radius);
  const int ticket = ++waveTicket_;
  auto curves = std::make_shared<QList<front::PotentialWaveCurve>>();
  auto why = std::make_shared<std::string>();
  worker_->submit(
      "wave function",
      [=](PhysicsSessionState &, const std::atomic<bool> &) {
        const front::Project copy = front::Project::FromText(text, path);
        front::PotentialWaveCurve c;
        if (front::PotentialWaveFunction(copy, record, key, l, twoJ, false, p.energy, p.nodes, rMax, c, *why)) *curves << c;
        // the potential's bound state with the pole's node count, when it has one (the state the pole's box state
        // turns into with the decaying exterior; what `subtract` names)
        if (front::PotentialWaveFunction(copy, record, key, l, twoJ, true, p.energy, p.nodes, rMax, c, *why)) *curves << c;
      },
      [=]() {
        if (ticket != waveTicket_) return;
        waveCurves_ = *curves;
        QList<PlotSeries> series;
        for (int i = 0; i < waveCurves_.size(); i++) {
          const front::PotentialWaveCurve &c = waveCurves_[i];
          PlotSeries s;
          s.label = i == 0 ? tr("box state, %1 node(s), E_c = %2 MeV").arg(c.nodes).arg(Num(c.energy, 5))
                           : tr("bound state, E_c = %1 MeV, ANC %2 fm^-1/2").arg(Num(c.energy, 6), Num(c.anc, 5));
          s.color = physicsqt::CurveColour(i);
          s.modelX = QVector<double>(c.r.begin(), c.r.end());
          s.modelY = QVector<double>(c.u.begin(), c.u.end());
          series << s;
        }
        wavePlot_->setSeries(series);
        wavePlot_->setMarkers({radius}, {tr("a_c")});
        wavePlot_->resetZoom();
        emit computed();
      });
}
