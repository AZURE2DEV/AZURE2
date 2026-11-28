#ifndef POTENTIALPANEL_H
#define POTENTIALPANEL_H

#include <functional>
#include <vector>

#include <QList>
#include <QMap>
#include <QString>
#include <QWidget>

#include "azure2/front/Engine.h"

class PhysicsWorker;
class PlotWidget;
class ProjectHolder;

QT_BEGIN_NAMESPACE
class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QLineEdit;
class QPushButton;
class QTabWidget;
class QTableWidget;
class QTimer;
QT_END_NAMESPACE

/*!
 * The Potential panel of the Particle Pairs tab (docs/upgrade/qt_gui.md section 20): the `potential` record of the pair
 * selected in the tab, wave by wave, with what the potential creates and what it gives by itself.
 *
 *  - on/off: the record switched off is kept in the file as comment lines (Project::SetRecordOn), so that switching it
 *    on restores it byte for byte;
 *  - the potential itself: the central term (form, depth, radius and diffuseness or width) and the Coulomb radius; the
 *    matching radius and the step in expert view or when they differ from their defaults;
 *  - a table of the partial waves: every `wave` line of the record and a row per l without one, each with its mode
 *    (central potential, exterior only, exterior + interior = `background interior`, none = `only bound_state`), its
 *    depth and geometry, B_bg, `subtract n`, `capture interior`, the interior charges, and whether the wave is in the
 *    calculation at all (an active level of its J^pi, or includeAllJPi: front::PartialWaveStates); a column no row
 *    uses is shown in expert view only;
 *  - the poles: the box states of the selected wave at the channel radius (front::PotentialWaveOf: E_p, E_x, gamma_p^2,
 *    theta^2, nodes, the subtracted one marked) beside the project's levels of the same J^pi;
 *  - tuning: the wave's own a and r and bound states (read out as it is edited), the depth for a chosen a (the branch of
 *    the current number of bound states), the depth and Gaussian width for a chosen a and r (the same branch), the depth
 *    that binds the wave at a chosen E_x below threshold (a level's, or typed) with the potential's ANC.
 * The engine's messages of the edited record (Validate of a copy, the set-up's checks of the wave) are shown as they
 * come.  Edits are held until Apply, leaving the pair, or the window's save, run or validation (AZURESetup::commitTabs),
 * which write the record with Project::SetRecord (an unchanged line keeps its text); while they are held the window
 * shows the project as modified.  Every computation runs in a worker thread (PhysicsWorker); the window never waits.
 */
class PotentialPanel : public QWidget {
  Q_OBJECT

 public:
  /// What the panel needs of the window: the Levels tab's unsaved state and how to write the Pairs and Levels tabs'
  /// rows into the project before the engine reads it.
  struct Hooks {
    std::function<bool(QString &why)> commitLevels;
    std::function<std::vector<azure2::front::LevelRow>()> levelRows;
    std::function<bool()> includeAllJPi;
    std::function<int()> maxOrbitalMomentum;  ///< the key's l as the engine will read it (-1: the rows')
    std::function<int()> maxL;                ///< the Levels tab's maximum l (the waves listed without a line)
  };
  /// The modes of a wave (the Mode column's items, in order).
  enum Mode { Central = 0, Exterior = 1, ExteriorInterior = 2, PointCoulomb = 3 };
  /// The columns of the waves' table.
  enum Column { kL = 0, kJ, kMode, kDepth, kWidth, kRadius, kDiffuseness, kBoundary, kSubtract, kCapture, kChargeE1,
                kChargeE2, kIncluded, kColumns };

  PotentialPanel(ProjectHolder *holder, Hooks hooks, QWidget *parent = nullptr);
  ~PotentialPanel() override;

  /// Show the potential of pair `pairKey` (<levels> key; 0 none), `label` in nuclear notation.  Edits not applied are
  /// dropped: the window applies them first (leave()).
  void setPair(int pairKey, const QString &label);
  int pair() const { return pair_; }
  /// Read the record again (after the project changed elsewhere); the edits not applied are dropped.
  void reload();
  /// Standard or expert view (docs/upgrade/qt_gui.md section 19.4).
  void setExpertMode(bool on);

  /// The record as the panel holds it (the waves and fields as edited).
  azure2::front::Record editedRecord() const;
  bool hasRecord() const { return hasRecord_; }
  bool recordOn() const { return on_; }
  /// Edits not yet written into the project.
  bool hasPendingEdits() const;
  /// Write the edited record into the project; false with the reason.
  bool apply(QString &why);
  /// Before the pair or the project changes: the edits written (true when there are none); false with the reason,
  /// shown in the panel.
  bool leave(QString &why);
  /// A computation is running.
  bool busy() const;

  // ---- the widgets (the tests drive them) ----
  QCheckBox *onCheck() const { return onCheck_; }
  QTableWidget *wavesTable() const { return waves_; }
  QTableWidget *polesTable() const { return poles_; }
  QTableWidget *levelsTable() const { return levels_; }
  QLabel *messagesLabel() const { return messages_; }
  QLabel *readOutLabel() const { return readOut_; }
  QLabel *waveTitle() const { return waveTitle_; }
  QLabel *titleLabel() const { return title_; }
  /// The selected wave's pages: poles and levels, tuning, wave function.
  QTabWidget *wavePages() const { return lowerTabs_; }
  /// The page "Wave function": u(r) of the selected pole's box state and of the potential's bound state with its node
  /// count (when there is one), the channel radius marked; the curves drawn (empty before the first answer).
  PlotWidget *wavePlot() const { return wavePlot_; }
  const QList<azure2::front::PotentialWaveCurve> &waveCurves() const { return waveCurves_; }
  QLineEdit *lengthEdit() const { return lengthEdit_; }
  QPushButton *lengthButton() const { return lengthButton_; }
  QLineEdit *rangeAEdit() const { return rangeA_; }
  QLineEdit *rangeREdit() const { return rangeR_; }
  QPushButton *rangeButton() const { return rangeButton_; }
  QComboBox *bindCombo() const { return bindCombo_; }
  QLineEdit *bindEnergyEdit() const { return bindEnergy_; }
  QPushButton *bindButton() const { return bindButton_; }
  QLabel *tuningLabel() const { return tuning_; }
  QPushButton *useDepthButton() const { return useDepth_; }
  QPushButton *applyButton() const { return apply_; }
  QPushButton *revertButton() const { return revert_; }
  QPushButton *addWaveButton() const { return addWave_; }
  QPushButton *createButton() const { return create_; }
  QPushButton *editButton() const { return edit_; }
  /// The potential itself: the form (data "woods_saxon" / "gaussian") and its numbers, the Coulomb radius, and the
  /// expert fields matching radius and step.
  QComboBox *formCombo() const { return form_; }
  QLineEdit *depthEdit() const { return depthC_; }
  QLineEdit *radiusEdit() const { return radiusC_; }
  QLineEdit *diffusenessEdit() const { return diffC_; }
  QLineEdit *widthEdit() const { return widthC_; }
  QLineEdit *coulombEdit() const { return coulombC_; }
  QLineEdit *matchingEdit() const { return matchC_; }
  QLineEdit *stepEdit() const { return stepC_; }
  /// The last report of the selected wave (valid when `reportOk()`), the last depth found.
  const azure2::front::PotentialWaveReport &report() const { return report_; }
  bool reportOk() const { return reportOk_; }
  const azure2::front::PotentialDepth &depthFound() const { return depth_; }
  /// The partial waves of the table's row `row` as the engine will take them.
  std::vector<azure2::front::PartialWaveState> waveStates(int row) const;

  /// Set a row's mode (as the Mode column's drop-down does).
  void setMode(int row, Mode mode);
  /// Add a wave line (l, J; "" every J) as "Add wave..." does; returns its row (the existing line's row when the
  /// record has one for that l and J).
  int addWave(int l, const QString &J);

 signals:
  /// A computation's answer is on screen (the selected wave's report, a depth, the record's messages).
  void computed();
  /// The edits not applied came or went (the window's modified mark).
  void pendingChanged();

 public slots:
  /// Compute the selected wave again (after an edit, a change of the levels).
  void refresh();
  /// The Levels tab changed (a level, the limits, includeAllJPi): the waves' states and the selected wave again.
  void levelsChanged();

 private:
  struct Row {
    bool line = false;         ///< a `wave` field of the record (else: the central potential in this l)
    int field = -1;            ///< its place among the record's fields (-1: a new line)
    QString original;          ///< the field's text as read ("" for a new line)
    bool edited = false;
    azure2::front::PotentialWave wave;
  };
  void buildRows();
  void fillTable();
  void fillRow(int row);
  void fillPotential();
  void updateColumns();
  int currentRow() const;
  int requestTwoJ(const Row &row) const;
  QString rowText(const Row &row) const;
  void cellEdited(int row, int column);
  void modeChosen(int row, int index);
  void potentialEdited();
  void setFieldEdit(const QString &key, const QString &value);
  void switchOn(bool on);
  void showReport();
  void showMessages();
  void findLength();
  void findBinding();
  void findRange();
  void useDepth();
  void drawWave();
  void createPotential();
  void editRecord();
  void addWaveAsked();
  void removeWaveLine();
  void revert();
  void schedule();
  void edited();
  void updateStates();
  QString jpiText(int twoJ, int parity) const;
  QString waveName(const Row &row) const;
  /// The panel's help (InTabDocs.cpp), shown by its "?" button.
  static const QString helpText;

  ProjectHolder *holder_;
  Hooks hooks_;
  PhysicsWorker *worker_;
  QTimer *debounce_;
  int pair_ = 0;
  QString pairLabel_;
  bool hasRecord_ = false, on_ = true, expert_ = false;
  azure2::front::Record record_;  ///< as read
  azure2::front::PotentialCentral central_;  ///< the central term as edited
  QMap<QString, QString> fieldEdits_;  ///< central, coulomb_radius, matching_radius, step as edited (key -> value)
  QList<Row> rows_;
  bool filling_ = false;
  bool pendingShown_ = false;  ///< hasPendingEdits() as last told (pendingChanged)
  QString inputError_;         ///< a value typed that is not a number (shown until the next edit)
  int reportRow_ = -1;
  azure2::front::PotentialWaveReport report_;
  bool reportOk_ = false;
  QString reportWhy_;
  QStringList recordMessages_;
  azure2::front::PotentialDepth depth_;
  int depthRow_ = -1;
  bool depthWithWidth_ = false;  ///< the depth found comes with a width (depth and range)
  int ticket_ = 0;
  int depthTicket_ = 0;
  int waveTicket_ = 0;  ///< the wave function's computation whose answer is awaited
  QList<azure2::front::PotentialWaveCurve> waveCurves_;  ///< the tuning's solve whose answer is awaited

  QLabel *title_, *messages_, *readOut_, *tuning_, *waveTitle_, *busy_, *spinOrbit_;
  QCheckBox *onCheck_;
  QPushButton *create_, *edit_, *addWave_, *removeWave_, *apply_, *revert_;
  QTableWidget *waves_, *poles_, *levels_;
  QTabWidget *lowerTabs_;
  PlotWidget *wavePlot_;
  QDoubleSpinBox *eMax_;
  QWidget *potentialBox_;
  QComboBox *form_;
  QLineEdit *depthC_, *radiusC_, *diffC_, *widthC_, *coulombC_, *matchC_, *stepC_;
  QList<QWidget *> wsWidgets_, gaussWidgets_, matchWidgets_, stepWidgets_;
  QLineEdit *lengthEdit_, *rangeA_, *rangeR_, *bindEnergy_;
  QPushButton *lengthButton_, *bindButton_, *useDepth_, *rangeButton_;
  QComboBox *bindCombo_;
};

#endif
