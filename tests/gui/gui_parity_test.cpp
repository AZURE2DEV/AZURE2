// The window's review of 2026-11-28 (docs/upgrade/qt_gui.md section 21): what a newcomer met, without a display.
//   gui_parity_test <source dir> <screenshot dir>
//  (a) Documentation > Show Documentation For Current Tab names the user guide's page of every tab (each page exists
//      under docs/source, each section anchor is a heading of its page), not the old program's long texts;
//  (b) a new project lives in the user's documents or home, not in the process's working directory; saved into another
//      folder (Save As) its relative paths are rewritten so that the copy reads the same data files (before, the
//      first project of a newcomer failed: "data file not found"), with a note that says so;
//  (c) a level added to a pair that has no channel radius yet: no crash (an uncaught exception ended the window);
//      the pair dialog refuses a decimal comma and a particle pair without a radius in a line of its own;
//  (d) the Fitting Settings tab fills its table when shown, with each level parameter's J^pi and energy; "Show Fitted
//      Values" and "Take ..." disabled until a fit wrote param.sav; after a fit its values are shown at once, a fixed
//      parameter without an "error" (param.sav's step); the Overview says where the fitted values are; a MINOS run's
//      param.errors shown as a column;
//  (e) the reaction rate of a rate run in the Plot tab (T9 against N_A<sigma v>), and the band of a curve through zero
//      on a log axis drawn as separate pieces (BandRuns: wedges across the panel before);
//  (f) the Pairs tab's Potential panel hidden in standard view while the project has no potential record, shown in
//      expert view and for a project with one; "Add Potential..." beside Duplicate shows it in standard view;
//  (g) short texts: the channels table's "Meaning" column and its tips, the forms' docs without "(section 3.4)", the
//      old-project question short with the engine's message under its details, the rate's temperatures "required,
//      or a file"; a failed run's first error in the status bar.
//  (h) "Take the Fitted Values as the New Start" writes the fit into the project (front::WriteFittedValues, the code
//      pyazr's save_fit uses): fit T1_start, take the values, save, reopen, calculate: the fit's chi-squared;
//  (i) Runtime Options' six run options (expert view only) reach the run's command line.
// PASS/FAIL per check; exit 1 on a failure.  First run: review/parity, 2026-11-28; (b) to (g) fail on 478a45cd.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>

#include <QAbstractItemModel>
#include <QAction>
#include <QApplication>
#include <QCheckBox>
#include <QDir>
#include <QDoubleSpinBox>
#include <QElapsedTimer>
#include <QFileInfo>
#include <QHeaderView>
#include <QLineEdit>
#include <QListWidget>
#include <QMessageBox>
#include <QPushButton>
#include <QRegularExpression>
#include <QSpinBox>
#include <QLabel>
#include <QSettings>
#include <QStandardPaths>
#include <QStatusBar>
#include <QTabWidget>
#include <QTableView>
#include <QTableWidget>
#include <QTest>
#include <QTimer>

#include "AZURESetup.h"
#include "azure2/front/Engine.h"
#include "AddPairDialog.h"
#include "ChannelsModel.h"
#include "FittingTab.h"
#include "LevelsTab.h"
#include "NotesBar.h"
#include "PairsModel.h"
#include "PairsTab.h"
#include "PlotTab.h"
#include "PlotWidget.h"
#include "PotentialPanel.h"
#include "RecordExtras.h"
#include "RunTab.h"
#include "ValueEditor.h"

namespace fs = std::filesystem;

namespace {

int failures = 0;

void Check(bool ok, const std::string &what) {
  std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
  if (!ok) failures++;
}

void Spin(int ms = 200) {
  QElapsedTimer t;
  t.start();
  while (t.elapsed() < ms) QApplication::processEvents(QEventLoop::AllEvents, 20);
}

std::string S(const QString &s) { return s.toStdString(); }

fs::path CopyProject(const fs::path &from, const fs::path &to) {
  fs::remove_all(to);
  fs::create_directories(to);
  fs::copy(from.parent_path(), to, fs::copy_options::recursive | fs::copy_options::skip_symlinks);
  for (const char *d : {"output", "checks"}) fs::remove_all(to / d);
  return to / from.filename();
}

bool RunAndWait(AZURESetup &w, const QString &command, int limitMs = 300000) {
  QString why;
  if (!w.runCommand(command, why)) {
    std::cout << "  (not started: " << S(why) << ")" << std::endl;
    return false;
  }
  QElapsedTimer t;
  t.start();
  while (w.running() && t.elapsed() < limitMs) Spin(100);
  Spin(300);
  return !w.running();
}

/// The headings of an .rst page as Sphinx makes their anchors ("The Plot tab" -> "the-plot-tab").
QStringList Anchors(const fs::path &rst) {
  QStringList out;
  std::ifstream in(rst);
  std::string previous, line;
  while (std::getline(in, line)) {
    const QString l = QString::fromStdString(line);
    if (l.size() >= 4 && QRegularExpression("^([=~^\"'-])\\1{3,}$").match(l).hasMatch() && !previous.empty()) {
      QString a = QString::fromStdString(previous).toLower().trimmed();
      a.replace(QRegularExpression("[^a-z0-9]+"), "-");
      out << a;
    }
    previous = line;
  }
  return out;
}

}  // namespace

int main(int argc, char **argv) {
  if (argc < 3) {
    std::cerr << "usage: gui_parity_test <source dir> <screenshot dir>" << std::endl;
    return 2;
  }
  QApplication app(argc, argv);
  QCoreApplication::setAttribute(Qt::AA_DontUseNativeDialogs, true);
  QCoreApplication::setOrganizationName("jina-test");
  QCoreApplication::setApplicationName("azure2-gui-parity-test");
  QSettings().clear();
  const fs::path source = argv[1];
  const QString shots = argv[2];
  QDir().mkpath(shots);
  const fs::path work = fs::absolute("gui_parity_work");
  fs::remove_all(work);
  fs::create_directories(work);

  AZURESetup w;
  w.resize(1280, 800);
  w.show();
  Spin(300);

  // (a) the documentation of each tab
  {
    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "docs");
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    bool all = w.hasProject();
    QStringList bad;
    for (int i = 0; i < w.tabs()->count(); i++) {
      const QString page = w.documentationPage(w.tabs()->widget(i));
      const QString file = page.section('#', 0, 0).replace(".html", ".rst");
      const QString anchor = page.section('#', 1);
      const fs::path rst = source / "docs/source" / file.toStdString();
      const bool ok = fs::exists(rst) && (anchor.isEmpty() || Anchors(rst).contains(anchor));
      if (!ok) bad << w.tabs()->tabText(i) + " -> " + page;
      all = all && ok;
    }
    Check(all, "(a) every tab's documentation page exists under docs/source " + S(bad.join(", ")));
    const QUrl url = w.documentationUrl(w.getLevelsTab());
    Check(url.toString().endsWith("user_guide/levels_channels.html") &&
              (url.scheme() == "https" || url.isLocalFile()),
          "(a) the Levels tab's page: " + S(url.toString()));
  }

  // (b) a new project, saved into a folder of its own
  {
    QMetaObject::invokeMethod(&w, "newProject");
    Spin(300);
    const QString dir = QFileInfo(w.holder()->path()).absolutePath();
    const QString docs = QStandardPaths::writableLocation(QStandardPaths::DocumentsLocation);
    Check(dir == QDir(docs).absolutePath() || dir == QDir::homePath(),
          "(b) a new project lives in the documents or home folder: " + S(w.holder()->path()));
    QStringList asked;  // a question would hang the test: answered Discard, and counted
    QTimer watch;
    QObject::connect(&watch, &QTimer::timeout, [&]() {
      if (QMessageBox *b = qobject_cast<QMessageBox *>(QApplication::activeModalWidget())) {
        asked << b->text();
        if (QAbstractButton *x = b->button(QMessageBox::Discard)) x->click();
        else b->reject();
      }
    });
    watch.start(50);
    w.closeProject();
    Spin(200);
    watch.stop();
    Check(asked.isEmpty() && !w.hasProject(), "(b) an untouched new project closes without a question");

    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "saveas");
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    const fs::path to = work / "saveas" / "copies" / "a b" / "T1.azr";
    fs::create_directories(to.parent_path());
    QString why;
    const bool written = w.writeProjectFile(QString::fromStdString(to.string()), why);
    const std::string file = w.holder()->project().Records("data").at(0).Value("file");
    const bool valid = w.holder()->project().Validate().ok;
    Check(written && file == "../../data/el_lab090.dat" && valid,
          "(b) saved into copies/a b/: the data files read from there (" + file + "), valid " + S(why));
    bool noted = false;
    for (const QString &n : w.notesBar()->notes()) noted = noted || n.contains("rewritten for its new folder");
    Check(noted, "(b) a note says the paths were rewritten");
  }

  // (c) a pair without a radius, then a level; the pair dialog
  {
    QMetaObject::invokeMethod(&w, "newProject");
    Spin(300);
    PairsData p{};
    p.lightJ = 0.5, p.lightPi = 1, p.lightZ = 1, p.lightM = 1.007825031898;
    p.heavyJ = 0, p.heavyPi = 1, p.heavyZ = 6, p.heavyM = 12;
    p.seperationEnergy = 1.943490064, p.channelRadius = 0, p.pairType = 0;
    w.getPairsTab()->addPair(p, 0, false);
    LevelsTab *levels = w.getLevelsTab();
    w.tabs()->setCurrentWidget(levels);
    Spin(200);
    QLineEdit *e = levels->addEnergyEdit();
    e->setFocus();
    QTest::keyClicks(e, "2.365");
    QTest::keyClick(e, Qt::Key_Return);
    Spin(300);
    Check(levels->getLevelsModel()->rowCount(QModelIndex()) == 1 && levels->getChannelsModel()->rowCount(QModelIndex()) == 1,
          "(c) a level added to a pair without a radius: no crash, its channel listed");

    bool refusedComma = false, stayed = false, saidRadius = false, accepted = false;
    QTimer::singleShot(200, [&]() {
      AddPairDialog *d = qobject_cast<AddPairDialog *>(QApplication::activeModalWidget());
      if (!d) return;
      d->chooseNucleus(d->light, "He", 4);
      d->chooseNucleus(d->heavy, "C", 12);
      d->fillFromMassTable();
      d->channelRadiusText->setText("5,5");
      d->accept();
      Spin(50);
      refusedComma = d->problemLabel()->isVisibleTo(d) && d->problemLabel()->text().contains("decimal point");
      stayed = d->isVisible();
      d->channelRadiusText->clear();
      d->accept();
      saidRadius = d->problemLabel()->text().contains("Channel radius");
      d->grab().save(shots + "/parity_pair_dialog_refused.png");
      d->channelRadiusText->setText("5.5");
      d->accept();
      accepted = !d->isVisible();
      if (d->isVisible()) {
        std::cout << "  (still refused: " << S(d->problemLabel()->text()) << ")" << std::endl;
        d->reject();
      }
    });
    QMetaObject::invokeMethod(w.getPairsTab(), "addPair");
    Check(refusedComma && stayed, "(c) the pair dialog: 5,5 refused with a line asking for a decimal point");
    Check(saidRadius, "(c) the pair dialog: a particle pair without a radius refused");
    Check(accepted && w.getPairsTab()->getPairsModel()->getPairs().last().channelRadius == 5.5,
          "(c) the pair dialog: 5.5 accepted");
    w.holder()->project();
  }

  // (d) the Fitting Settings tab
  {
    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "fit");
    QTimer discard;  // the unsaved new project of (c): its question answered "Discard"
    QObject::connect(&discard, &QTimer::timeout, [&]() {
      if (QMessageBox *b = qobject_cast<QMessageBox *>(QApplication::activeModalWidget()))
        if (QAbstractButton *x = b->button(QMessageBox::Discard)) x->click();
    });
    discard.start(50);
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    discard.stop();
    FittingTab *fitting = w.getFittingTab();
    w.tabs()->setCurrentWidget(fitting);
    Spin(800);
    QTableWidget *table = fitting->parameterTable();
    int energy2 = -1;
    for (int r = 0; r < table->rowCount(); r++)
      if (table->item(r, 0)->text() == "energy_2") energy2 = r;
    QPushButton *show = fitting->findChild<QPushButton *>("showFitted");
    Check(table->rowCount() > 10 && energy2 >= 0 && table->item(energy2, 12)->text().contains("MeV"),
          "(d) the table filled when shown, energy_2 is " + (energy2 >= 0 ? S(table->item(energy2, 12)->text()) : std::string("?")));
    Check(show && !show->isEnabled(), "(d) Show Fitted Values disabled before a fit");
    QSpinBox *calls = nullptr;
    for (QSpinBox *sp : fitting->findChildren<QSpinBox *>())
      if (sp->toolTip().contains("--max-calls")) calls = sp;
    if (calls) calls->setValue(200);
    const bool ran = RunAndWait(w, "fit");
    int fixedRow = -1, freeRow = -1;
    for (int r = 0; r < table->rowCount(); r++) {
      if (table->item(r, 3)->text() == "fixed" && fixedRow < 0) fixedRow = r;
      if (table->item(r, 3)->text() == "free" && freeRow < 0) freeRow = r;
    }
    Check(ran && fixedRow >= 0 && freeRow >= 0 && !table->item(freeRow, 9)->text().isEmpty() &&
              !table->item(fixedRow, 9)->text().isEmpty() && table->item(fixedRow, 10)->text().isEmpty() &&
              !table->item(freeRow, 10)->text().isEmpty(),
          "(d) after the fit its values are shown at once; a fixed parameter has no error column");
    Check(show && show->isEnabled(), "(d) Show Fitted Values enabled after the fit");
    w.tabs()->setCurrentIndex(0);
    Spin(500);
    QLabel *steps = w.findChild<QLabel *>("overviewStepsText");
    Check(steps && steps->text().contains("Fitting Settings"), "(d) the Overview says where the fitted values are");
    w.grab().save(shots + "/parity_overview_after_fit.png");
    // a MINOS run's errors beside them (param.errors written with param.sav)
    {
      std::ofstream out(t1.parent_path() / "output" / "param.errors");
      out << "  " << table->item(freeRow, 0)->text().toStdString() << "  1.0e+00  1.0e-02  2.0e-02\n";
    }
    QString why;
    fitting->readFitted(fitting->fittedFile(), why);
    Check(!table->isColumnHidden(11) && table->item(freeRow, 11)->text() == "-0.01 / +0.02",
          "(d) MINOS's interval shown: " + S(table->item(freeRow, 11)->text()));
    w.tabs()->setCurrentWidget(fitting);
    Spin(200);
    w.grab().save(shots + "/parity_fitting.png");
  }

  // (e) the rate in the Plot tab; a band through zero on a log axis
  {
    const fs::path out = fs::path(QFileInfo(w.holder()->path()).absolutePath().toStdString()) / "output";
    {
      std::ofstream rates(out / "reactionrates.out");
      rates << "                  T9                Rate\n                0.01        1.0e-20\n"
               "                 0.1            1.0e-08\n                   1            1.0e+00\n";
    }
    PlotTab *plot = w.getPlotTab();
    plot->refresh();
    plot->selectRate();
    w.tabs()->setCurrentWidget(plot);
    Spin(300);
    const QList<PlotSeries> &series = plot->plot()->series();
    Check(plot->hasRate() && series.size() == 1 && series[0].modelX.size() == 3 && series[0].modelY[2] == 1.0 &&
              plot->checkedRecords().isEmpty(),
          "(e) the rate drawn alone: 3 temperatures, no curve ticked beside it");
    w.grab().save(shots + "/parity_rate.png");
    PlotSeries s;
    s.modelX = {1, 2, 3, 4, 5, 6};
    s.modelY = {2, 3, -1, -2, 4, 5};
    s.bandLow = {1, 2, -2, -3, 3, 4};
    s.bandHigh = {3, 4, -0.5, -1, 5, 6};
    const QList<QPair<int, int>> logRuns = PlotWidget::BandRuns(s, false, true), linRuns = PlotWidget::BandRuns(s, false, false);
    Check(logRuns.size() == 2 && logRuns[0] == qMakePair(0, 1) && logRuns[1] == qMakePair(4, 5) && linRuns.size() == 1 &&
              linRuns[0] == qMakePair(0, 5),
          "(e) a band through zero on a log axis: two pieces (on a linear axis one)");
  }

  // (f) the Potential panel
  {
    PotentialPanel *panel = w.potentialPanel();
    RecordExtras *extras = w.getPairsTab()->findChild<RecordExtras *>();
    QTabWidget *tabs = extras ? extras->tabs() : nullptr;
    auto shown = [&]() { return tabs && tabs->isTabVisible(tabs->indexOf(panel)); };
    w.setExpertMode(false);
    Spin(100);
    const bool hiddenT1 = !shown();
    w.setExpertMode(true);
    Spin(100);
    const bool shownExpert = shown();
    w.setExpertMode(false);
    const fs::path t3 = CopyProject(source / "tests/upgrade/T3/T3.azr", work / "pot");
    w.open(QString::fromStdString(t3.string()));
    Spin(500);
    Check(hiddenT1 && shownExpert && shown(),
          "(f) the Potential panel: hidden for T1 in standard view, shown in expert view and for T3 (a potential record)");
    // a newcomer's way to a potential in standard view: "Add Potential..." beside Duplicate shows the panel
    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "pot1");
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    QPushButton *add = w.getPairsTab()->findChild<QPushButton *>("addPotential");
    const bool offered = add && !add->isHidden() && !shown();
    w.getPairsTab()->getPairsView()->selectRow(0);
    Spin(100);
    QTimer::singleShot(300, [&]() {  // the record pop-up of the new potential: closed unwritten
      if (QDialog *d = qobject_cast<QDialog *>(QApplication::activeModalWidget())) d->reject();
    });
    if (add) add->click();
    Spin(500);
    Check(offered && shown() && add->isHidden(),
          "(f) standard view, no potential: Add Potential... offered; clicked, the panel shows (and the button goes)");
  }

  // (g) short texts
  {
    ChannelsModel *cm = w.getLevelsTab()->getChannelsModel();
    Check(cm->headerData(ChannelsModel::MeaningColumn, Qt::Horizontal, Qt::DisplayRole).toString() == "Meaning" &&
              cm->headerData(6, Qt::Horizontal, Qt::ToolTipRole).toString().contains("ANC"),
          "(g) the channels table: Meaning, and the Value column's tip");
    Check(PlainDoc("Measured values of one quantity in one data file (section 3.4).") ==
                  "Measured values of one quantity in one data file." &&
              PlainDoc("Model values on a grid, without data (section 3.8, F20).") == "Model values on a grid, without data." &&
              PlainDoc("a value (1 or 2)") == "a value (1 or 2)",
          "(g) the forms' docs without the design notes' section numbers");
    const fs::path old = work / "old";
    fs::create_directories(old);
    fs::copy_file(source / "tests/convert/fixtures/history/energy_shift_2025_08/energy_shift_2025_08.azr",
                  old / "old.azr");
    QString text, details;
    QTimer::singleShot(300, [&]() {
      if (QMessageBox *b = qobject_cast<QMessageBox *>(QApplication::activeModalWidget())) {
        text = b->text();
        details = b->detailedText();
        b->grab().save(shots + "/parity_old_question.png");
        b->reject();
      }
    });
    w.open(QString::fromStdString((old / "old.azr").string()));
    Spin(300);
    Check(!text.isEmpty() && text.size() < 160 && details.contains("--convert"),
          "(g) the old project's question is short (" + std::to_string(text.size()) + " characters), the engine's "
          "message under its details");
    RunTab *run = w.getRunTab();
    run->setCommand("rate");
    Spin(100);
    QLineEdit *file = run->findChild<QWidget *>("option_temperature-file")
                          ? run->findChild<QWidget *>("option_temperature-file")->findChild<QLineEdit *>()
                          : nullptr;
    QDoubleSpinBox *tmin = run->findChild<QDoubleSpinBox *>("option_temperature-min");
    Check(file && tmin && file->placeholderText() == "or min, max, step" && tmin->specialValueText() == "required, or a file",
          "(g) the rate's temperatures: one way or the other ('" + (file ? S(file->placeholderText()) : std::string("?")) +
              "', '" + (tmin ? S(tmin->specialValueText()) : std::string("?")) + "')");
    run->setCommand("calculate");
    // a run that fails: the first error in the status bar
    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "fail");
    fs::remove(t1.parent_path() / "data" / "el_lab090.dat");
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    RunAndWait(w, "calculate");
    const QString status = w.statusBar()->currentMessage();
    Check(status.startsWith("The run failed") && status.contains("el_lab090"),
          "(g) a failed run says why in the status bar: " + S(status.left(160)));
  }

  // (h) the fit's values into the project: fit, take them, save, reopen, calculate gives the fit's chi-squared
  {
    const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1_start.azr", work / "write");
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    for (QSpinBox *sp : w.getFittingTab()->findChildren<QSpinBox *>())
      if (sp->toolTip().contains("--max-calls")) sp->setValue(400);
    const bool fitted = RunAndWait(w, "fit");
    const double fitChi = azure2::front::ReadLastRun(w.holder()->project()).totalChiSquared;
    const std::string before = w.holder()->project().Text();
    QString why;
    const bool written = w.writeFittedValues(false, why);
    const bool changed = w.holder()->project().Text() != before && w.holder()->project().Modified() && w.isWindowModified();
    const bool saved = written && w.writeProjectFile(w.holder()->path(), why);
    w.open(QString::fromStdString(t1.string()));
    Spin(500);
    // the parameter file of the fit is no start of the next run: the project's own values are
    w.getRunTab()->presetOption("--parameter-file=", "");
    const bool ran = RunAndWait(w, "calculate");
    const double again = azure2::front::ReadLastRun(w.holder()->project()).totalChiSquared;
    Check(fitted && written && changed && saved && ran && std::fabs(again - fitChi) <= 1e-6 * fitChi,
          "(h) fit, take the values, save, reopen, calculate: chi2 " + std::to_string(again) + " = the fit's " +
              std::to_string(fitChi) + " " + S(why));
  }

  // (i) the run's own options of Runtime Options (expert view): each reaches the run's command line
  {
    QStringList started;
    QObject::connect(&w, &AZURESetup::startWorker, [&](const QString &, const QStringList &options, const QString &, int) {
      started = options;
    });
    w.setRunSwitch("--fold-depth-steps=", "16");
    w.setRunSwitch("--refine-quadrature=", "2");
    w.setRunSwitch("--ec-table-nodes=", "60");
    w.setRunSwitch("--coulomb-table=", "/nonexistent/table.bin");
    w.setRunSwitch("--srim-data-dir=", "/nonexistent/srim");
    w.setRunSwitch("--options-file=", "opts.txt");
    const QStringList asked = w.runSwitchOptions();
    std::ofstream(fs::path(QFileInfo(w.holder()->path()).absolutePath().toStdString()) / "opts.txt") << "\n";
    RunAndWait(w, "calculate");
    bool all = asked.size() == 6;
    for (const QString &o : asked) all = all && started.contains(o);
    Check(all, "(i) the six run options on the run's command line: " + S(started.join(" ")));
    for (const auto &l : AZURESetup::runSwitchLabels()) w.setRunSwitch(l.first, QString());
    // the dialog: the six fields in expert view only
    auto fields = [&]() {
      int n = -1;
      QTimer::singleShot(300, [&]() {
        QWidget *d = QApplication::activeModalWidget();
        n = 0;
        if (d)
          for (QWidget *c : d->findChildren<QWidget *>())
            n += c->objectName().startsWith("runSwitch_");
        if (QDialog *dd = qobject_cast<QDialog *>(d)) dd->reject();
      });
      QMetaObject::invokeMethod(&w, "editOptions");
      return n;
    };
    w.setExpertMode(false);
    const int standard = fields();
    w.setExpertMode(true);
    const int expert = fields();
    w.setExpertMode(false);
    Check(standard == 0 && expert == 6, "(i) Runtime Options: the six fields in expert view (" + std::to_string(expert) +
                                             "), none in standard view (" + std::to_string(standard) + ")");
  }

  // (j) a level whose widths no reduced width gives (W_WIDTHS_OUT_OF_REACH): tests/ec_e1m1_phase/models/p_1.azr with
  //     its p + 16O ANC raised from 20 to 84.  Validate marks its row in the Levels tab (a tip with the engine's line);
  //     a calculation says it in the status bar and the Calculate tab's line and marks the row too.
  {
    const fs::path dir = work / "reach";
    fs::create_directories(dir / "output");
    fs::create_directories(dir / "checks");
    fs::copy(source / "tests/ec_e1m1_phase/models/data", dir / "data", fs::copy_options::recursive);
    std::ifstream in(source / "tests/ec_e1m1_phase/models/p_1.azr");
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string row = "0.5 -1 0.4996 1 1 1 1 2 1 1 1 20.0 ";
    const std::size_t at = text.find(row);
    if (at != std::string::npos) text.replace(at + row.size() - 5, 4, "84.0");
    std::ofstream((dir / "anc84.azr").string()) << text;
    w.open(QString::fromStdString((dir / "anc84.azr").string()));
    Spin(500);
    QMetaObject::invokeMethod(&w, "validate");
    Spin(300);
    LevelsModel *levels = w.getLevelsTab()->getLevelsModel();
    auto markedRow = [&]() {
      for (int r = 0; r < levels->rowCount(QModelIndex()); r++)
        if (!levels->markOf(r).isEmpty()) return r;
      return -1;
    };
    const int afterValidate = markedRow();
    const bool tip = afterValidate >= 0 &&
                     levels->data(levels->index(afterValidate, 4), Qt::ToolTipRole).toString().contains("|gamma^2|") &&
                     levels->getLevels().at(afterValidate).energy == 0.4996;
    Check(at != std::string::npos && tip, "(j) Validate marks the 1/2- level at 0.4996 MeV in the Levels tab with a tip");
    Check(!w.isWindowModified(), "(j) the marks are no edit: the project is not modified");
    w.getLevelsTab()->setLevelMarks({});
    const bool ran = RunAndWait(w, "calculate");
    const QString status = w.statusBar()->currentMessage(), line = w.getRunTab()->progressText();
    Check(ran && status.contains("1 level(s) with widths out of reach") && line.contains("widths out of reach") &&
              markedRow() == afterValidate,
          "(j) a calculation: the status bar (" + S(status) + "), the Calculate tab (" + S(line) + ") and the row");
  }

  std::cout << (failures ? "FAILED: " : "ok: ") << failures << " failure(s)" << std::endl;
  w.holder()->project();
  return failures ? 1 : 0;
}
