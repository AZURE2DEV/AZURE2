// The Potential panel of the Particle Pairs tab and the Levels tab's check of the partial waves (docs/upgrade/qt_gui.md
// section 20), headless:  gui_potential_test <source dir> [<screenshot dir>]
// On a copy of tests/potential_background/models/bound_level_a40.azr (3He + 4He, the Gaussian potential VD in seven
// waves, each with `background interior`, the p3/2 one with `subtract 1`; a 3/2- level at the potential's bound state):
//  (a) the pair selected: the panel shows its record and its seven waves; Apply without an edit and a save move no byte;
//  (b) off and on: the record becomes comment lines, the project stays valid, on again gives the text byte for byte;
//  (c) each mode writes the record as the engine reads it: exterior only, exterior + interior (the B kept), none
//      (only bound_state) refused with the engine's words, capture interior from its box, central (the line removed);
//  (d) the pole table of the p3/2 wave equals the facade's (front::PotentialWaveOf, itself equal to the session's
//      AZUREAPI numbers: api_front (h)), the subtracted pole marked; the 3/2- level beside it;
//  (e) tuning: the depth for a0 = 40 fm (scipy's brentq 65.28518406 MeV), used and applied, the read-out then a0 = 40;
//      the depth binding the 3/2- level: the written 83.589554 MeV with the potential's ANC 4.0932 beside the level's;
//  (f) the Levels tab: without the 1/2+ level the panel warns that the s wave is left out; the check lists 1/2+ and its
//      blank level brings it back (widths 0, fixed); with includeAllJPi switched on from the check the s wave is in,
//      and the save writes includeAllJPi=1 and maxOrbitalMomentum;
//  (g) screenshots of the panel and of the check.
// PASS/FAIL per check; exit 1 on a failure.
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

#include <QAbstractButton>
#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QElapsedTimer>
#include <QLabel>
#include <QLineEdit>
#include <QListWidget>
#include <QMessageBox>
#include <QPushButton>
#include <QTableView>
#include <QTableWidget>
#include <QTimer>

#include "AZURESetup.h"
#include "ChannelsModel.h"
#include "LevelsModel.h"
#include "LevelsTab.h"
#include "PairsTab.h"
#include "PartialWavesDialog.h"
#include "PhysicsForms.h"
#include "PhysicsTab.h"
#include "PlotWidget.h"
#include "PotentialPanel.h"
#include "ProjectHolder.h"

namespace fs = std::filesystem;
namespace front = azure2::front;

namespace {

int failures = 0;

void Check(bool ok, const std::string &what) {
  std::cout << (ok ? "PASS " : "FAIL ") << what << std::endl;
  if (!ok) failures++;
}

std::string Bytes(const fs::path &p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream s;
  s << in.rdbuf();
  return s.str();
}

fs::path CopyProject(const fs::path &projectFile, const fs::path &to) {
  fs::remove_all(to);
  fs::create_directories(to);
  fs::copy(projectFile.parent_path(), to, fs::copy_options::recursive | fs::copy_options::skip_symlinks);
  for (const char *d : {"output", "checks"}) fs::create_directories(to / d);
  return to / projectFile.filename();
}

void Spin(int ms = 50) {
  QElapsedTimer t;
  t.start();
  while (t.elapsed() < ms) QApplication::processEvents(QEventLoop::AllEvents, 10);
}

/// Until the panel's computations end (60 s at most).
bool Settle(PotentialPanel *p) {
  QElapsedTimer t;
  t.start();
  Spin(30);
  while (p->busy() && t.elapsed() < 60000) Spin(30);
  Spin(30);
  return !p->busy();
}

/// The table row of the wave (l, J as shown); -1 when none.
int WaveRow(PotentialPanel *p, int l, const QString &J) {
  QTableWidget *t = p->wavesTable();
  for (int r = 0; r < t->rowCount(); r++)
    if (t->item(r, 0) && t->item(r, 0)->text() == QString::number(l) && t->item(r, 1)->text() == J) return r;
  return -1;
}

/// The wave fields of the project's record `name`.
std::vector<std::string> Waves(const front::Project &p, const std::string &name) {
  std::vector<std::string> out;
  for (const front::Record &r : p.Records("potentials"))
    if (r.name == name)
      for (const front::Field &f : r.fields)
        if (f.key == "wave") out.push_back(f.value);
  return out;
}

bool Has(const std::vector<std::string> &v, const std::string &s) {
  for (const std::string &x : v)
    if (x == s) return true;
  return false;
}

}  // namespace

int main(int argc, char **argv) {
  if (argc < 2) {
    std::cerr << "usage: gui_potential_test <source dir> [<screenshot dir>]" << std::endl;
    return 2;
  }
  QApplication app(argc, argv);
  QCoreApplication::setAttribute(Qt::AA_DontUseNativeDialogs, true);
  QCoreApplication::setOrganizationName("jina-test");
  QCoreApplication::setApplicationName("azure2-gui-potential-test");
  const fs::path source = argv[1];
  const QString shots = argc > 2 ? QString::fromLocal8Bit(argv[2]) : QString();
  if (!shots.isEmpty()) fs::create_directories(shots.toStdString());
  const fs::path work = fs::absolute("gui_potential_work");
  const fs::path file = CopyProject(source / "tests/potential_background/models/bound_level_a40.azr", work / "model");
  const std::string original = Bytes(file);
  // message boxes (none expected) are answered so that no modal dialog blocks the test
  QTimer boxes;
  boxes.setInterval(50);
  QObject::connect(&boxes, &QTimer::timeout, []() {
    if (QMessageBox *m = qobject_cast<QMessageBox *>(QApplication::activeModalWidget())) {
      std::cout << "note: a message box: " << m->text().toStdString() << std::endl;
      m->reject();
    }
  });
  boxes.start();

  AZURESetup w;
  w.resize(1500, 1000);
  w.show();
  QString why;
  Check(w.readProjectFile(QString::fromStdString(file.string()), why), "opened bound_level_a40 (" + why.toStdString() + ")");
  w.tabs()->setCurrentWidget(w.getPairsTab());
  PotentialPanel *panel = w.potentialPanel();
  Check(panel != nullptr, "the Pairs tab has the Potential panel");
  w.getPairsTab()->getPairsView()->selectRow(0);
  Spin(100);
  Settle(panel);

  // (a)
  Check(panel->pair() == 1 && panel->hasRecord() && panel->recordOn() && panel->onCheck()->isChecked(),
        "(a) pair 1 selected: its potential he3he4, on");
  int lines = 0;
  for (int r = 0; r < panel->wavesTable()->rowCount(); r++) {
    QComboBox *mode = qobject_cast<QComboBox *>(panel->wavesTable()->cellWidget(r, PotentialPanel::kMode));
    lines += mode && mode->currentIndex() == PotentialPanel::ExteriorInterior;
  }
  Check(panel->wavesTable()->rowCount() == 7 && lines == 7, "(a) seven waves, each exterior + interior (" +
                                                                std::to_string(panel->wavesTable()->rowCount()) + ")");
  Check(panel->apply(why) && w.writeProjectFile(QString::fromStdString(file.string()), why) && Bytes(file) == original,
        "(a) Apply without an edit and a save: byte for byte");

  // (b) off and on
  panel->onCheck()->setChecked(false);
  Spin(50);
  const std::string offText = w.holder()->project().Text();
  Check(!panel->recordOn() && w.holder()->project().Records("potentials").empty() &&
            offText.find("#off potential he3he4") != std::string::npos && w.holder()->project().Validate().ok,
        "(b) off: the record kept as comment lines, the project valid");
  Check(panel->messagesLabel()->text().contains("switched off"), "(b) the panel says the potential is off");
  panel->onCheck()->setChecked(true);
  Spin(50);
  Check(panel->recordOn() && w.holder()->project().Text() == original, "(b) on again: the text byte for byte");
  Settle(panel);

  // (c) the modes
  const int s = WaveRow(panel, 0, "1/2");
  Check(s >= 0, "(c) the s wave's row");
  panel->setMode(s, PotentialPanel::Exterior);
  {
    std::vector<std::string> edited;
    for (const front::Field &f : panel->editedRecord().fields)
      if (f.key == "wave") edited.push_back(f.value);
    Check(Has(edited, "l 0 J 1/2 depth 67.5 MeV width 2.5200031651 fm"), "(c) exterior only: the line without background");
  }
  panel->setMode(WaveRow(panel, 0, "1/2"), PotentialPanel::ExteriorInterior);
  Check(panel->apply(why) && w.holder()->project().Text() == original,
        "(c) exterior + interior again before Apply: B kept, the text as it was");
  panel->setMode(WaveRow(panel, 0, "1/2"), PotentialPanel::Exterior);
  Check(panel->apply(why) && Has(Waves(w.holder()->project(), "he3he4"), "l 0 J 1/2 depth 67.5 MeV width 2.5200031651 fm"),
        "(c) exterior only applied: written so (" + why.toStdString() + ")");
  panel->setMode(WaveRow(panel, 0, "1/2"), PotentialPanel::ExteriorInterior);
  Check(panel->apply(why) && Has(Waves(w.holder()->project(), "he3he4"),
                                 "l 0 J 1/2 depth 67.5 MeV width 2.5200031651 fm background interior boundary 0"),
        "(c) exterior + interior on a line without one: background interior boundary 0 (B to be set)");
  {
    front::Project back = front::Project::FromText(original, file.string());
    for (const front::Record &r : back.Records("potentials")) w.holder()->setRecord("potentials", r, why);
    Spin(50);
  }
  {
    const int r = WaveRow(panel, 2, "5/2");
    QTableWidgetItem *cap = panel->wavesTable()->item(r, PotentialPanel::kCapture);
    cap->setCheckState(Qt::Checked);
    Spin(20);
    Check(panel->apply(why) &&
              Has(Waves(w.holder()->project(), "he3he4"),
                  "l 2 J 5/2 depth 69.0 MeV width 2.5200031651 fm background interior boundary 0.0 capture interior"),
          "(c) capture interior from its box: written");
    panel->wavesTable()->item(WaveRow(panel, 2, "5/2"), PotentialPanel::kCapture)->setCheckState(Qt::Unchecked);
    Spin(20);
    Check(panel->apply(why) && w.holder()->project().Text() == original, "(c) capture interior off: the text as it was");
  }
  {
    const int r = WaveRow(panel, 3, "7/2");
    panel->wavesTable()->setCurrentCell(r, 2);
    panel->setMode(r, PotentialPanel::PointCoulomb);
    Settle(panel);
    const QString m = panel->messagesLabel()->text();
    // the engine's words; its code only in expert view (qt_gui.md section 19.9: no internal key in the standard view)
    Check(m.contains("only bound_state") && !m.contains("E_POTENTIAL_WAVE"),
          "(c) none (only bound_state) without a capture interior: the engine's refusal shown: " + m.toStdString().substr(0, 200));
    w.setExpertMode(true);
    panel->refresh();
    Settle(panel);
    Check(panel->messagesLabel()->text().contains("E_POTENTIAL_WAVE"), "(c) expert view: with the engine's code");
    w.setExpertMode(false);
    panel->setMode(WaveRow(panel, 3, "7/2"), PotentialPanel::Central);
    Check(panel->apply(why) && Waves(w.holder()->project(), "he3he4").size() == 6,
          "(c) central: the line removed (" + std::to_string(Waves(w.holder()->project(), "he3he4").size()) + " waves)");
    panel->revertButton()->click();
    Spin(20);
    w.holder()->project();
  }
  // back to the opened text (the central edit was applied: restore the file's record)
  {
    front::Project back = front::Project::FromText(original, file.string());
    for (const front::Record &r : back.Records("potentials")) w.holder()->setRecord("potentials", r, why);
    Spin(50);
    Check(w.holder()->project().Text() == original, "(c) the record restored");
  }
  Settle(panel);

  // (d) the poles of the p3/2 wave
  {
    const int r = WaveRow(panel, 1, "3/2");
    panel->wavesTable()->setCurrentCell(r, 2);
    Settle(panel);
    front::PotentialWaveReport ref;
    const front::PairPotential pp = front::PotentialOfPair(w.holder()->project(), 1);
    std::string refWhy;
    front::PotentialWaveOf(w.holder()->project(), pp.record, 1, 1, 3, -1000.0, 30.0, ref, refWhy);
    QTableWidget *t = panel->polesTable();
    bool same = panel->reportOk() && t->rowCount() == (int)ref.poles.size() && !ref.poles.empty();
    int subtracted = -1;
    for (int i = 0; same && i < t->rowCount(); i++) {
      same = t->item(i, 0)->text().toInt() == ref.poles[i].nodes &&
             t->item(i, 1)->text() == QString::number(ref.poles[i].energy, 'g', 7) &&
             t->item(i, 3)->text() == QString::number(ref.poles[i].gamma2, 'g', 5);
      if (t->item(i, 5)->text().startsWith("subtracted")) subtracted = t->item(i, 0)->text().toInt();
    }
    Check(same && subtracted == 1, "(d) p3/2: " + std::to_string(t->rowCount()) + " poles as the facade gives them, node 1 "
                                   "marked subtracted");
    Check(panel->levelsTable()->rowCount() == 1 && panel->levelsTable()->item(0, 3)->text().contains("4.093154"),
          "(d) the 3/2- level beside the poles with its ANC");
    if (!shots.isEmpty()) panel->window()->grab().save(shots + "/potential_panel_p32.png");

    // (e) binding the 3/2- level
    Check(panel->bindButton()->isEnabled() && panel->bindCombo()->count() == 1, "(e) the 3/2- level offered to bind");
    panel->bindButton()->click();
    Settle(panel);
    const front::PotentialDepth &d = panel->depthFound();
    Check(d.found && std::fabs(d.depth / 83.589554 - 1) < 1e-6 && std::fabs(d.anc - 4.0931604450) < 2e-4 &&
              panel->tuningLabel()->text().contains("4.09315"),
          "(e) the depth binding 3/2-: " + std::to_string(d.depth) + " MeV, the potential's ANC " + std::to_string(d.anc) +
              " beside the level's");
  }
  {
    const int r = WaveRow(panel, 0, "1/2");
    panel->wavesTable()->setCurrentCell(r, 2);
    Settle(panel);
    Check(panel->reportOk() && std::fabs(panel->report().a - 30.953078) < 1e-3 && panel->readOutLabel()->text().contains("30.95"),
          "(e) the s wave's own a0 read out: " + std::to_string(panel->report().a) + " fm (scipy 30.953078)");
    panel->lengthEdit()->setText("40");
    panel->lengthButton()->click();
    Settle(panel);
    const front::PotentialDepth d = panel->depthFound();
    Check(d.found && std::fabs(d.depth / 65.28518406 - 1) < 1e-6 && d.boundStates == 2,
          "(e) the depth for a0 = 40 fm: " + std::to_string(d.depth) + " MeV (brentq 65.28518406), two bound states kept");
    // depth and range: scipy's (a, r) of (70 MeV, 2.4 fm) (physics/tests/data/potential_tuning.csv)
    panel->rangeAEdit()->setText("40.70517885783");
    panel->rangeREdit()->setText("0.9983639931671");
    panel->rangeButton()->click();
    Settle(panel);
    const front::PotentialDepth dw = panel->depthFound();
    Check(dw.found && std::fabs(dw.depth / 70.0 - 1) < 3e-4 && std::fabs(dw.width / 2.4 - 1) < 3e-4 && dw.boundStates == 2 &&
              panel->tuningLabel()->text().contains("asked"),
          "(e) depth and width for scipy's (a, r): " + std::to_string(dw.depth) + " MeV, " + std::to_string(dw.width) +
              " fm (70, 2.4), the achieved a and r beside the asked");
    if (!shots.isEmpty()) panel->window()->grab().save(shots + "/potential_panel_range.png");
    panel->rangeREdit()->setText("5");
    panel->rangeAEdit()->setText("30.95");
    panel->rangeButton()->click();
    Settle(panel);
    Check(!panel->depthFound().found && !panel->useDepthButton()->isEnabled() &&
              panel->tuningLabel()->text().contains("r runs from"),
          "(e) r = 5 fm out of reach: said so, nothing to use");
    panel->lengthButton()->click();
    Settle(panel);
    if (!shots.isEmpty()) panel->window()->grab().save(shots + "/potential_panel_tuning.png");
    panel->useDepthButton()->click();
    Settle(panel);
    Check(std::fabs(panel->report().a - 40.0) < 1e-4, "(e) used: the read-out gives a0 = " + std::to_string(panel->report().a));
    Check(panel->apply(why) && Waves(w.holder()->project(), "he3he4")[0].find("depth 65.2851") != std::string::npos,
          "(e) applied: " + Waves(w.holder()->project(), "he3he4")[0]);
    front::Project back = front::Project::FromText(original, file.string());
    for (const front::Record &rec : back.Records("potentials")) w.holder()->setRecord("potentials", rec, why);
    Spin(50);
  }

  // (f) the Levels tab: the 1/2+ level removed
  LevelsTab *levels = w.getLevelsTab();
  {
    const QList<LevelsData> all = levels->getLevelsModel()->getLevels();
    int row = -1;
    for (int i = 0; i < all.size(); i++)
      if (all[i].jValue == 0.5 && all[i].piValue == 1) row = i;
    levels->removeLevels({row}, false);
    Spin(50);
    Settle(panel);
    const QString m = panel->messagesLabel()->text();
    Check(m.contains("Left out of the calculation") && m.contains("l = 0 (1/2+)"),
          "(f) the panel warns: the s wave is left out (no 1/2+ level, includeAllJPi off)");
    if (!shots.isEmpty()) {
      w.tabs()->setCurrentWidget(w.getPairsTab());
      Spin(100);
      w.grab().save(shots + "/potential_panel_left_out.png");
    }
    levels->showPartialWaves();
    Spin(50);
    PartialWavesDialog *d = levels->partialWavesDialog();
    QListWidget *list = d->list();
    Check(list->count() >= 1 && list->item(0)->text().startsWith("1/2") && d->explanation()->text().contains("includeAllJPi"),
          "(f) the check lists 1/2+ and names includeAllJPi: " + (list->count() ? list->item(0)->text().toStdString() : ""));
    if (!shots.isEmpty()) d->grab().save(shots + "/levels_partial_waves.png");
    for (int i = 0; i < list->count(); i++) list->item(i)->setCheckState(i == 0 ? Qt::Checked : Qt::Unchecked);
    const int before = list->count();
    d->addBlankButton()->click();
    Spin(50);
    int blank = -1;
    const QList<LevelsData> now = levels->getLevelsModel()->getLevels();
    for (int i = 0; i < now.size(); i++)
      if (now[i].jValue == 0.5 && now[i].piValue == 1) blank = i;
    bool zero = blank >= 0 && now[blank].isFixed == 1 && now[blank].energy == 50.0;
    int channels = 0;
    for (const ChannelsData &c : levels->getChannelsModel()->getChannels())
      if (c.levelIndex == blank) {
        channels++;
        zero = zero && c.reducedWidth == 0.0 && c.isFixed == 1;
      }
    Check(zero && channels == 1 && d->list()->count() == before - 1,
          "(f) a blank 1/2+ level at 50 MeV: its width 0, energy and width fixed; the list one shorter");
    Settle(panel);
    Check(!panel->messagesLabel()->text().contains("Left out"), "(f) the panel's warning gone");
    // the other remedy: without the level, includeAllJPi switched on from the check
    levels->removeLevels({blank}, false);
    Spin(50);
    levels->showPartialWaves();
    d->switchOnButton()->click();
    Spin(50);
    Settle(panel);
    Check(levels->includeAllJPi() && !panel->messagesLabel()->text().contains("Left out") &&
              panel->wavesTable()->item(WaveRow(panel, 0, "1/2"), PotentialPanel::kIncluded)->text() == "yes",
          "(f) includeAllJPi on from the check: the s wave is in the calculation");
    Check(w.writeProjectFile(QString::fromStdString(file.string()), why) &&
              w.holder()->configValue("includeAllJPi") == "1" &&
              w.holder()->configValue("maxOrbitalMomentum") == QString::number(levels->maxL()),
          "(f) saved: includeAllJPi=1 and maxOrbitalMomentum=" + std::to_string(levels->maxL()));
    front::Project saved;
    std::string w2;
    Check(front::Project::Open(file.string(), saved, w2) && saved.Validate().ok, "(f) the saved project is valid");
    if (!shots.isEmpty()) {
      w.tabs()->setCurrentWidget(levels);
      Spin(100);
      w.grab().save(shots + "/levels_tab.png");
      w.tabs()->setCurrentWidget(w.getPairsTab());
      Spin(100);
      w.grab().save(shots + "/pairs_tab_potential.png");
    }
  }
  // (g)-(n): the review of 2026-11-28 (qt_gui.md section 20.5), on fresh copies
  {
    const fs::path a40 = CopyProject(source / "tests/potential_background/models/bound_level_a40.azr", work / "review");
    const std::string a40Bytes = Bytes(a40);
    Check(w.readProjectFile(QString::fromStdString(a40.string()), why), "(g) opened a fresh copy");
    w.tabs()->setCurrentWidget(w.getPairsTab());
    w.getPairsTab()->getPairsView()->selectRow(0);
    Spin(100);
    Settle(panel);
    // (g) an edit not applied is not lost: the window shows the project modified, a save writes it
    QTableWidget *t = panel->wavesTable();
    const int s0 = WaveRow(panel, 0, "1/2");
    Check(!w.isWindowModified() && !panel->hasPendingEdits(), "(g) opened: not modified");
    t->item(s0, PotentialPanel::kDepth)->setText("70,5");  // a decimal comma
    Spin(20);
    Check(panel->hasPendingEdits() && w.isWindowModified() && panel->applyButton()->isEnabled(),
          "(g) a depth typed, not applied: the window marks the project modified");
    Check(w.writeProjectFile(QString::fromStdString(a40.string()), why) &&
              Has(Waves(w.holder()->project(), "he3he4"), "l 0 J 1/2 depth 70.5 MeV width 2.5200031651 fm background interior boundary 0.0") &&
              Bytes(a40).find("depth 70.5 MeV") != std::string::npos && !w.isWindowModified(),
          "(g) the save writes the edit (\"70,5\" as 70.5) and clears the mark (" + why.toStdString() + ")");
    // (h) values that are not numbers are refused in the panel, naming the wave; nothing is written
    const std::string before = w.holder()->project().Text();
    for (const char *bad : {"abc", "1e400", "nan", "-"}) {
      t->item(WaveRow(panel, 0, "1/2"), PotentialPanel::kDepth)->setText(bad);
      Spin(20);
      const QString m = panel->messagesLabel()->text();
      Check(m.contains("is not a number") && m.contains("l = 0, J = 1/2") && !panel->hasPendingEdits(),
            std::string("(h) depth \"") + bad + "\" refused, naming the wave, nothing pending");
    }
    // a value the engine refuses (depth 0): its words, naming the record and field; Apply and a save refuse it
    t->item(WaveRow(panel, 0, "1/2"), PotentialPanel::kDepth)->setText("0");
    Settle(panel);
    QString m = panel->messagesLabel()->text();
    Check(m.contains("he3he4") && m.contains("positive"), "(h) depth 0: the engine's refusal shown: " + m.toStdString().substr(0, 160));
    Check(!panel->apply(why) && why.contains("positive") && w.holder()->project().Text() == before,
          "(h) Apply refuses it with the engine's words: " + why.toStdString());
    Check(!w.writeProjectFile(QString::fromStdString(a40.string()), why) && Bytes(a40).find("depth 70.5 MeV") != std::string::npos,
          "(h) a save refuses it too, the file untouched: " + why.toStdString());
    panel->revertButton()->click();
    Spin(20);
    Check(!panel->hasPendingEdits() && !w.isWindowModified(), "(h) Revert drops it");
    // (i) the potential itself in the panel: depth, form, Coulomb radius
    auto typeInto = [&](QLineEdit *e, const QString &text) {
      e->setText(text);
      e->setModified(true);
      emit e->editingFinished();
      Spin(20);
    };
    Check(panel->formCombo()->currentData().toString() == "gaussian" && panel->depthEdit()->text() == "67.5" &&
              panel->widthEdit()->isVisibleTo(panel) && !panel->radiusEdit()->isVisibleTo(panel) &&
              panel->coulombEdit()->text() == "3.095",
          "(i) the central term shown: Gaussian, 67.5 MeV, its width, R_C 3.095 fm");
    Check(!panel->matchingEdit()->isVisibleTo(panel) && !panel->stepEdit()->isVisibleTo(panel),
          "(i) matching radius and step at their defaults: hidden in standard view");
    typeInto(panel->depthEdit(), "60");
    typeInto(panel->coulombEdit(), "3,2");
    front::Record edited = panel->editedRecord();
    Check(edited.Value("central") == "gaussian depth 60 MeV width 2.5200031651 fm" && edited.Value("coulomb_radius") == "3.2 fm",
          "(i) depth 60 and R_C \"3,2\": " + edited.Value("central") + "; " + edited.Value("coulomb_radius"));
    typeInto(panel->depthEdit(), "abc");
    Check(panel->messagesLabel()->text().contains("Depth") && panel->editedRecord().Value("central") == edited.Value("central"),
          "(i) a depth that is not a number: refused, the last one kept");
    panel->formCombo()->setCurrentIndex(0);
    emit panel->formCombo()->activated(0);
    Spin(20);
    Check(panel->editedRecord().Value("central") == "woods_saxon depth 60 MeV radius 2.5200031651 fm diffuseness 0.65 fm" &&
              panel->radiusEdit()->isVisibleTo(panel) && !panel->widthEdit()->isVisibleTo(panel),
          "(i) Woods-Saxon chosen: R from the width, a = 0.65 fm: " + panel->editedRecord().Value("central"));
    Settle(panel);
    Check(panel->messagesLabel()->text().contains("width"), "(i) the waves' own Gaussian widths now refused by the engine");
    panel->revertButton()->click();
    Spin(20);
    w.setExpertMode(true);
    Spin(20);
    Check(panel->matchingEdit()->isVisibleTo(panel) && panel->matchingEdit()->text() == "15", "(i) expert view: the matching radius");
    typeInto(panel->matchingEdit(), "20");
    Check(panel->editedRecord().Value("matching_radius") == "20 fm" && panel->apply(why) &&
              w.holder()->project().Text().find("matching_radius 20 fm") != std::string::npos,
          "(i) the matching radius 20 fm applied");
    w.setExpertMode(false);
    Spin(20);
    Check(panel->matchingEdit()->isVisibleTo(panel), "(i) standard view: the matching radius shown while it is not 15 fm");
    // (j) the columns: those of a background shown here (every wave has one), the Woods-Saxon geometry hidden
    Check(!t->isColumnHidden(PotentialPanel::kBoundary) && !t->isColumnHidden(PotentialPanel::kCapture) &&
              t->isColumnHidden(PotentialPanel::kRadius) && t->isColumnHidden(PotentialPanel::kChargeE1),
          "(j) standard view: B_bg and Capture shown (in use), a wave's radius and q E1 hidden");
    // (k) a line for an l and J that has one: the existing row, no second line
    const int n = (int)Waves(w.holder()->project(), "he3he4").size();
    const int again = panel->addWave(1, "3/2");
    Check(again == WaveRow(panel, 1, "3/2") && panel->apply(why) && (int)Waves(w.holder()->project(), "he3he4").size() == n,
          "(k) Add wave for l = 1, J = 3/2 again: its row, no second line");
    // (l) the tuning: a bound state at a typed E_x; one above the threshold is said in a sentence
    {
      panel->wavesTable()->setCurrentCell(WaveRow(panel, 1, "3/2"), PotentialPanel::kMode);
      Settle(panel);
      panel->bindEnergyEdit()->setText("5");
      panel->bindButton()->click();
      Spin(20);
      const QString said = panel->tuningLabel()->text();
      Check(said.contains("not below the pair's threshold") && !panel->useDepthButton()->isEnabled(),
            "(l) E_x = 5 MeV above the threshold: said so: " + said.toStdString().substr(0, 140));
      panel->bindEnergyEdit()->setText("0,13171326106300008");
      panel->bindButton()->click();
      Settle(panel);
      Check(panel->depthFound().found && std::fabs(panel->depthFound().depth / 83.589554 - 1) < 1e-6 &&
                panel->tuningLabel()->text().contains("4.09315"),
            "(l) E_x typed with a comma, the level's: the depth 83.5896 MeV and the level's ANC beside");
      panel->wavesTable()->setCurrentCell(WaveRow(panel, 0, "1/2"), PotentialPanel::kMode);
      Settle(panel);
      // a solve whose answer comes after the record was read again (Revert, another pair) is dropped
      panel->wavesTable()->setCurrentCell(WaveRow(panel, 0, "1/2"), PotentialPanel::kMode);
      Settle(panel);
      Check(panel->rangeButton()->isEnabled(), "(l) the s wave: depth and width can be solved");
      panel->rangeAEdit()->setText("40.70517885783");
      panel->rangeREdit()->setText("0.9983639931671");
      panel->rangeButton()->click();
      panel->reload();
      Settle(panel);
      Check(!panel->depthFound().found && !panel->useDepthButton()->isEnabled(),
            "(l) a solve answered after the record was read again: dropped, nothing to use");
      panel->lengthEdit()->setText("x");
      panel->lengthButton()->click();
      Check(panel->tuningLabel()->text().contains("Type the scattering length"), "(l) a scattering length that is not a number: said so");
    }
  }
  // (m) T3: two identical alpha particles have no odd-l wave; a potential added to another pair is valid at once;
  //     leaving a pair applies its edits
  {
    const fs::path t3 = CopyProject(source / "tests/upgrade/T3/T3.azr", work / "t3");
    Check(w.readProjectFile(QString::fromStdString(t3.string()), why), "(m) opened T3");
    w.tabs()->setCurrentWidget(w.getPairsTab());
    w.getPairsTab()->getPairsView()->selectRow(0);
    Spin(100);
    Settle(panel);
    QStringList ls;
    for (int r = 0; r < panel->wavesTable()->rowCount(); r++) ls << panel->wavesTable()->item(r, PotentialPanel::kL)->text();
    Check(ls.join(",") == "0,2,4" && !panel->messagesLabel()->text().contains("Left out"),
          "(m) a+a: the waves l = 0, 2, 4 only (" + ls.join(",").toStdString() + "), nothing left out");
    Check(panel->wavesTable()->isColumnHidden(PotentialPanel::kBoundary) && panel->wavesTable()->isColumnHidden(PotentialPanel::kSubtract),
          "(m) no background in T3: B_bg and Subtract hidden in standard view");
    panel->depthEdit()->setText("12");
    panel->depthEdit()->setModified(true);
    emit panel->depthEdit()->editingFinished();
    Spin(20);
    w.getPairsTab()->getPairsView()->selectRow(1);  // p + 7Li: the a+a edit is applied on leaving
    Spin(100);
    Settle(panel);
    bool applied = false;
    for (const front::Record &r : w.holder()->project().Records("potentials"))
      if (r.name == "a4He") applied = r.Value("central") == "woods_saxon depth 12 MeV radius 3 fm diffuseness 0.6 fm";
    Check(applied && panel->pair() == 2, "(m) another pair selected: the edit of a+a written into the project");
    Check(!panel->hasRecord() && panel->createButton()->isVisible(), "(m) p+7Li: no potential, \"Add potential\" offered");
    panel->createButton()->click();
    Spin(50);
    Settle(panel);
    front::Record added;
    for (const front::Record &r : w.holder()->project().Records("potentials"))
      if (r.Value("pair") == "p+7Li") added = r;
    bool errors = false;
    for (const front::Diagnostic &d : w.holder()->project().Validate().diagnostics)
      errors = errors || (d.severity == "error" && d.record == added.name);
    Check(panel->hasRecord() && added.name == "potential_p7Li" && added.Value("central") == "woods_saxon depth 50 MeV radius 3.641 fm diffuseness 0.65 fm" &&
              added.Value("coulomb_radius") == "3.641 fm" && !errors && QApplication::activeModalWidget() == nullptr,
          "(m) Add potential: a record the engine takes at once, no dialog: " + added.Value("central"));
  }
  // (n) a pair whose label another pair shares (Tumino: 12C+12C under keys 1 and 6): the new record names its key
  {
    front::Project tumino;
    std::string w3;
    front::Project::Open((source / "examples/c12c12_tumino2018/c12c12_tumino2018.azr").string(), tumino, w3);
    front::Record r6;
    Check(front::NewPotentialRecord(tumino, 6, r6, w3) && r6.Value("pair_key") == "6", "(n) key 6 of 12C+12C: pair_key 6 written");
    tumino.SetRecord("potentials", r6, w3);
    Check(front::PotentialOfPair(tumino, 6).found && !front::PotentialOfPair(tumino, 1).found,
          "(n) the record is pair 6's, not pair 1's");
    front::Record again;
    Check(!front::NewPotentialRecord(tumino, 6, again, w3), "(n) a second one for pair 6 refused: " + w3);
  }
  // (o) the Physics tab's Channels page on a pair whose potential depends on J (wave lines with their own J): 2J
  //     "none" draws the lowest J and says so, instead of the engine's refusal on the page's first drawing
  {
    const fs::path a40 = CopyProject(source / "tests/potential_background/models/bound_level_a40.azr", work / "physics");
    Check(w.readProjectFile(QString::fromStdString(a40.string()), why), "(o) opened a copy for the Physics tab");
    PhysicsTab *tab = w.findChild<PhysicsTab *>();
    w.tabs()->setCurrentWidget(tab);
    tab->showPage(PhysicsTab::Channels);
    auto idle = [tab]() {
      QElapsedTimer t;
      t.start();
      do {
        Spin(30);
        if (!tab->busy()) {
          Spin(30);
          if (!tab->busy()) return true;
        }
      } while (t.elapsed() < 120000);
      return false;
    };
    idle();
    physicsqt::ChannelsPage *cp = tab->channelsPage();
    cp->findChild<QPushButton *>("channelsDraw")->click();
    idle();
    const QString status = cp->panel()->status();
    Check(cp->panel()->plot()->series().size() == 1 && status.contains("2J = 1 taken") && !status.contains("E_SO_NEEDS_J"),
          "(o) channels of h+4He, l = 0, 2J none: drawn for J = 1/2, said so: " + status.toStdString());
  }
  // (p) a level on the potential's own state, the wave without `subtract` (bound_level_nosub): the engine's validation
  //     warns without a run (W_LEVEL_DOUBLES_POTENTIAL), and the panel says it in its one-line messages
  {
    const fs::path nosub = CopyProject(source / "tests/potential_background/models/bound_level_nosub.azr", work / "nosub");
    Check(w.readProjectFile(QString::fromStdString(nosub.string()), why), "(p) opened bound_level_nosub");
    w.tabs()->setCurrentWidget(w.getPairsTab());
    w.getPairsTab()->getPairsView()->selectRow(0);
    Spin(100);
    Settle(panel);
    const QString m = panel->messagesLabel()->text();
    Check(m.contains("3/2- level at E_x = 0.13171326 MeV lies within one width of a bound state") && m.contains("subtract") &&
              !m.contains("W_LEVEL_DOUBLES_POTENTIAL"),
          "(p) the panel: the level on the potential's bound state, counted twice: " + m.toStdString().substr(0, 160));
    w.setExpertMode(true);
    panel->refresh();
    Settle(panel);
    Check(panel->messagesLabel()->text().contains("W_LEVEL_DOUBLES_POTENTIAL"), "(p) expert view: with its code");
    w.setExpertMode(false);
  }
  // (q) the page "Wave function": the selected pole's box state normalised inside a_c, and the potential's bound state
  //     with the pole's node count when it has one, the channel radius marked
  {
    const fs::path a40 = CopyProject(source / "tests/potential_background/models/bound_level_a40.azr", work / "wave");
    Check(w.readProjectFile(QString::fromStdString(a40.string()), why), "(q) opened a copy");
    w.tabs()->setCurrentWidget(w.getPairsTab());
    w.getPairsTab()->getPairsView()->selectRow(0);
    Spin(100);
    Settle(panel);
    panel->wavesTable()->setCurrentCell(WaveRow(panel, 1, "3/2"), PotentialPanel::kMode);
    Settle(panel);
    panel->wavePages()->setCurrentWidget(panel->wavePlot());
    Settle(panel);
    const auto &c = panel->waveCurves();
    auto norm = [](const front::PotentialWaveCurve &x) {
      double s = 0;
      for (std::size_t i = 1; i < x.r.size(); i++) s += 0.5 * (x.r[i] - x.r[i - 1]) * (x.u[i] * x.u[i] + x.u[i - 1] * x.u[i - 1]);
      return s;
    };
    Check(c.size() == 2 && std::fabs(norm(c[0]) - 1) < 1e-3 && std::fabs(c[0].r.back() - 4.0) < 1e-9 && c[0].nodes == 0 &&
              std::fabs(norm(c[1]) - 1) < 1e-3 && c[1].anc > 0 && panel->wavePlot()->series().size() == 2 &&
              panel->wavePlot()->markers().size() == 1 && panel->wavePlot()->markers()[0] == 4.0,
          "(q) the deepest p3/2 pole: its box state to a_c = 4 fm and the bound state, both normalised; a_c marked");
    panel->polesTable()->setCurrentCell(1, 0);
    Settle(panel);
    Check(c.size() == 2 && c[0].nodes == 1 && std::fabs(c[1].energy + 1.4548867) < 1e-5 && std::fabs(c[1].anc - 4.09316) < 1e-4,
          "(q) the subtracted pole (node 1): the bound state at -1.4548867 MeV with the ANC 4.09316 (scipy 4.0931604): " +
              (c.size() == 2 ? std::to_string(c[0].nodes) + " " + std::to_string(c[0].energy) + " " + std::to_string(c[1].energy) + " " + std::to_string(c[1].anc) : std::to_string(c.size())));
    int above = -1;
    for (int i = 0; i < panel->polesTable()->rowCount(); i++)
      if (panel->report().poles[i].energy > 0) above = i;
    panel->polesTable()->setCurrentCell(above, 0);
    Settle(panel);
    Check(above >= 0 && c.size() == 1 && panel->wavePlot()->series().size() == 1,
          "(q) a pole of more nodes than the potential has bound states: its box state only");
    if (!shots.isEmpty()) panel->window()->grab().save(shots + "/potential_panel_wave_function.png");
  }
  std::cout << (failures ? "FAILED " : "all passed ") << failures << std::endl;
  return failures ? 1 : 0;
}
