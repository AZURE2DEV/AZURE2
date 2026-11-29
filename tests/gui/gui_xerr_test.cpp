// The x error of a data set in the window (docs/upgrade/qt_gui.md section 11; field energy_error), without a display.
//   gui_xerr_test <source dir> <screenshot dir>
//  (a) the Segments tab's form of a data set shows the x error as one row, shown although the field is set rarely: a
//      drop-down none / file column / constant / percent ("none" for a record without the field), one tooltip;
//  (b) "file column" gives the columns a role energy_error[keV] (after the fourth column), the unit drop-down sets
//      that role's unit, "none" leaves the columns as they are; reverted, nothing is written;
//  (c) cap_g0 of T1 set to "constant 3 keV" through the widgets, applied, saved, reopened: the field reads
//      `constant 3 keV`; a calculation through the window; the Plot tab draws horizontal bars of half-width sigma_E
//      (the output's 10th column: 3 keV in c.m.) on cap_g0's points, none on cap_g1's, and the bars change the image;
//  (d) set back to none, applied and saved: the file is byte for byte the original.
// Screenshots: <dir>/xerr_segments_form.png, xerr_row.png, xerr_plot.png.  PASS/FAIL per check; exit 1 on a failure.
// First run: feature/upgrade-xerr, 2026-11-29; (c) fails with the horizontal bars not drawn (PlotWidget).
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>

#include <QApplication>
#include <QComboBox>
#include <QDir>
#include <QElapsedTimer>
#include <QImage>
#include <QLabel>
#include <QPainter>
#include <QScrollArea>
#include <QSettings>
#include <QTabWidget>

#include "AZURESetup.h"
#include "PlotTab.h"
#include "PlotWidget.h"
#include "ProjectHolder.h"
#include "RecordTabs.h"
#include "RecordsPanel.h"
#include "ValueEditor.h"
#include "XErrorEditor.h"
#include "azure2/front/Engine.h"

namespace fs = std::filesystem;
namespace front = azure2::front;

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

std::string Bytes(const fs::path &p) {
  std::ifstream in(p, std::ios::binary);
  std::ostringstream s;
  s << in.rdbuf();
  return s.str();
}

fs::path CopyProject(const fs::path &from, const fs::path &to) {
  fs::remove_all(to);
  fs::create_directories(to);
  fs::copy(from.parent_path(), to, fs::copy_options::recursive | fs::copy_options::skip_symlinks);
  for (const char *d : {"output", "checks"}) fs::remove_all(to / d);
  return to / from.filename();
}

std::string ValueOf(AZURESetup &w, const QString &name, const std::string &key) {
  for (const front::Record &r : w.holder()->records("data"))
    if (QString::fromStdString(r.name) == name) return r.Value(key);
  return "(no record)";
}

bool RunAndWait(AZURESetup &w, const QString &command, int limitMs = 600000) {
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

const PlotSeries *SeriesOf(const PlotWidget *plot, const QString &label) {
  for (const PlotSeries &s : plot->series())
    if (s.label == label) return &s;
  return nullptr;
}

int Finite(const QVector<double> &v) {
  int n = 0;
  for (double x : v) n += std::isfinite(x);
  return n;
}

QImage Render(const PlotWidget *plot) {
  QImage image(900, 600, QImage::Format_ARGB32);
  image.fill(Qt::white);
  QPainter p(&image);
  plot->render(p, image.rect());
  p.end();
  return image;
}

}  // namespace

int main(int argc, char **argv) {
  if (argc < 3) {
    std::cerr << "usage: gui_xerr_test <source dir> <screenshot dir>" << std::endl;
    return 2;
  }
  QApplication app(argc, argv);
  QCoreApplication::setOrganizationName("jina-test");
  QCoreApplication::setApplicationName("azure2-gui-xerr-test");
  QSettings().clear();
  const fs::path source = argv[1];
  const QString shots = QString::fromLocal8Bit(argv[2]);
  QDir().mkpath(shots);
  const fs::path work = fs::absolute("gui_xerr_work");
  fs::remove_all(work);
  const fs::path t1 = CopyProject(source / "tests/upgrade/T1/T1.azr", work / "T1");
  const std::string original = Bytes(t1);
  const QString file = QString::fromStdString(t1.string());

  AZURESetup w;
  w.resize(1400, 950);
  w.show();
  Spin(300);
  QString why;
  Check(w.readProjectFile(file, why), "T1 opened " + S(why));
  w.tabs()->setCurrentWidget(w.getSegmentsTab());
  RecordsPanel *data = w.getSegmentsTab()->records("data");
  Check(data != nullptr, "the Segments tab's data sets");
  if (!data) return 1;

  // (a) the row
  data->selectRecord("cap_g0");
  Spin(100);
  FieldEditor *xe = data->fieldEditor("energy_error");
  XErrorEditor *x = xe ? qobject_cast<XErrorEditor *>(xe->piece()) : nullptr;
  Check(x != nullptr && data->fieldRowShown("energy_error"), "(a) the x error's row shown on cap_g0's form");
  if (!x) return 1;
  QStringList items;
  for (int i = 0; i < x->sourceCombo()->count(); i++) items << x->sourceCombo()->itemText(i);
  Check(items == QStringList({"none", "file column", "constant", "percent"}) && x->source().isEmpty() && xe->text().isEmpty(),
        "(a) the choices: " + S(items.join(" / ")) + "; shown: " + S(x->sourceCombo()->currentText()));
  QStringList tips;
  for (QWidget *c : xe->findChildren<QWidget *>())
    if (!c->toolTip().isEmpty() && c->objectName() != "editAsText") tips << c->toolTip();
  for (int i = 0; i < x->sourceCombo()->count(); i++)
    if (!x->sourceCombo()->itemData(i, Qt::ToolTipRole).toString().isEmpty()) tips << "item " + QString::number(i);
  QString labelTip;
  for (QLabel *l : data->findChildren<QLabel *>())
    if (l->text().startsWith("x error")) labelTip = l->toolTip();
  Check(xe->toolTip() == XErrorToolTip() && labelTip == XErrorToolTip() && tips.isEmpty() &&
            XErrorToolTip() == "For point-to-point energy scatter. A common calibration offset of a whole data set is an "
                               "energy shift; beam spread and target thickness are experimental effects.",
        "(a) one tooltip, on the row and its label (others: " + S(tips.join(" | ")) + ")");

  // (b) file column and the columns
  {
    data->selectRecord("cap_g1");
    Spin(50);
    FieldEditor *xe1 = data->fieldEditor("energy_error");
    XErrorEditor *x1 = xe1 ? qobject_cast<XErrorEditor *>(xe1->piece()) : nullptr;
    FieldEditor *columns = data->fieldEditor("columns");
    if (x1 && columns) {
      x1->chooseSource("column");
      Check(xe1->text() == "column" && columns->text() == "E_lab[MeV] _ value error energy_error[keV]",
            "(b) file column: '" + S(xe1->text()) + "', the columns '" + S(columns->text()) + "'");
      x1->typeValue(QString(), "MeV");
      Check(columns->text() == "E_lab[MeV] _ value error energy_error[MeV]", "(b) its unit MeV: '" + S(columns->text()) + "'");
      x1->chooseSource(QString());
      Check(xe1->text().isEmpty() && columns->text() == "E_lab[MeV] _ value error energy_error[MeV]",
            "(b) none: the field left out, the columns as they are");
    } else {
      Check(false, "(b) cap_g1's x error and columns editors");
    }
    QMetaObject::invokeMethod(data, "revert");
    Check(w.holder()->project().Text() == original, "(b) reverted: nothing written");
  }

  // (c) constant 3 keV, saved, reopened, calculated, plotted
  data->selectRecord("cap_g0");
  Spin(50);
  xe = data->fieldEditor("energy_error");
  x = xe ? qobject_cast<XErrorEditor *>(xe->piece()) : nullptr;
  if (!x) return 1;
  x->chooseSource("constant");
  x->typeValue("3", "keV");
  Spin(100);
  Check(xe->text() == "constant 3 keV" && xe->message().isEmpty(), "(c) the widgets give '" + S(xe->text()) + "'");
  for (QWidget *up = xe->parentWidget(); up; up = up->parentWidget())  // the form scrolled to the row
    if (QScrollArea *area = qobject_cast<QScrollArea *>(up)) {
      area->ensureWidgetVisible(xe, 50, 120);
      break;
    }
  Spin(100);
  data->grab().save(shots + "/xerr_segments_form.png");
  xe->grab().save(shots + "/xerr_row.png");
  Check(data->applyForm(why, true), "(c) applied " + S(why));
  Check(w.writeProjectFile(file, why), "(c) saved " + S(why));
  Check(w.readProjectFile(file, why) && ValueOf(w, "cap_g0", "energy_error") == "constant 3 keV",
        "(c) reopened: energy_error '" + ValueOf(w, "cap_g0", "energy_error") + "'");
  data = w.getSegmentsTab()->records("data");
  data->selectRecord("cap_g0");
  Spin(50);
  xe = data->fieldEditor("energy_error");
  x = xe ? qobject_cast<XErrorEditor *>(xe->piece()) : nullptr;
  Check(x && x->source() == "constant" && x->sourceCombo()->currentText() == "constant", "(c) and shown as constant");

  Check(RunAndWait(w, "calculate"), "(c) calculated through the window");
  PlotTab *plotTab = w.getPlotTab();
  PlotWidget *plot = plotTab->plot();
  plotTab->selectRecords({"cap_g0", "cap_g1"});
  Spin(100);
  const PlotSeries *g0 = SeriesOf(plot, "cap_g0"), *g1 = SeriesOf(plot, "cap_g1");
  const double sigmaCm = 3e-3 * 12.0 / (12.0 + 1.00782503);  // 3 keV lab, in c.m. (nonrelativistic E_cm/E_lab)
  bool values = g0 && !g0->dataX.isEmpty() && Finite(g0->dataXError) == g0->dataX.size();
  double worst = 0;
  if (g0)
    for (double e : g0->dataXError) worst = std::max(worst, std::fabs(e / sigmaCm - 1));
  Check(values && worst < 1e-3, "(c) cap_g0: a horizontal bar on each of its " + std::to_string(g0 ? g0->dataX.size() : 0) +
                                    " points, half-width 3 keV c.m. (worst relative " + std::to_string(worst) + ")");
  Check(g1 && !g1->dataX.isEmpty() && Finite(g1->dataXError) == 0, "(c) cap_g1: none");
  {
    // the residual panel shows the terms of the chi-squared: (data - model) / the effective error (column 12 of the
    // run's AZUREOut rows of cap_g0, its first block); the vertical bar stays the y error (column 7)
    std::ifstream out(work / "T1" / "output" / "AZUREOut_aa=1_R=2.out");
    std::vector<std::vector<double>> rows;
    for (std::string line; std::getline(out, line);) {
      std::istringstream in(line);
      std::vector<double> r;
      for (double v; in >> v;) r.push_back(v);
      if (r.empty()) {
        if (!rows.empty()) break;
        continue;
      }
      rows.push_back(r);
    }
    double worstResidual = 0, worstBar = 0;
    bool differs = false;
    const bool shape = g0 && rows.size() == (std::size_t)g0->residual.size() && rows.size() == (std::size_t)g0->dataError.size() &&
                       !rows.empty() && rows[0].size() == 12;
    if (shape)
      for (std::size_t i = 0; i < rows.size(); i++) {
        const double eff = (rows[i][5] - rows[i][3]) / rows[i][11], plain = (rows[i][5] - rows[i][3]) / rows[i][6];
        worstResidual = std::max(worstResidual, std::fabs(g0->residual[(int)i] - eff) / std::max(1e-12, std::fabs(eff)));
        worstBar = std::max(worstBar, std::fabs(g0->dataError[(int)i] / rows[i][6] - 1));
        differs = differs || std::fabs(eff - plain) > 1e-6 * std::fabs(plain);
      }
    Check(shape && worstResidual < 1e-9 && differs,
          "(c) cap_g0's residuals are (data - model)/effective error, not over dy (worst relative " +
              std::to_string(worstResidual) + ")");
    Check(shape && worstBar < 1e-12, "(c) its vertical bars stay the y error");
  }
  plotTab->selectRecords({"cap_g1"});
  Spin(50);
  const int barsG1 = plot->xErrorBarsDrawn();
  plotTab->selectRecords({"cap_g0"});
  Spin(50);
  Check(plot->xErrorBarsDrawn() > 0 && barsG1 == 0,
        "(c) bars drawn: cap_g0 " + std::to_string(plot->xErrorBarsDrawn()) + ", cap_g1 " + std::to_string(barsG1));
  // a few points of cap_g0 close up, where 3 keV is wide; the image without the bars differs
  g0 = SeriesOf(plot, "cap_g0");
  if (g0 && g0->dataX.size() > 2) {
    const int k = g0->dataX.size() / 2;
    const double x0 = g0->dataX[k], y0 = g0->dataY[k];
    plot->zoomTo(QRectF(x0 - 0.1, y0 * 0.5, 0.2, y0));
    const QRectF view = plot->view();
    auto drawn = [&](bool bars) {  // the series as the tab gave them, with or without their x errors
      QList<PlotSeries> series = plot->series();
      if (!bars)
        for (PlotSeries &s : series) s.dataXError.clear();
      PlotWidget p;
      p.resize(plot->size());
      p.setSeries(series);
      p.zoomTo(view);
      return Render(&p);
    };
    const QImage with = drawn(true), plain = drawn(false);
    Check(drawn(true) == with, "(c) the plot drawn twice: the same image");
    Check(with != plain, "(c) the horizontal bars change the image");
    w.tabs()->setCurrentWidget(plotTab);
    Spin(200);
    plotTab->grab().save(shots + "/xerr_plot.png");
  } else {
    Check(false, "(c) cap_g0 has points to draw");
  }

  // (d) back to none: the original bytes
  w.tabs()->setCurrentWidget(w.getSegmentsTab());
  data = w.getSegmentsTab()->records("data");
  data->selectRecord("cap_g0");
  Spin(50);
  xe = data->fieldEditor("energy_error");
  x = xe ? qobject_cast<XErrorEditor *>(xe->piece()) : nullptr;
  if (x) x->chooseSource(QString());
  Check(x && xe->text().isEmpty() && data->applyForm(why, true) && ValueOf(w, "cap_g0", "energy_error").empty(),
        "(d) none: the field gone " + S(why));
  Check(w.writeProjectFile(file, why) && Bytes(t1) == original, "(d) saved: byte for byte the original " + S(why));

  std::cout << (failures ? "FAILED" : "ALL PASSED") << " (" << failures << " failure(s))" << std::endl;
  return failures ? 1 : 0;
}
