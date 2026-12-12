// The Plot tab's drawing with QPainter (PlotWidget.h).
#include "PlotWidget.h"
#include "Notation.h"

#include "PlotAxis.h"

#include <algorithm>
#include <cmath>

#include <QFile>
#include <QFileInfo>
#include <QWheelEvent>
#include <QImage>
#include <QMouseEvent>
#include <QPainter>
#include <QPainterPath>
#include <QPdfWriter>
#include <QRubberBand>
#include <QSvgGenerator>

namespace {

/// A pole label placed at the bottom of a panel (PlotWidget::render, markerLabelRects).
struct MarkerLabel {
  QRect box;
  QString text;
};

/// The labels in x order, each in the lowest of four rows where its box (with a 4 px gap) overlaps none already
/// placed; a label with no free row, or outside the panel, is left out.
template <typename MapX>
QList<MarkerLabel> MarkerLabelsOf(const QVector<double> &xs, const QStringList &labels, const QRect &r,
                                  const QFontMetrics &fm, MapX mapX, bool logX) {
  QVector<int> order;
  for (int i = 0; i < xs.size(); i++)
    if (std::isfinite(xs[i]) && !(logX && xs[i] <= 0) && !labels.value(i).isEmpty()) order << i;
  std::sort(order.begin(), order.end(), [&xs](int a, int b) { return xs[a] < xs[b]; });
  const int kRows = 4, h = fm.height() + 2;
  double rowEnd[kRows] = {-1e300, -1e300, -1e300, -1e300};
  QList<MarkerLabel> out;
  for (int i : order) {
    const double px = mapX(xs[i]);
    const int w = fm.horizontalAdvance(labels[i]) + 6;
    const int left = (int)std::lround(px) + 2;
    if (px < r.left() || px > r.right() || left + w > r.right()) continue;
    for (int row = 0; row < kRows; row++)
      if (left > rowEnd[row]) {
        out.push_back({QRect(left, r.bottom() - 3 - (row + 1) * h, w, h), labels[i]});
        rowEnd[row] = left + w + 4;
        break;
      }
  }
  return out;
}


const int kLeft = 78, kRight = 16, kTop = 14, kBottom = 44, kGap = 30;

double Log(double v) { return std::log10(v); }

using plotaxis::LinearTicks;
using plotaxis::LogTicks;
using plotaxis::TickText;

void Marker(QPainter &p, int shape, QPointF c, double r) {
  switch (shape % 5) {
    case 1: p.drawRect(QRectF(c.x() - r, c.y() - r, 2 * r, 2 * r)); break;
    case 2: p.drawPolygon(QPolygonF({c + QPointF(0, -r - 1), c + QPointF(r + 1, 0), c + QPointF(0, r + 1), c + QPointF(-r - 1, 0)})); break;
    case 3: p.drawPolygon(QPolygonF({c + QPointF(0, -r - 1), c + QPointF(r + 1, r), c + QPointF(-r - 1, r)})); break;
    case 4: p.drawPolygon(QPolygonF({c + QPointF(0, r + 1), c + QPointF(r + 1, -r), c + QPointF(-r - 1, -r)})); break;
    default: p.drawEllipse(c, r, r);
  }
}

}  // namespace

QList<QPair<int, int>> PlotWidget::BandRuns(const PlotSeries &s, bool logX, bool logY) {
  QList<QPair<int, int>> out;
  int start = -1;
  const int n = std::min(s.modelX.size(), std::min(s.bandLow.size(), s.bandHigh.size()));
  for (int i = 0; i <= n; i++) {
    const bool ok = i < n && std::isfinite(s.modelX[i]) && std::isfinite(s.bandHigh[i]) && std::isfinite(s.bandLow[i]) &&
                    (!logY || s.bandHigh[i] > 0) && (!logX || s.modelX[i] > 0);
    if (ok && start < 0) start = i;
    if (!ok && start >= 0) {
      if (i - 1 > start) out << qMakePair(start, i - 1);
      start = -1;
    }
  }
  return out;
}

PlotWidget::PlotWidget(QWidget *parent) : QWidget(parent) {
  setObjectName("plotWidget");
  setMinimumSize(320, 240);
  setAutoFillBackground(true);
  setMouseTracking(true);
  setFocusPolicy(Qt::WheelFocus);
  setToolTip(tr("Wheel: zoom about the cursor (Ctrl: x only, Shift: y only).  Left drag: zoom to a rectangle.  Right "
                "or middle drag, or Shift + left drag: pan.  Double-click: the whole range."));
}

void PlotWidget::setSeries(const QList<PlotSeries> &series) {
  series_ = series;
  resetZoom();
}

void PlotWidget::setAxisTitles(const QString &x, const QString &y) {
  xTitle_ = x;
  yTitle_ = y;
  update();
}

void PlotWidget::setLogX(bool on) {
  logX_ = on;
  resetZoom();
}

void PlotWidget::setLogY(bool on) {
  logY_ = on;
  resetZoom();
}

void PlotWidget::setShowBand(bool on) {
  band_ = on;
  resetZoom();
}

void PlotWidget::setShowResiduals(bool on) {
  residuals_ = on;
  update();
}

void PlotWidget::setMarkers(const QVector<double> &x, const QStringList &labels) {
  markersX_ = x;
  markerLabels_ = labels;
  update();
}

void PlotWidget::setShowLegend(bool on) {
  legend_ = on;
  update();
}

bool PlotWidget::usable(double x, double y) const {
  return std::isfinite(x) && std::isfinite(y) && (!logX_ || x > 0) && (!logY_ || y > 0);
}

QRectF PlotWidget::dataRange() const {
  double x0 = INFINITY, x1 = -INFINITY, y0 = INFINITY, y1 = -INFINITY;
  auto take = [&](double x, double y) {
    if (!usable(x, y)) return;
    x0 = std::min(x0, x);
    x1 = std::max(x1, x);
    y0 = std::min(y0, y);
    y1 = std::max(y1, y);
  };
  for (const PlotSeries &s : series_) {
    for (int i = 0; i < s.dataX.size(); i++) {
      take(s.dataX[i], s.dataY[i]);
      if (i < s.dataError.size() && std::isfinite(s.dataError[i])) {
        take(s.dataX[i], s.dataY[i] + s.dataError[i]);
        if (!logY_ || s.dataY[i] - s.dataError[i] > 0) take(s.dataX[i], s.dataY[i] - s.dataError[i]);
      }
      const double ex = s.dataXError.value(i, NAN);
      if (std::isfinite(ex) && ex > 0) {
        take(s.dataX[i] + ex, s.dataY[i]);
        if (!logX_ || s.dataX[i] - ex > 0) take(s.dataX[i] - ex, s.dataY[i]);
      }
    }
    for (int i = 0; i < s.modelX.size(); i++) {
      take(s.modelX[i], s.modelY[i]);
      if (band_ && i < s.bandLow.size()) {
        take(s.modelX[i], s.bandHigh[i]);
        take(s.modelX[i], s.bandLow[i]);
      }
    }
  }
  if (!(x1 >= x0)) return QRectF(logX_ ? 0.1 : 0, logY_ ? 0.1 : 0, 1, 1);
  auto widen = [](double &a, double &b, bool log) {
    if (log) {
      const double la = Log(a), lb = Log(b), m = lb > la ? 0.05 * (lb - la) : 0.5;
      a = std::pow(10.0, la - m);
      b = std::pow(10.0, lb + m);
    } else {
      // a range at round-off (|U| = 1 to 1e-16) is shown as one value
      const bool flat = !(b - a > 1e-9 * std::max(std::fabs(a), std::fabs(b)));
      const double m = !flat ? 0.05 * (b - a) : (a != 0 ? 0.1 * std::fabs(a) : 1.0);
      a -= m;
      b += m;
    }
  };
  widen(x0, x1, logX_);
  widen(y0, y1, logY_);
  return QRectF(QPointF(x0, y0), QPointF(x1, y1));
}

void PlotWidget::zoomTo(const QRectF &data) {
  view_ = data.normalized();
  update();
}

void PlotWidget::resetZoom() {
  view_ = dataRange();
  update();
}

double PlotWidget::mapX(double x, const QRect &r) const {
  const double a = logX_ ? Log(view_.left()) : view_.left(), b = logX_ ? Log(view_.right()) : view_.right();
  const double v = logX_ ? Log(x) : x;
  return r.left() + (v - a) / (b - a) * r.width();
}

double PlotWidget::mapY(double y, const QRect &r, const QRectF &view, bool log) const {
  const double a = log ? Log(view.top()) : view.top(), b = log ? Log(view.bottom()) : view.bottom();
  const double v = log ? Log(y) : y;
  return r.bottom() - (v - a) / (b - a) * r.height();
}

double PlotWidget::unmapX(double px, const QRect &r) const {
  const double a = logX_ ? Log(view_.left()) : view_.left(), b = logX_ ? Log(view_.right()) : view_.right();
  const double v = a + (px - r.left()) / r.width() * (b - a);
  return logX_ ? std::pow(10.0, v) : v;
}

double PlotWidget::unmapY(double py, const QRect &r) const {
  const double a = logY_ ? Log(view_.top()) : view_.top(), b = logY_ ? Log(view_.bottom()) : view_.bottom();
  const double v = a + (r.bottom() - py) / r.height() * (b - a);
  return logY_ ? std::pow(10.0, v) : v;
}

QString PlotWidget::shown(const QString &text) const { return physicsNotation_ ? notation::PhysicsRich(text) : text; }

PlotWidget::Frame PlotWidget::framesOf(const QRect &area) const {
  Frame f = framesOfInner(area);
  // The legend (qt_gui.md section 19.8): in the first corner of the main panel (top right, top left, bottom right,
  // bottom left) where it covers no point of a curve or of the data; when every corner covers some, below the axes in
  // as many columns as fit, the panels made shorter to give it room.
  if (legend_ && !series_.isEmpty()) {
    const QFontMetrics fm = fontMetrics();
    int width = 0;
    for (const PlotSeries &s : series_) width = std::max(width, (int)std::ceil(notation::TextWidth(font(), shown(s.label))));
    const int row = fm.height() + 2, boxW = width + 40, n = (int)series_.size();
    const QRect m = f.main;
    const QList<QRect> corners = {QRect(m.right() - boxW - 6, m.top() + 6, boxW, row * n + 8),
                                  QRect(m.left() + 6, m.top() + 6, boxW, row * n + 8),
                                  QRect(m.right() - boxW - 6, m.bottom() - row * n - 14, boxW, row * n + 8),
                                  QRect(m.left() + 6, m.bottom() - row * n - 14, boxW, row * n + 8)};
    auto covers = [&](const QRect &box) {
      if (!m.contains(box)) return true;
      for (const PlotSeries &s : series_) {
        for (int i = 0; i < s.modelX.size(); i++)
          if (usable(s.modelX[i], s.modelY[i]) &&
              box.contains(QPoint((int)mapX(s.modelX[i], m), (int)mapY(s.modelY[i], m, view_, logY_))))
            return true;
        for (int i = 0; i < s.dataX.size(); i++)
          if (usable(s.dataX[i], s.dataY[i]) &&
              box.contains(QPoint((int)mapX(s.dataX[i], m), (int)mapY(s.dataY[i], m, view_, logY_))))
            return true;
      }
      return false;
    };
    for (const QRect &c : corners)
      if (f.legend.isEmpty() && !covers(c)) f.legend = c;
    if (f.legend.isEmpty()) {
      f.legendColumns = std::max(1, std::min(n, (area.width() - 2 * kRight) / std::max(1, boxW)));
      const int rows = (n + f.legendColumns - 1) / f.legendColumns;
      const int height = rows * row + 8;
      const QRect shorter = area.adjusted(0, 0, 0, -(height + 4));
      Frame g = framesOfInner(shorter);
      g.legendColumns = f.legendColumns;
      g.legend = QRect(area.left() + kRight, area.bottom() - height - 2, f.legendColumns * boxW, height);
      return g;
    }
  }
  return f;
}

PlotWidget::Frame PlotWidget::framesOfInner(const QRect &area) const {
  bool anyResidual = false;
  for (const PlotSeries &s : series_) anyResidual = anyResidual || !s.residual.isEmpty();
  const QRect inner = area.adjusted(kLeft, kTop, -kRight, -kBottom);
  Frame f;
  if (residuals_ && anyResidual && inner.height() > 200) {
    const int lowerHeight = inner.height() / 4;
    f.main = QRect(inner.left(), inner.top(), inner.width(), inner.height() - lowerHeight - kGap);
    f.lower = QRect(inner.left(), f.main.bottom() + kGap, inner.width(), lowerHeight);
  } else {
    f.main = inner;
  }
  return f;
}

bool PlotWidget::legendBelowAxes() const {
  const Frame f = framesOf(rect());
  return !f.legend.isEmpty() && f.legend.top() > (f.lower.isEmpty() ? f.main : f.lower).bottom();
}

QList<QRect> PlotWidget::markerLabelRects() const {
  QList<QRect> out;
  const Frame f = framesOf(rect());
  const QFontMetrics fm = fontMetrics();
  for (const MarkerLabel &l : MarkerLabelsOf(markersX_, markerLabels_, f.main, fm, [this, &f](double x) { return mapX(x, f.main); },
                                              logX_))
    out << l.box;
  return out;
}

int PlotWidget::dataPointsDrawn() const {
  int n = 0;
  for (const PlotSeries &s : series_)
    for (int i = 0; i < s.dataX.size(); i++) n += usable(s.dataX[i], s.dataY[i]);
  return n;
}

int PlotWidget::xErrorBarsDrawn() const {
  int n = 0;
  for (const PlotSeries &s : series_)
    for (int i = 0; i < s.dataX.size(); i++) {
      const double ex = s.dataXError.value(i, NAN);
      n += usable(s.dataX[i], s.dataY[i]) && std::isfinite(ex) && ex > 0;
    }
  return n;
}

void PlotWidget::render(QPainter &p, const QRect &area, bool onScreen) const {
  p.save();
  p.setRenderHint(QPainter::Antialiasing);
  // on screen the window's palette (light or dark), in a file white paper
  QColor paper = onScreen ? palette().color(QPalette::Base) : QColor(Qt::white);
  paper.setAlpha(255);
  const QColor ink = onScreen ? palette().color(QPalette::Text) : QColor(Qt::black);
  const bool darkPaper = paper.lightness() < 128;
  const QColor grid = darkPaper ? paper.lighter(170) : QColor(0xdd, 0xdd, 0xdd);
  p.fillRect(area, paper);
  const Frame f = framesOf(area);
  const QRect &r = f.main;
  const QFontMetrics fm(p.font());

  // axes and ticks of the main panel
  p.setPen(QPen(grid, 1, Qt::DotLine));
  const QVector<double> xt = logX_ ? LogTicks(view_.left(), view_.right()) : LinearTicks(view_.left(), view_.right(), 7);
  const QVector<double> yt = logY_ ? LogTicks(view_.top(), view_.bottom()) : LinearTicks(view_.top(), view_.bottom(), 6);
  for (double t : xt) p.drawLine(QPointF(mapX(t, r), r.top()), QPointF(mapX(t, r), r.bottom()));
  for (double t : yt) p.drawLine(QPointF(r.left(), mapY(t, r, view_, logY_)), QPointF(r.right(), mapY(t, r, view_, logY_)));
  p.setPen(ink);
  p.drawRect(r);
  const QRect xLabels = f.lower.isEmpty() ? r : f.lower;
  for (double t : xt) {
    const double x = mapX(t, r);
    p.drawLine(QPointF(x, xLabels.bottom()), QPointF(x, xLabels.bottom() - 5));
    p.drawLine(QPointF(x, r.bottom()), QPointF(x, r.bottom() - 5));
    const QString s = TickText(t);
    p.drawText(QPointF(x - fm.horizontalAdvance(s) / 2.0, xLabels.bottom() + fm.height()), s);
  }
  for (double t : yt) {
    const double y = mapY(t, r, view_, logY_);
    p.drawLine(QPointF(r.left(), y), QPointF(r.left() + 5, y));
    const QString s = TickText(t);
    p.drawText(QPointF(r.left() - 6 - fm.horizontalAdvance(s), y + fm.ascent() / 2.0 - 1), s);
  }
  notation::DrawText(&p, QRect(area.left(), xLabels.bottom() + fm.height() + 2, area.width(), fm.height() + 4),
                     Qt::AlignHCenter | Qt::AlignVCenter, shown(xTitle_));
  p.save();
  p.translate(area.left() + fm.height() - 2, r.center().y());
  p.rotate(-90);
  notation::DrawText(&p, QRect(-r.height() / 2, -fm.height(), r.height(), fm.height() + 4), Qt::AlignHCenter | Qt::AlignVCenter,
                     shown(yTitle_));
  p.restore();

  // the series, clipped to the panel
  p.save();
  p.setClipRect(r);
  for (const PlotSeries &s : series_) {
    QColor shade = s.color;
    shade.setAlpha(60);
    if (band_ && s.bandLow.size() == s.modelX.size() && !s.modelX.isEmpty()) {
      if (s.modelX.size() == 1) {
        if (usable(s.modelX[0], s.bandLow[0]) && usable(s.modelX[0], s.bandHigh[0])) {
          p.setPen(QPen(shade, 8));
          p.drawLine(QPointF(mapX(s.modelX[0], r), mapY(s.bandLow[0], r, view_, logY_)),
                     QPointF(mapX(s.modelX[0], r), mapY(s.bandHigh[0], r, view_, logY_)));
        }
      } else {
        // one polygon per run of points whose upper edge can be drawn (on a log axis a value <= 0 cannot): a polygon
        // over a gap joined the edges across it (a phase shift through 0 drew wedges across the panel)
        p.setPen(Qt::NoPen);
        p.setBrush(shade);
        for (const QPair<int, int> &run : BandRuns(s, logX_, logY_)) {
          QPolygonF poly;
          for (int i = run.first; i <= run.second; i++)
            poly << QPointF(mapX(s.modelX[i], r), mapY(s.bandHigh[i], r, view_, logY_));
          for (int i = run.second; i >= run.first; i--) {
            const double low = logY_ && !(s.bandLow[i] > 0) ? view_.top() : s.bandLow[i];
            poly << QPointF(mapX(s.modelX[i], r), mapY(low, r, view_, logY_));
          }
          p.drawPolygon(poly);
        }
        p.setBrush(Qt::NoBrush);
      }
    }
    // the calculated curve, a marker for a single point
    p.setPen(QPen(s.color, 2));
    if (s.modelX.size() == 1) {
      if (usable(s.modelX[0], s.modelY[0])) {
        const QPointF c(mapX(s.modelX[0], r), mapY(s.modelY[0], r, view_, logY_));
        p.drawLine(c - QPointF(9, 0), c + QPointF(9, 0));
      }
    } else {
      QPainterPath path;
      bool open = false;
      for (int i = 0; i < s.modelX.size(); i++) {
        if (!usable(s.modelX[i], s.modelY[i])) {
          open = false;
          continue;
        }
        const QPointF c(mapX(s.modelX[i], r), mapY(s.modelY[i], r, view_, logY_));
        if (open) path.lineTo(c);
        else path.moveTo(c);
        open = true;
      }
      p.drawPath(path);
    }
    // the data with error bars
    p.setPen(QPen(darkPaper ? s.color.lighter(130) : s.color.darker(130), 1.2));
    p.setBrush(s.color);
    for (int i = 0; i < s.dataX.size(); i++) {
      if (!usable(s.dataX[i], s.dataY[i])) continue;
      const QPointF c(mapX(s.dataX[i], r), mapY(s.dataY[i], r, view_, logY_));
      const double e = i < s.dataError.size() ? s.dataError[i] : NAN;
      if (std::isfinite(e) && e > 0) {
        const double lo = s.dataY[i] - e;
        const double ylo = logY_ && !(lo > 0) ? r.bottom() + 2 : mapY(lo, r, view_, logY_);
        const double yhi = mapY(s.dataY[i] + e, r, view_, logY_);
        p.drawLine(QPointF(c.x(), ylo), QPointF(c.x(), yhi));
        p.drawLine(QPointF(c.x() - 3, ylo), QPointF(c.x() + 3, ylo));
        p.drawLine(QPointF(c.x() - 3, yhi), QPointF(c.x() + 3, yhi));
      }
      const double ex = s.dataXError.value(i, NAN);
      if (std::isfinite(ex) && ex > 0) {  // x error: sigma_E either side (qt_gui.md section 5)
        const double lo = s.dataX[i] - ex;
        const double xlo = logX_ && !(lo > 0) ? r.left() - 2 : mapX(lo, r);
        const double xhi = mapX(s.dataX[i] + ex, r);
        p.drawLine(QPointF(xlo, c.y()), QPointF(xhi, c.y()));
        p.drawLine(QPointF(xlo, c.y() - 3), QPointF(xlo, c.y() + 3));
        p.drawLine(QPointF(xhi, c.y() - 3), QPointF(xhi, c.y() + 3));
      }
      Marker(p, s.marker, c, 3.2);
    }
    p.setBrush(Qt::NoBrush);
  }
  // vertical markers (the Physics tab's poles): dashed lines, every one drawn; their labels at the bottom of the panel in
  // up to four rows, each label in the lowest row where it covers no other, on the paper's colour (a label that finds
  // no row is left out: its line stays, its energy is in the pole table)
  if (!markersX_.isEmpty()) {
    QColor mark = ink;
    mark.setAlpha(150);
    for (int i = 0; i < markersX_.size(); i++) {
      const double x = markersX_[i];
      if (!std::isfinite(x) || (logX_ && x <= 0)) continue;
      const double px = mapX(x, r);
      p.setPen(QPen(mark, 1, Qt::DashLine));
      p.drawLine(QPointF(px, r.top()), QPointF(px, r.bottom()));
    }
    QColor back = paper;
    back.setAlpha(170);  // the label readable over a dashed line, a curve still visible through it
    for (const MarkerLabel &l : MarkerLabelsOf(markersX_, markerLabels_, r, fm, [this, &r](double x) { return mapX(x, r); }, logX_)) {
      p.fillRect(l.box, back);
      p.setPen(mark);
      p.drawText(l.box, Qt::AlignCenter, l.text);
    }
  }
  p.restore();

  // the residual panel: (data - model)/error on a linear axis
  if (!f.lower.isEmpty()) {
    const QRect &lr = f.lower;
    double m = 1;
    for (const PlotSeries &s : series_)
      for (int i = 0; i < s.residual.size(); i++)
        if (std::isfinite(s.residual[i]) && s.residualX[i] >= std::min(view_.left(), view_.right()) &&
            s.residualX[i] <= std::max(view_.left(), view_.right()))
          m = std::max(m, std::fabs(s.residual[i]));
    m *= 1.1;
    const QRectF lv(QPointF(view_.left(), -m), QPointF(view_.right(), m));
    p.setPen(ink);
    p.drawRect(lr);
    p.setPen(QPen(Qt::gray, 1, Qt::DashLine));
    p.drawLine(QPointF(lr.left(), mapY(0, lr, lv, false)), QPointF(lr.right(), mapY(0, lr, lv, false)));
    p.setPen(ink);
    for (double t : LinearTicks(-m, m, 4)) {
      const double y = mapY(t, lr, lv, false);
      p.drawLine(QPointF(lr.left(), y), QPointF(lr.left() + 5, y));
      const QString s = TickText(t);
      p.drawText(QPointF(lr.left() - 6 - fm.horizontalAdvance(s), y + fm.ascent() / 2.0 - 1), s);
    }
    p.save();
    p.translate(area.left() + fm.height() - 2, lr.center().y());
    p.rotate(-90);
    p.drawText(QRect(-lr.height(), -fm.height(), 2 * lr.height(), fm.height() + 4), Qt::AlignHCenter,
               tr("(data - calc)/error"));
    p.restore();
    p.setClipRect(lr);
    for (const PlotSeries &s : series_) {
      p.setPen(QPen(s.color.darker(130), 1));
      p.setBrush(s.color);
      for (int i = 0; i < s.residual.size(); i++) {
        if (!std::isfinite(s.residual[i]) || !std::isfinite(s.residualX[i]) || (logX_ && s.residualX[i] <= 0)) continue;
        Marker(p, s.marker, QPointF(mapX(s.residualX[i], r), mapY(s.residual[i], lr, lv, false)), 2.5);
      }
    }
    p.setClipping(false);
    p.setBrush(Qt::NoBrush);
  }

  // the legend, in the box framesOf chose (a free corner of the panel, or below the axes in columns)
  if (!f.legend.isEmpty()) {
    const int row = fm.height() + 2;
    const int columnWidth = f.legend.width() / std::max(1, f.legendColumns);
    p.setPen(QColor(0x99, 0x99, 0x99));
    QColor legendPaper = paper;
    legendPaper.setAlpha(225);
    p.setBrush(legendPaper);
    p.drawRect(f.legend);
    for (int i = 0; i < series_.size(); i++) {
      const PlotSeries &s = series_[i];
      const int left = f.legend.left() + (i % f.legendColumns) * columnWidth;
      const int y = f.legend.top() + 4 + (i / f.legendColumns) * row + row / 2;
      p.setPen(QPen(s.color, 2));
      p.drawLine(left + 6, y, left + 26, y);
      p.setBrush(s.color);
      if (!s.dataX.isEmpty()) Marker(p, s.marker, QPointF(left + 16, y), 3);
      p.setBrush(Qt::NoBrush);
      p.setPen(ink);
      notation::DrawText(&p, QRectF(left + 32, y - row / 2.0, columnWidth - 34, row), Qt::AlignLeft | Qt::AlignVCenter,
                         shown(s.label));
    }
  }
  // the cursor's coordinates, on screen only
  if (onScreen && !cursorText_.isEmpty()) {
    const QRect box(r.left() + 6, r.top() + 6, fm.horizontalAdvance(cursorText_) + 12, fm.height() + 6);
    QColor back = paper;
    back.setAlpha(215);
    p.setPen(QColor(0x99, 0x99, 0x99));
    p.setBrush(back);
    p.drawRoundedRect(box, 3, 3);
    p.setPen(ink);
    p.drawText(box, Qt::AlignCenter, cursorText_);
  }
  p.restore();
}

void PlotWidget::paintEvent(QPaintEvent *) {
  QPainter p(this);
  render(p, rect(), true);
}

bool PlotWidget::exportTo(const QString &file, QString &why) const {
  const QString suffix = QFileInfo(file).suffix().toLower();
  const QSize size(1000, 720);
  if (suffix == "png") {
    QImage image(size, QImage::Format_ARGB32);
    image.fill(Qt::white);
    QPainter p(&image);
    render(p, QRect(QPoint(0, 0), size));
    p.end();
    if (!image.save(file)) {
      why = tr("cannot write %1").arg(file);
      return false;
    }
    return true;
  }
  if (suffix == "svg") {
    QSvgGenerator svg;
    svg.setFileName(file);
    svg.setSize(size);
    svg.setViewBox(QRect(QPoint(0, 0), size));
    svg.setTitle(tr("AZURE2 plot"));
    QPainter p(&svg);
    render(p, QRect(QPoint(0, 0), size));
    return p.end();
  }
  if (suffix == "csv") {
    QFile out(file);
    if (!out.open(QIODevice::WriteOnly | QIODevice::Text)) {
      why = tr("cannot write %1").arg(file);
      return false;
    }
    out.write(csv().toUtf8());
    return true;
  }
  if (suffix == "pdf") {
    QPdfWriter pdf(file);
    pdf.setPageSize(QPageSize(QSizeF(size.width() * 0.75, size.height() * 0.75), QPageSize::Point));
    pdf.setPageMargins(QMarginsF(0, 0, 0, 0));
    pdf.setResolution(96);
    QPainter p(&pdf);
    render(p, QRect(QPoint(0, 0), size));
    return p.end();
  }
  why = tr("%1: the plot is written as .png, .svg, .pdf or .csv").arg(file);
  return false;
}

QString PlotWidget::csv() const {
  QString out;
  auto num = [](double v) { return std::isfinite(v) ? QString::number(v, 'g', 10) : QString(); };
  out += QString("# %1; %2\n").arg(notation::PlainText(xTitle_), notation::PlainText(yTitle_));
  for (const PlotSeries &s : series_) {
    if (!s.dataX.isEmpty()) {
      bool xErrors = false;
      for (double e : s.dataXError) xErrors = xErrors || std::isfinite(e);
      out += QString("# %1: data\nx,y,error%2\n").arg(notation::PlainText(s.label), xErrors ? ",x_error" : "");
      for (int i = 0; i < s.dataX.size(); i++)
        out += QString("%1,%2,%3").arg(num(s.dataX[i]), num(s.dataY[i]), num(s.dataError.value(i, NAN))) +
               (xErrors ? "," + num(s.dataXError.value(i, NAN)) : QString()) + "\n";
    }
    if (!s.modelX.isEmpty()) {
      const bool band = s.bandLow.size() == s.modelX.size();
      out += QString("# %1: calculated\n%2\n").arg(notation::PlainText(s.label), band ? "x,y,band_low,band_high" : "x,y");
      for (int i = 0; i < s.modelX.size(); i++)
        out += band ? QString("%1,%2,%3,%4\n").arg(num(s.modelX[i]), num(s.modelY[i]), num(s.bandLow[i]), num(s.bandHigh[i]))
                    : QString("%1,%2\n").arg(num(s.modelX[i]), num(s.modelY[i]));
    }
  }
  return out;
}

bool PlotWidget::dataAt(const QPointF &pixel, QPointF &data) const {
  const QRect r = framesOf(rect()).main;
  if (!r.contains(pixel.toPoint()) || view_.isEmpty()) return false;
  data = QPointF(unmapX(pixel.x(), r), unmapY(pixel.y(), r));
  return true;
}

void PlotWidget::wheelZoom(const QPointF &pixel, double steps, Qt::KeyboardModifiers modifiers) {
  QPointF at;
  if (!dataAt(pixel, at)) at = view_.center();
  const double factor = std::pow(1.25, -steps);  // a step in: the view 80 % as wide
  // in the axis' own scale (log10 on a log axis), about the cursor
  auto scale = [factor](double a, double b, double c, bool log) {
    if (log) {
      a = Log(a), b = Log(b), c = Log(c);
      return std::make_pair(std::pow(10.0, c + (a - c) * factor), std::pow(10.0, c + (b - c) * factor));
    }
    return std::make_pair(c + (a - c) * factor, c + (b - c) * factor);
  };
  QRectF v = view_;
  if (!(modifiers & Qt::ShiftModifier)) {
    const auto x = scale(view_.left(), view_.right(), at.x(), logX_);
    v.setLeft(x.first);
    v.setRight(x.second);
  }
  if (!(modifiers & Qt::ControlModifier)) {
    const auto y = scale(view_.top(), view_.bottom(), at.y(), logY_);
    v.setTop(y.first);
    v.setBottom(y.second);
  }
  view_ = v;
  update();
}

void PlotWidget::panBy(const QPoint &pixels) {
  const QRect r = framesOf(rect()).main;
  if (r.width() <= 0 || r.height() <= 0) return;
  auto shift = [](double a, double b, double fraction, bool log) {
    if (log) {
      const double la = Log(a), lb = Log(b), d = fraction * (lb - la);
      return std::make_pair(std::pow(10.0, la - d), std::pow(10.0, lb - d));
    }
    const double d = fraction * (b - a);
    return std::make_pair(a - d, b - d);
  };
  const auto x = shift(view_.left(), view_.right(), (double)pixels.x() / r.width(), logX_);
  const auto y = shift(view_.top(), view_.bottom(), -(double)pixels.y() / r.height(), logY_);
  view_ = QRectF(QPointF(x.first, y.first), QPointF(x.second, y.second));
  update();
}

void PlotWidget::wheelEvent(QWheelEvent *e) {
  const double steps = e->angleDelta().y() / 120.0;
  if (steps == 0) return;
  wheelZoom(e->position(), steps, e->modifiers());
  e->accept();
}

void PlotWidget::leaveEvent(QEvent *) {
  cursorText_.clear();
  emit cursorMoved(NAN, NAN, false);
  update();
}

void PlotWidget::mousePressEvent(QMouseEvent *e) {
  const bool pan = e->button() == Qt::RightButton || e->button() == Qt::MiddleButton ||
                   (e->button() == Qt::LeftButton && (e->modifiers() & Qt::ShiftModifier));
  if (pan) {
    panning_ = true;
    panLast_ = e->position().toPoint();
    setCursor(Qt::ClosedHandCursor);
    return;
  }
  if (e->button() != Qt::LeftButton) return;
  origin_ = e->position().toPoint();
  if (!rubber_) rubber_ = new QRubberBand(QRubberBand::Rectangle, this);
  rubber_->setGeometry(QRect(origin_, QSize()));
  rubber_->show();
}

void PlotWidget::mouseMoveEvent(QMouseEvent *e) {
  if (panning_) {
    const QPoint now = e->position().toPoint();
    panBy(now - panLast_);
    panLast_ = now;
  }
  if (rubber_ && rubber_->isVisible()) rubber_->setGeometry(QRect(origin_, e->position().toPoint()).normalized());
  QPointF at;
  if (dataAt(e->position(), at)) {
    cursorText_ = QString("x = %1, y = %2").arg(at.x(), 0, 'g', 6).arg(at.y(), 0, 'g', 6);
    emit cursorMoved(at.x(), at.y(), true);
  } else if (!cursorText_.isEmpty()) {
    cursorText_.clear();
    emit cursorMoved(NAN, NAN, false);
  }
  update();
}

void PlotWidget::mouseReleaseEvent(QMouseEvent *e) {
  if (panning_) {
    panning_ = false;
    unsetCursor();
    return;
  }
  if (!rubber_ || !rubber_->isVisible()) return;
  rubber_->hide();
  const QRect band = QRect(origin_, e->position().toPoint()).normalized();
  if (band.width() < 6 || band.height() < 6) return;
  const QRect r = framesOf(rect()).main;
  zoomTo(QRectF(QPointF(unmapX(band.left(), r), unmapY(band.bottom(), r)),
                QPointF(unmapX(band.right(), r), unmapY(band.top(), r))));
}

void PlotWidget::mouseDoubleClickEvent(QMouseEvent *) { resetZoom(); }
