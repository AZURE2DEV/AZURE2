// Physics notation for the window (Notation.h).
#include "Notation.h"

#include <QAbstractItemView>
#include <QAbstractTextDocumentLayout>
#include <QApplication>
#include <QAbstractButton>
#include <QCheckBox>
#include <QComboBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QRadioButton>
#include <QStyledItemDelegate>
#include <QStylePainter>
#include <QHash>
#include <QHeaderView>
#include <QPainter>
#include <QStyleOptionHeader>
#include <QTableView>
#include <QHelpEvent>
#include <QRegularExpression>
#include <QTextDocument>
#include <QToolTip>
#include <QTranslator>

namespace notation {
namespace {

const QHash<QString, QString> &Greek() {
  static const QHash<QString, QString> g = {
      {"alpha", "α"}, {"beta", "β"},   {"gamma", "γ"}, {"delta", "δ"}, {"epsilon", "ε"}, {"eta", "η"},
      {"theta", "θ"}, {"kappa", "κ"},  {"lambda", "λ"}, {"mu", "μ"},  {"nu", "ν"},       {"pi", "π"},
      {"rho", "ρ"},   {"sigma", "σ"},  {"tau", "τ"},   {"phi", "φ"},  {"chi", "χ"},      {"psi", "ψ"},
      {"omega", "ω"}, {"Gamma", "Γ"},  {"Delta", "Δ"}, {"Theta", "Θ"}, {"Lambda", "Λ"},  {"Sigma", "Σ"},
      {"Phi", "Φ"},   {"Psi", "Ψ"},    {"Omega", "Ω"}, {"hbar", "ħ"}};
  return g;
}
QString G(const QString &w) { return Greek().value(w, w); }

const QString kGreek =
    "alpha|beta|gamma|delta|epsilon|eta|theta|kappa|lambda|mu|nu|pi|rho|sigma|tau|phi|chi|psi|omega|Gamma|Delta|"
    "Theta|Lambda|Sigma|Phi|Psi|Omega|hbar";
// a symbol with a subscript: one letter (or μ) or a Greek name, then _ and 1-3 letters or digits or a Greek name
const QRegularExpression &Sub() {
  static const QRegularExpression r("(?<![\\w.'])((?:" + kGreek + ")|[A-Za-zα-ωΓΔΘΛΣΦΨΩħ]'?)_(c\\.m\\.|lambda ?mu|(?<=E_)[a-z]{4,5}|(?:" +
                                    kGreek + ")|[A-Za-z0-9]{1,3}'?)(?![\\w])");
  return r;
}
// J^pi; a Greek name with a numeric power (chi^2), or a numeric power after a symbol, a unit, a subscript or a
// bracket (MeV^1/2, gamma_W^2, |U|^2); a power that is not a number (the formula's x^a1) stays
const QRegularExpression &Sup() {
  static const QRegularExpression r("(?:(?<![\\w.])(" + kGreek + "|J)|(?<=[\\w)|'\\]]))\\^(pi|π|-?[0-9]+(?:/[0-9]+)?)(?![\\w.]|/[0-9])");
  return r;
}
// a Greek name before a superscript already written (chi²)
const QRegularExpression &GreekPowered() {
  static const QRegularExpression r("(?<!\\w)(" + kGreek + ")(?=[²³¹⁰⁴-⁹⁻])");
  return r;
}
const QRegularExpression &JpiWritten() {
  static const QRegularExpression r("(?<!\\w)Jπ(?!\\w)");
  return r;
}
const QRegularExpression &Spin() {
  static const QRegularExpression r("(?<![\\w./^])([0-9]+(?:/2)?)([+-])(?![\\w]|[./][0-9])");
  return r;
}

const QHash<QChar, QChar> &SubGlyphs() {
  static const QHash<QChar, QChar> m = {
      {'0', u'₀'}, {'1', u'₁'}, {'2', u'₂'}, {'3', u'₃'}, {'4', u'₄'}, {'5', u'₅'}, {'6', u'₆'}, {'7', u'₇'},
      {'8', u'₈'}, {'9', u'₉'}, {'a', u'ₐ'}, {'e', u'ₑ'}, {'h', u'ₕ'}, {'i', u'ᵢ'}, {'j', u'ⱼ'}, {'k', u'ₖ'},
      {'l', u'ₗ'}, {'m', u'ₘ'}, {'n', u'ₙ'}, {'o', u'ₒ'}, {'p', u'ₚ'}, {'r', u'ᵣ'}, {'s', u'ₛ'}, {'t', u'ₜ'},
      {'u', u'ᵤ'}, {'v', u'ᵥ'}, {'x', u'ₓ'}, {u'β', u'ᵦ'}, {u'γ', u'ᵧ'}, {u'ρ', u'ᵨ'}, {u'φ', u'ᵩ'}, {u'χ', u'ᵪ'}};
  return m;
}
const QHash<QChar, QChar> &SupGlyphs() {
  static const QHash<QChar, QChar> m = {{'0', u'⁰'}, {'1', u'¹'}, {'2', u'²'}, {'3', u'³'}, {'4', u'⁴'},
                                        {'5', u'⁵'}, {'6', u'⁶'}, {'7', u'⁷'}, {'8', u'⁸'}, {'9', u'⁹'},
                                        {'-', u'⁻'}, {'+', u'⁺'}, {'/', u'ᐟ'}};
  return m;
}
// the glyphs of `s`, or "" when one has none
QString Glyphs(const QString &s, const QHash<QChar, QChar> &map) {
  QString out;
  for (QChar c : s) {
    if (!map.contains(c)) return QString();
    out += map.value(c);
  }
  return out;
}

// one piece of text without tags: the symbols converted, `rich` with <sub>/<sup>
// the Physics tab's prose (the physics table's and the sessions' texts): Greek names written as words, Z1 and m1,
// dOmega, sqrt( and powers in brackets, ^(1/2)
const QRegularExpression &GreekWord() {
  static const QRegularExpression r("(?<![\\w&#])(" + kGreek + ")(?![\\w;])");
  return r;
}
const QRegularExpression &Indexed() {
  static const QRegularExpression r("(?<![\\w.])([ZzmrVaRk])([0-9])(?![\\w.(])");
  return r;
}
const QRegularExpression &Differential() {
  static const QRegularExpression r("(?<![\\w])d(Omega|sigma|Gamma|E)(?![a-z])");
  return r;
}
const QRegularExpression &BracketPower() {
  static const QRegularExpression r("(?<=[\\w)|\\]])\\^\\(([-+0-9A-Za-z/ ]{1,10})\\)");
  return r;
}

QString Convert(QString t, bool rich, bool spinParity, bool physics = false) {
  auto each = [&](const QRegularExpression &re, auto make) {
    QString out;
    qsizetype at = 0;
    for (QRegularExpressionMatchIterator it = re.globalMatch(t); it.hasNext();) {
      const QRegularExpressionMatch m = it.next();
      out += t.mid(at, m.capturedStart() - at);
      out += make(m);
      at = m.capturedEnd();
    }
    t = out + t.mid(at);
  };
  if (physics) {
    t.replace("sqrt(", "√(").replace(" -> ", " → ").replace(" -&gt; ", " → ");
    each(Differential(), [&](const QRegularExpressionMatch &m) { return "d" + G(m.captured(1)); });
    each(BracketPower(), [&](const QRegularExpressionMatch &m) {
      const QString power = QString(m.captured(1)).remove(' ');
      if (rich) return "<sup>" + power + "</sup>";
      const QString g = Glyphs(power, SupGlyphs());
      return g.isEmpty() ? m.captured(0) : g;
    });
  }
  each(Sup(), [&](const QRegularExpressionMatch &m) {
    const QString base = G(m.captured(1)), power = m.captured(2);
    if (power == "pi" || power == "π") return rich ? base + "<sup>π</sup>" : base + "π";
    if (rich) return base + "<sup>" + power + "</sup>";
    const QString g = Glyphs(power, SupGlyphs());
    return g.isEmpty() ? m.captured(0) : base + g;
  });
  each(GreekPowered(), [&](const QRegularExpressionMatch &m) { return G(m.captured(1)); });
  each(Sub(), [&](const QRegularExpressionMatch &m) {
    const QString base = G(m.captured(1)), sub = m.captured(2);
    const QString shown = sub.startsWith("lambda") && sub.endsWith("mu") ? QString("λμ") : G(sub);
    if (rich) return base + "<sub>" + shown + "</sub>";
    const QString g = Glyphs(shown, SubGlyphs());
    return !g.isEmpty() ? base + g : base == m.captured(1) && shown == sub ? m.captured(0) : base + "_" + shown;
  });
  if (physics) {
    each(Indexed(), [&](const QRegularExpressionMatch &m) {
      if (rich) return m.captured(1) + "<sub>" + m.captured(2) + "</sub>";
      return m.captured(1) + Glyphs(m.captured(2), SubGlyphs());
    });
    each(GreekWord(), [&](const QRegularExpressionMatch &m) { return G(m.captured(1)); });
  }
  if (rich)  // Jπ as written (or as Plain made it): no Unicode superscript π, so only rich text raises it
    each(JpiWritten(), [&](const QRegularExpressionMatch &) { return QString("J<sup>π</sup>"); });
  if (spinParity)
    each(Spin(), [&](const QRegularExpressionMatch &m) {
      const QString sign = m.captured(2) == "+" ? QString(u'⁺') : QString(u'⁻');
      return m.captured(1) + (rich ? "<sup>" + m.captured(2).replace("-", "&minus;") + "</sup>" : sign);
    });
  return t;
}

}  // namespace

QString Plain(const QString &text, bool spinParity) { return Convert(text, false, spinParity); }

namespace {
QString RichOf(const QString &text, bool spinParity, bool physics) {
  if (!physics && !HasNotation(text, spinParity)) return text;  // a plain text stays plain (no escaped & or <)
  if (!Qt::mightBeRichText(text)) {
    const QString bare = Convert(text, true, spinParity, physics);  // no tag made: the text as it is (no &lt;)
    if (!bare.contains("<sub>") && !bare.contains("<sup>")) return bare;
    return Convert(text.toHtmlEscaped().replace('\n', "<br>"), true, spinParity, physics);
  }
  // convert outside the tags only
  static const QRegularExpression tag("<[^>]*>");
  QString out;
  qsizetype at = 0;
  for (QRegularExpressionMatchIterator it = tag.globalMatch(text); it.hasNext();) {
    const QRegularExpressionMatch m = it.next();
    out += Convert(text.mid(at, m.capturedStart() - at), true, spinParity, physics) + m.captured(0);
    at = m.capturedEnd();
  }
  return out + Convert(text.mid(at), true, spinParity, physics);
}
}  // namespace

QString Rich(const QString &text, bool spinParity) { return RichOf(text, spinParity, false); }
// a physics text's spin-parities raised too (J 1-, J = 1/2+)
QString PhysicsPlain(const QString &text) { return Convert(text, false, true, true); }
QString PhysicsRich(const QString &text) { return RichOf(text, true, true); }

QString Symbol(const QString &name, const QString &unit, bool rich) {
  QStringList t = name.split('_', Qt::SkipEmptyParts);
  if (t.isEmpty()) return name;
  // the unit as a suffix of the name (m1_u in u): the unit is shown beside it
  if (t.size() > 1 && !unit.isEmpty() && t.last().compare(unit, Qt::CaseInsensitive) == 0) t.removeLast();
  QString head = t.takeFirst();
  // a derivative: d_gamma_a -> d/dΓₐ
  if (head == "d" && !t.isEmpty()) return "d/d" + Symbol(t.join('_'), unit.contains("width") ? "width" : QString(), rich);
  static const QRegularExpression symbol("^(" + kGreek + "|[A-Za-z])(p?)([0-9]?)$");
  const QRegularExpressionMatch m = symbol.match(head);
  if (!m.hasMatch()) return (QStringList{head} + t).join(' ');  // words (mass_number, branching_ratio; mass_u in u: mass)
  QString base = m.captured(1);
  if (base == "gamma" && unit.contains("width")) base = "Gamma";  // a width
  base = base == "e" && !t.isEmpty() ? "E" : base == "z" ? "Z" : G(base);
  if (!m.captured(2).isEmpty()) base += u'′';  // Fp: F'
  QString sub;
  if (!m.captured(3).isEmpty()) {
    if (Greek().contains(m.captured(1)))  // gamma2: γ²
      base += rich ? "<sup>" + m.captured(3) + "</sup>" : Glyphs(m.captured(3), SupGlyphs());
    else
      sub = m.captured(3);  // m1: m₁
  }
  QStringList rest;
  for (const QString &w : t) rest << G(w);
  if (!rest.isEmpty()) sub += (sub.isEmpty() ? "" : ",") + rest.join(',');
  if (sub.isEmpty()) return base;
  if (rich) return base + "<sub>" + sub + "</sub>";
  const QString g = Glyphs(sub, SubGlyphs());
  return g.isEmpty() ? base + "_" + sub : base + g;
}

void DrawText(QPainter *painter, const QRectF &rect, int flags, const QString &text) {
  if (!Qt::mightBeRichText(text)) {
    painter->drawText(rect, flags, text);
    return;
  }
  QTextDocument doc;
  doc.setDocumentMargin(0);
  doc.setDefaultFont(painter->font());
  doc.setHtml(text);
  const QSizeF size(doc.idealWidth(), doc.size().height());
  doc.setTextWidth(size.width() + 1);
  double x = rect.left(), y = rect.top();
  if (flags & Qt::AlignHCenter) x = rect.center().x() - size.width() / 2;
  else if (flags & Qt::AlignRight) x = rect.right() - size.width();
  if (flags & Qt::AlignVCenter) y = rect.center().y() - size.height() / 2;
  else if (flags & Qt::AlignBottom) y = rect.bottom() - size.height();
  QAbstractTextDocumentLayout::PaintContext ctx;
  ctx.palette.setColor(QPalette::Text, painter->pen().color());
  painter->save();
  painter->translate(x, y);
  doc.documentLayout()->draw(painter, ctx);
  painter->restore();
}

double TextWidth(const QFont &font, const QString &text) {
  if (!Qt::mightBeRichText(text)) return QFontMetricsF(font).horizontalAdvance(text);
  QTextDocument doc;
  doc.setDocumentMargin(0);
  doc.setDefaultFont(font);
  doc.setHtml(text);
  return doc.idealWidth();
}

QString PlainText(const QString &text) {
  if (!Qt::mightBeRichText(text)) return text;
  QTextDocument doc;
  doc.setHtml(text);
  return doc.toPlainText();
}

QString Nuclides(const QString &text) {
  static const QRegularExpression nuclide("(?<![\\w^.])([0-9]{1,3})([A-Z][a-z]?)(?![a-z])");
  static const QRegularExpression light("(?<=^|[+(,])([ga])(?=$|[+),])");  // g gamma, a alpha
  QString out;
  qsizetype at = 0;
  for (QRegularExpressionMatchIterator it = nuclide.globalMatch(text); it.hasNext();) {
    const QRegularExpressionMatch m = it.next();
    out += text.mid(at, m.capturedStart() - at) + Glyphs(m.captured(1), SupGlyphs()) + m.captured(2);
    at = m.capturedEnd();
  }
  out += text.mid(at);
  QString result;
  at = 0;
  for (QRegularExpressionMatchIterator it = light.globalMatch(out); it.hasNext();) {
    const QRegularExpressionMatch m = it.next();
    result += out.mid(at, m.capturedStart() - at) + (m.captured(1) == "g" ? "γ" : "α");
    at = m.capturedEnd();
  }
  return result + out.mid(at);
}

QString Number(double x, int digits) {
  const QString g = QString::number(x, 'g', digits);
  const int e = g.indexOf('e');
  if (e < 0) return g;
  const int power = g.mid(e + 1).toInt();
  const QString mantissa = g.left(e), exponent = Glyphs(QString::number(power), SupGlyphs());
  return (mantissa == "1" ? QString() : mantissa == "-1" ? QString("-") : mantissa + "×") + "10" + exponent;
}

namespace {
// each piece of `text` outside double quotes through `f`
QString OutsideQuotes(const QString &text, const std::function<QString(const QString &)> &f) {
  QString out;
  qsizetype at = 0;
  while (at < text.size()) {
    const qsizetype open = text.indexOf('"', at);
    if (open < 0) break;
    const qsizetype close = text.indexOf('"', open + 1);
    if (close < 0) break;
    out += f(text.mid(at, open - at)) + text.mid(open, close - open + 1);
    at = close + 1;
  }
  return out + f(text.mid(at));
}
QString Replace(const QString &t, const QRegularExpression &re, const std::function<QString(const QRegularExpressionMatch &)> &make) {
  QString out;
  qsizetype at = 0;
  for (QRegularExpressionMatchIterator it = re.globalMatch(t); it.hasNext();) {
    const QRegularExpressionMatch m = it.next();
    out += t.mid(at, m.capturedStart() - at) + make(m);
    at = m.capturedEnd();
  }
  return out + t.mid(at);
}
QString UnitsPiece(QString t) {
  static const QRegularExpression power("(?<![\\w.])(cm|mm|fm|nm|um|m|s|sr|b|mb|g|keV|MeV|eV)(-?[0-9])(?![\\w.])");
  static const QRegularExpression times("(?<=[A-Za-z0-9²³])\\*(?=[A-Za-z])");
  static const QRegularExpression exponent("(?<![\\w.])([0-9]+(?:\\.[0-9]+)?)[eE]([-+]?[0-9]+)(?![\\w.])");
  t = Plain(t);
  t = Replace(t, power, [](const QRegularExpressionMatch &m) { return m.captured(1) + Glyphs(m.captured(2), SupGlyphs()); });
  t = Replace(t, times, [](const QRegularExpressionMatch &) { return QString("·"); });
  t = Replace(t, exponent, [](const QRegularExpressionMatch &m) {
    const QString mantissa = m.captured(1), power = QString::number(m.captured(2).toInt());
    return (mantissa == "1" ? QString() : mantissa + "×") + "10" + Glyphs(power, SupGlyphs());
  });
  return t;
}
QString MassNumbers(const QString &t) {
  static const QRegularExpression nuclide("(?<![\\w^.])([0-9]{1,3})([A-Z][a-z]?)(?![a-z0-9])");
  return Replace(t, nuclide, [](const QRegularExpressionMatch &m) { return Glyphs(m.captured(1), SupGlyphs()) + m.captured(2); });
}
}  // namespace

QString Units(const QString &text) { return OutsideQuotes(text, UnitsPiece); }
QString Display(const QString &text) {
  return OutsideQuotes(text, [](const QString &t) { return MassNumbers(UnitsPiece(t)); });
}

bool HasNotation(const QString &text, bool spinParity) {
  return Sub().match(text).hasMatch() || Sup().match(text).hasMatch() || JpiWritten().match(text).hasMatch() ||
         GreekPowered().match(text).hasMatch() ||
         (spinParity && Spin().match(text).hasMatch());
}

namespace {

/// Every tr() text Plain: the program's texts are written in ASCII notation.
class NotationTranslator : public QTranslator {
 public:
  using QTranslator::QTranslator;
  bool isEmpty() const override { return false; }
  QString translate(const char *, const char *sourceText, const char *, int) const override {
    const QString s = QString::fromUtf8(sourceText);
    return HasNotation(s) ? Plain(s) : QString();
  }
};

/// Every tooltip Rich: the widget's, an item's or a header section's.
class TooltipNotation : public QObject {
 public:
  using QObject::QObject;
  bool eventFilter(QObject *watched, QEvent *event) override {
    if (event->type() != QEvent::ToolTip) return false;
    QWidget *w = qobject_cast<QWidget *>(watched);
    if (!w) return false;
    auto *help = static_cast<QHelpEvent *>(event);
    QString text;
    if (auto *header = qobject_cast<QHeaderView *>(w->parentWidget()); header && w == header->viewport()) {
      const int section = header->logicalIndexAt(help->pos());
      if (section >= 0 && header->model())
        text = header->model()->headerData(section, header->orientation(), Qt::ToolTipRole).toString();
    } else if (auto *view = qobject_cast<QAbstractItemView *>(w->parentWidget()); view && w == view->viewport()) {
      text = view->indexAt(help->pos()).data(Qt::ToolTipRole).toString();
    } else {
      text = w->toolTip();
    }
    if (text.isEmpty()) return false;
    bool physics = false;  // the Physics tab's tips are the physics table's ASCII prose
    for (QWidget *p = w; p && !physics; p = p->parentWidget()) physics = p->objectName() == "physicsTab";
    const QString rich = physics ? PhysicsRich(text) : HasNotation(text) ? Rich(text) : text;
    if (rich == text) return false;
    QToolTip::showText(help->globalPos(), rich, w);
    return true;
  }
};

/// A header whose labels with notation are drawn as rich text (the section's frame and background by the style).
class RichHeaderView : public QHeaderView {
 public:
  using QHeaderView::QHeaderView;

 protected:
  void paintSection(QPainter *painter, const QRect &rect, int logical) const override {
    const QString text = model() ? model()->headerData(logical, orientation(), Qt::DisplayRole).toString() : QString();
    if (!HasNotation(text)) {
      QHeaderView::paintSection(painter, rect, logical);
      return;
    }
    QStyleOptionHeader opt;
    initStyleOption(&opt);
    initStyleOptionForIndex(&opt, logical);
    opt.rect = rect;
    opt.text.clear();
    style()->drawControl(QStyle::CE_Header, &opt, painter, this);
    QTextDocument doc;
    doc.setDocumentMargin(0);
    doc.setDefaultFont(Bold(font()));
    doc.setHtml(Rich(text));
    const QSizeF size = doc.size();
    painter->save();
    painter->setClipRect(rect);
    painter->translate(rect.center().x() - size.width() / 2, rect.center().y() - size.height() / 2);
    doc.drawContents(painter);
    painter->restore();
  }
  QSize sectionSizeFromContents(int logical) const override {
    QSize s = QHeaderView::sectionSizeFromContents(logical);
    const QString text = model() ? model()->headerData(logical, orientation(), Qt::DisplayRole).toString() : QString();
    if (!HasNotation(text)) return s;
    QTextDocument doc;
    doc.setDocumentMargin(0);
    doc.setDefaultFont(Bold(font()));
    doc.setHtml(Rich(text));
    return QSize(std::max(s.width() / 2, (int)doc.idealWidth() + 24), std::max(s.height(), (int)doc.size().height() + 8));
  }

 private:
  static QFont Bold(QFont f) {
    f.setWeight(QFont::DemiBold);  // as the style sheet's header sections (AzureTheme.cpp)
    return f;
  }
};

// a rich text drawn in `rect`, vertically centred, left aligned (from x = rect.left())
void DrawRich(QPainter *painter, const QRect &rect, const QString &html, const QFont &font, const QColor &color) {
  QTextDocument doc;
  doc.setDocumentMargin(0);
  doc.setDefaultFont(font);
  doc.setHtml(html);
  QAbstractTextDocumentLayout::PaintContext ctx;
  ctx.palette.setColor(QPalette::Text, color);
  painter->save();
  painter->setClipRect(rect);
  painter->translate(rect.left(), rect.center().y() - doc.size().height() / 2);
  doc.documentLayout()->draw(painter, ctx);
  painter->restore();
}

/// The combo's list: an item with notation drawn Rich, the others by the combo's own delegate.
class RichItemDelegate : public QStyledItemDelegate {
 public:
  RichItemDelegate(QAbstractItemDelegate *base, std::function<QString(const QString &)> toRich, QObject *parent)
      : QStyledItemDelegate(parent), base_(base), toRich_(std::move(toRich)) {}
  void paint(QPainter *painter, const QStyleOptionViewItem &option, const QModelIndex &index) const override {
    const QString text = index.data(Qt::DisplayRole).toString(), rich = toRich_(text);
    if (rich == text) return base_->paint(painter, option, index);
    QStyleOptionViewItem opt(option);
    initStyleOption(&opt, index);
    opt.text.clear();
    QStyle *style = opt.widget ? opt.widget->style() : QApplication::style();
    style->drawControl(QStyle::CE_ItemViewItem, &opt, painter, opt.widget);
    const bool selected = opt.state & QStyle::State_Selected;
    DrawRich(painter, opt.rect.adjusted(6, 0, -2, 0), rich, opt.font,
             opt.palette.color(selected ? QPalette::HighlightedText : QPalette::Text));
  }
  QSize sizeHint(const QStyleOptionViewItem &option, const QModelIndex &index) const override {
    return base_->sizeHint(option, index);
  }

 private:
  QAbstractItemDelegate *base_;
  std::function<QString(const QString &)> toRich_;
};

/// The combo's closed face: the frame and arrow by the style, the current text Rich.
class RichComboFace : public QObject {
 public:
  RichComboFace(std::function<QString(const QString &)> toRich, QObject *parent) : QObject(parent), toRich_(std::move(toRich)) {}
  bool eventFilter(QObject *watched, QEvent *event) override {
    auto *c = qobject_cast<QComboBox *>(watched);
    if (!c || event->type() != QEvent::Paint || c->isEditable()) return false;
    const QString rich = toRich_(c->currentText());
    if (rich == c->currentText()) return false;
    QStylePainter p(c);
    QStyleOptionComboBox opt;
    opt.initFrom(c);
    opt.frame = c->hasFrame();
    opt.subControls = QStyle::SC_All;
    opt.iconSize = c->iconSize();
    if (c->view() && c->view()->isVisible()) opt.state |= QStyle::State_On;
    p.drawComplexControl(QStyle::CC_ComboBox, opt);
    opt.currentText.clear();
    p.drawControl(QStyle::CE_ComboBoxLabel, opt);
    const QRect field = c->style()->subControlRect(QStyle::CC_ComboBox, &opt, QStyle::SC_ComboBoxEditField, c);
    DrawRich(&p, field.adjusted(2, 0, 0, 0), rich, c->font(),
             c->palette().color(c->isEnabled() ? QPalette::Active : QPalette::Disabled, QPalette::ButtonText));
    return true;
  }

 private:
  std::function<QString(const QString &)> toRich_;
};

}  // namespace

void RichCombo(QComboBox *combo, bool spinParity) {
  RichComboWith(combo, [spinParity](const QString &t) { return Rich(t, spinParity); });
}

void RichButtonText(QAbstractButton *button, const QString &text) {
  const QString plain = PlainText(Rich(text));
  button->setText(QString());
  button->setAccessibleName(plain);
  QLabel *label = new QLabel(Rich(text), button);
  label->setAttribute(Qt::WA_TransparentForMouseEvents);
  label->setTextFormat(Qt::RichText);
  auto *h = new QHBoxLayout(button);
  // a check box's text starts after its indicator; a push button's is centred
  const bool check = qobject_cast<QCheckBox *>(button) || qobject_cast<QRadioButton *>(button);
  const int indent = check ? button->style()->pixelMetric(QStyle::PM_IndicatorWidth, nullptr, button) +
                                 button->style()->pixelMetric(QStyle::PM_CheckBoxLabelSpacing, nullptr, button)
                           : 8;
  h->setContentsMargins(indent, 2, check ? 0 : 8, 2);
  h->addWidget(label, 0, check ? Qt::AlignLeft | Qt::AlignVCenter : Qt::AlignCenter);
  button->setMinimumSize(h->sizeHint());
}

void RichComboWith(QComboBox *combo, std::function<QString(const QString &)> toRich) {
  combo->setItemDelegate(new RichItemDelegate(combo->itemDelegate(), toRich, combo));
  combo->installEventFilter(new RichComboFace(toRich, combo));
}

void RichHeader(QTableView *view) {
  RichHeaderView *header = new RichHeaderView(Qt::Horizontal, view);
  header->setSectionsClickable(view->horizontalHeader()->sectionsClickable());
  header->setHighlightSections(view->horizontalHeader()->highlightSections());
  view->setHorizontalHeader(header);
}

void Install(QApplication &app) {
  app.installTranslator(new NotationTranslator(&app));
  app.installEventFilter(new TooltipNotation(&app));
}

}  // namespace notation
