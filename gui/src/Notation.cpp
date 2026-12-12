// Physics notation for the window (Notation.h).
#include "Notation.h"

#include <QAbstractItemView>
#include <QAbstractTextDocumentLayout>
#include <QApplication>
#include <QComboBox>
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
  static const QRegularExpression r("(?<![\\w.'])((?:" + kGreek + ")|[A-Za-zα-ωΓΔΘΛΣΦΨΩħ]'?)_(c\\.m\\.|lambda ?mu|(?:" +
                                    kGreek + ")|[A-Za-z0-9]{1,3}'?)(?![\\w])");
  return r;
}
// J^pi; a Greek name with a numeric power (chi^2), or a numeric power after a symbol, a unit, a subscript or a
// bracket (MeV^1/2, gamma_W^2, |U|^2); a power that is not a number (the formula's x^a1) stays
const QRegularExpression &Sup() {
  static const QRegularExpression r("(?:(?<![\\w.])(" + kGreek + "|J)|(?<=[\\w)|'\\]]))\\^(pi|π|-?[0-9]+(?:/[0-9]+)?)(?![\\w.]|/[0-9])");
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
QString Convert(QString t, bool rich, bool spinParity) {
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
  each(Sup(), [&](const QRegularExpressionMatch &m) {
    const QString base = G(m.captured(1)), power = m.captured(2);
    if (power == "pi" || power == "π") return rich ? base + "<sup>π</sup>" : base + "π";
    if (rich) return base + "<sup>" + power + "</sup>";
    const QString g = Glyphs(power, SupGlyphs());
    return g.isEmpty() ? m.captured(0) : base + g;
  });
  each(Sub(), [&](const QRegularExpressionMatch &m) {
    const QString base = G(m.captured(1)), sub = m.captured(2);
    const QString shown = sub.startsWith("lambda") && sub.endsWith("mu") ? QString("λμ") : G(sub);
    if (rich) return base + "<sub>" + shown + "</sub>";
    const QString g = Glyphs(shown, SubGlyphs());
    return !g.isEmpty() ? base + g : base == m.captured(1) && shown == sub ? m.captured(0) : base + "_" + shown;
  });
  if (spinParity)
    each(Spin(), [&](const QRegularExpressionMatch &m) {
      const QString sign = m.captured(2) == "+" ? QString(u'⁺') : QString(u'⁻');
      return m.captured(1) + (rich ? "<sup>" + m.captured(2).replace("-", "&minus;") + "</sup>" : sign);
    });
  return t;
}

}  // namespace

QString Plain(const QString &text, bool spinParity) { return Convert(text, false, spinParity); }

QString Rich(const QString &text, bool spinParity) {
  if (!HasNotation(text, spinParity)) return text;  // as it was: a plain text stays plain (no escaped & or <)
  if (!Qt::mightBeRichText(text)) return Convert(text.toHtmlEscaped().replace('\n', "<br>"), true, spinParity);
  // convert outside the tags only
  static const QRegularExpression tag("<[^>]*>");
  QString out;
  qsizetype at = 0;
  for (QRegularExpressionMatchIterator it = tag.globalMatch(text); it.hasNext();) {
    const QRegularExpressionMatch m = it.next();
    out += Convert(text.mid(at, m.capturedStart() - at), true, spinParity) + m.captured(0);
    at = m.capturedEnd();
  }
  return out + Convert(text.mid(at), true, spinParity);
}

bool HasNotation(const QString &text, bool spinParity) {
  return Sub().match(text).hasMatch() || Sup().match(text).hasMatch() || (spinParity && Spin().match(text).hasMatch());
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
    if (text.isEmpty() || !HasNotation(text)) return false;
    QToolTip::showText(help->globalPos(), Rich(text), w);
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
  RichItemDelegate(QAbstractItemDelegate *base, bool spinParity, QObject *parent)
      : QStyledItemDelegate(parent), base_(base), spinParity_(spinParity) {}
  void paint(QPainter *painter, const QStyleOptionViewItem &option, const QModelIndex &index) const override {
    const QString text = index.data(Qt::DisplayRole).toString();
    if (!HasNotation(text, spinParity_)) return base_->paint(painter, option, index);
    QStyleOptionViewItem opt(option);
    initStyleOption(&opt, index);
    opt.text.clear();
    QStyle *style = opt.widget ? opt.widget->style() : QApplication::style();
    style->drawControl(QStyle::CE_ItemViewItem, &opt, painter, opt.widget);
    const bool selected = opt.state & QStyle::State_Selected;
    DrawRich(painter, opt.rect.adjusted(6, 0, -2, 0), Rich(text, spinParity_), opt.font,
             opt.palette.color(selected ? QPalette::HighlightedText : QPalette::Text));
  }
  QSize sizeHint(const QStyleOptionViewItem &option, const QModelIndex &index) const override {
    return base_->sizeHint(option, index);
  }

 private:
  QAbstractItemDelegate *base_;
  bool spinParity_;
};

/// The combo's closed face: the frame and arrow by the style, the current text Rich.
class RichComboFace : public QObject {
 public:
  RichComboFace(bool spinParity, QObject *parent) : QObject(parent), spinParity_(spinParity) {}
  bool eventFilter(QObject *watched, QEvent *event) override {
    auto *c = qobject_cast<QComboBox *>(watched);
    if (!c || event->type() != QEvent::Paint || c->isEditable() || !HasNotation(c->currentText(), spinParity_))
      return false;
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
    DrawRich(&p, field.adjusted(2, 0, 0, 0), Rich(c->currentText(), spinParity_), c->font(),
             c->palette().color(c->isEnabled() ? QPalette::Active : QPalette::Disabled, QPalette::ButtonText));
    return true;
  }

 private:
  bool spinParity_;
};

}  // namespace

void RichCombo(QComboBox *combo, bool spinParity) {
  combo->setItemDelegate(new RichItemDelegate(combo->itemDelegate(), spinParity, combo));
  combo->installEventFilter(new RichComboFace(spinParity, combo));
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
