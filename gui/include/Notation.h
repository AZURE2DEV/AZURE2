#ifndef NOTATION_H
#define NOTATION_H

#include <QString>

#include <functional>

class QAbstractButton;
class QApplication;
class QFont;
class QPainter;
class QRectF;
class QComboBox;
class QTableView;

/*!
 * Physics notation for the window: the ASCII forms the engine and the program's texts write (E_x, a_c, J^pi, chi^2,
 * MeV^1/2, fm^-1/2, Gamma_gamma, 1/2+) shown as sub- and superscripts.  Only symbols are touched: a symbol is a letter
 * or a Greek name with a subscript of at most three characters (or a Greek name), or a unit or symbol with a numeric
 * power; keyword names (areal_density, use_brune, output_dir, B_TABLE) and formula text (x^a1) stay as written.
 *
 * Plain gives Unicode (Eₓ, χ², MeV¹ᐟ², 1/2⁺) and leaves a subscript without Unicode letters (E_c, N_A) as it is, for
 * the widgets that show plain text only (buttons, headers, combo boxes, cells); Rich gives HTML with <sub> and <sup>
 * for every symbol, for labels and tooltips.  Install() makes every tr() text Plain (a translator) and every tooltip
 * Rich (an event filter).
 */
namespace notation {

/// `spinParity`: also 1/2+ -> 1/2⁺ (texts that hold spin-parities, as a level's label).
QString Plain(const QString &text, bool spinParity = false);
/// HTML; a plain `text` is escaped first, a rich one is converted outside its tags.
QString Rich(const QString &text, bool spinParity = false);
/// The Physics tab's texts (the physics table and the sessions write ASCII): also Greek names written as words (eta,
/// hbar), Z1 and m1, dOmega, sqrt( and powers in brackets ^(1/2).
QString PhysicsPlain(const QString &text);
QString PhysicsRich(const QString &text);
/// A physics-table name as a symbol: e_cm -> E_cm, m1_u (unit u) -> m₁, gamma_a (a width) -> Γₐ, gamma2_W -> γ²_W,
/// Fp -> F′, d_gamma -> d/dγ; a word stays a word (mass_number -> mass number).
QString Symbol(const QString &name, const QString &unit = QString(), bool rich = true);
/// `text` drawn in `rect` with `flags` (Qt::Align...), as rich text when it is (the plots' titles and legends).
void DrawText(QPainter *painter, const QRectF &rect, int flags, const QString &text);
/// The width of `text` (rich or plain) in `font`.
double TextWidth(const QFont &font, const QString &text);
/// A rich text's words without its tags (an export's header).
QString PlainText(const QString &text);
/// `button` (a check box, a push button) shows `text` Rich (Jπ with a raised π): a label over the button, which has
/// no text of its own then (its accessible name has the words).
void RichButtonText(QAbstractButton *button, const QString &text);
/// The engine's pair and reaction labels (p+12C, g+13N, 12C(p,g)13N) as nuclides: p+¹²C, γ+¹³N, ¹²C(p,γ)¹³N (Unicode:
/// for any widget).
QString Nuclides(const QString &text);
/// `x` to `digits` significant digits, a power of ten written as one: 8.45×10³, 1.2×10⁻⁵ (not 8.45e+03).
QString Number(double x, int digits = 6);
/// Units and numbers as written in the files, for display: cm2 -> cm², MeV*cm2/atom -> MeV·cm²/atom, 1e15 -> 10¹⁵,
/// 2e+17 -> 2×10¹⁷, keV^1/2 -> keV¹ᐟ²; text in double quotes (a formula) is left as it is.
QString Units(const QString &text);
/// A field's value for a table cell: Units, and nuclides' mass numbers raised (15N -> ¹⁵N).
QString Display(const QString &text);
/// True when Plain or Rich would change `text`.
bool HasNotation(const QString &text, bool spinParity = false);
/// The translator and the tooltip filter on `app`.
void Install(QApplication &app);
/// The horizontal header of `view` draws its labels Rich (E_c (MeV) with a subscript c); call it before the header is
/// set up (resize modes, moved or hidden sections belong to the new header).
void RichHeader(QTableView *view);
/// `combo` (not editable) draws its current text and its list's items Rich; the items' texts stay as they are (a unit
/// or a keyword the file stores, MeV^1/2).
void RichCombo(QComboBox *combo, bool spinParity = false);
/// The same with the item's rich text from `toRich` (an item it returns unchanged is drawn as usual).
void RichComboWith(QComboBox *combo, std::function<QString(const QString &)> toRich);

}  // namespace notation

#endif
