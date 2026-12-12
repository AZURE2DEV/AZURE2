#ifndef NOTATION_H
#define NOTATION_H

#include <QString>

class QApplication;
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

}  // namespace notation

#endif
