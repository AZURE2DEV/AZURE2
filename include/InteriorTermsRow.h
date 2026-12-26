// Absorption and a depth slope inside the channel radius of a pair's partial wave, as the engine's channels read
// them (physics/InteriorTerms.h, docs/upgrade/potential_background.md section 15).
#ifndef INTERIORTERMSROW_H
#define INTERIORTERMSROW_H

#include <complex>

class PPair;

/// Does the partial wave (l, two_j) of the pair have interior terms that act (W0 != 0 or a depth slope)?  two_j is
/// the key PPair::SpinOrbitTwoJ makes.  False beyond the matching radius, where the potential does not act.
bool HasInteriorTerms(const PPair *pair, int l, int two_j, double radius);

/// Delta R of the wave at the channel radius (fm) and the channel energy Ec (MeV, c.m.); 0 without acting terms.
std::complex<double> InteriorTermsDeltaR(const PPair *pair, int l, int two_j, double radius, double Ec);

/// A particle channel's row with Delta R folded in: S and P are the channel's shift and penetrability dressed by the
/// real background, `boundary` the channel's B_c; lo (S - B_c + i P on entry), sqrtP and expHSP are replaced, and
/// the outer phase is returned (1 without acting terms or with Delta R = 0: the row is then left as it is).
std::complex<double> FoldInteriorTermsIntoRow(const PPair *pair, int l, int two_j, std::complex<double> deltaR,
                                              double S, double P, double boundary, std::complex<double> &lo,
                                              double &sqrtP, std::complex<double> &expHSP);

/// What the levels read of a channel with interior terms at Ec: S = Re(L_b/D) + B_bg and P = Im(L_b/D), the real
/// and imaginary parts of the element the level matrix holds.  S and P on entry are the dressed ones.
void FoldInteriorTermsIntoLevelValues(const PPair *pair, int l, int two_j, double radius, double Ec, double &S,
                                      double &P);

/// What external capture reads of an entrance wave with interior terms at Ec (potential_background.md section 15.5):
/// with D = 1 - Delta R L_b and Dbar = 1 - Delta R L_b*, the wave outside a_c of the background alone is
/// e (cos(delta) F + sin(delta) G) with e = e^{i delta} = e^{-i phi~} s, s = sqrt(Dbar/D) (delta complex), and the
/// outgoing wave a level feeds is O(r) / (O~(a) D).  Both 1 (acts false) without acting terms or with Delta R = 0.
struct InteriorCaptureFactors {
  bool acts = false;
  std::complex<double> s{1.0, 0.0};
  std::complex<double> inverseD{1.0, 0.0};
};
InteriorCaptureFactors InteriorTermsCaptureFactors(const PPair *pair, int l, int two_j, double radius, double Ec);

#endif
