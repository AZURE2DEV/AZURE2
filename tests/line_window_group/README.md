# line_window_group

Capture into a broad unbound final state with `line_shape group` beside `line_window`: the final state is the
scattering state of the level matrix of the final level's whole J^pi group (background poles included), and each level
of the group is fed through a capture pair of its own (`src/LineWindow.cpp`, `include/LineWindow.h`). The exit pair
feeds the final level; another capture pair into the same nucleus and J^pi feeds the level of the group whose energy it
names (a pair into a background pole above the entrance energy is a closed photon channel at every data energy and
enters only here). Without `line_shape` (or with `line_shape level`) the line shape is the final level's alone
(`tests/ec_unbound_broad`).

At a node E_f the group's Brune level matrix A~ (Brune, PRC 66 (2002) 044611) gives w = A~ g~ (g~ the levels'
amplitudes in the open channel) = e^{i d} times a real vector, d the group's resonant phase; the level mu enters the
internal capture with

    A_mu(E_f) = sqrt(2 mu/(pi hbar^2 k)) sqrt(k a) sqrt(P) n_mu Re(e^{-i d} w_mu) / s,  n_mu = sqrt(1 + g~_mu^2 S'(E_mu)),

and the exterior of external capture is cos(d - phi) F + sin(d - phi) G. Since sqrt(2 mu/(pi hbar^2 k)) sqrt(k a)/s =
1/sqrt(pi), the windowed internal capture of one initial level is the multi-level feeding form of an unbound final
state (as for beta-delayed particle emission),

    sigma(E_f) ~ E_gamma^(2L+1) P(E_f) |sum_mu c_mu (A~ g~)_mu|^2 / pi,   c_mu = gamma_(lambda, mu) n_mu,

with gamma_(lambda, mu) the photon amplitude of the initial level into level mu's pair. n_mu makes a narrow level fed
alone a line of unit area, so that its photon widths keep the meaning they have for a capture into that level as a
final state of its own. For one level the form is the one-level line shape of `line_window` (A^2 = n^2 P |A~ g~|^2/pi);
with closed channels in the group the group's matrix keeps their shift's energy dependence, which the one-level shape
takes at E_R.

## Models (`models/`, written by `make_models.py`)

d + t (a = 5 fm) with the 3/2+ level at E_x = 16.9355 MeV (d + t s wave in channel spin 3/2, n + 4He d wave, as in
`tests/capture_tensor_ap`), which decays by E1 (1 eV) into the 5He 1/2- level at E_x = 1.27 MeV (pair 3; n + 4He p
wave, a = 3 fm, Gamma = 1.5 MeV). External capture off (`--ignore-externals`), so the entrance amplitude is common to
every final energy and every fed level. One extrapolation of sigma at four energies, `line_window 3000 keV`.

- `one_level`: the one-level line shape (`line_window` alone);
- `one_group`: `line_shape group` with the level alone in its group;
- `bg_level`: a 1/2- background pole at 26.8543 MeV (Gamma -40 MeV) in the group, one-level shape;
- `bg_group`: the same with `line_shape group` (the pole in the level matrix, not fed: the d+t session's kappa = 0);
- `bg_feed_p`, `bg_feed_m`: the pole also fed, through pair 4 (5He 1/2- at 26.8543 MeV), photon width +-3 eV;
- `feed_fit`: `bg_feed_p` with its capture widths and the group's widths free and one data set (written by `check.sh`
  from `bg_feed_p`'s cross sections, 3 % off in alternate directions);
- `bad_pair`: pair 4 at 20 MeV, no level of the group.

## Truths

- (a) `one_group` = `one_level` and `bg_level` = `one_level` (1e-9): the group construction reduces to the one-level
  shape, and the one-level shape ignores the pole. (`verify.py` also shows the identity in its own code: the explicit
  one-level formula and the feeding form agree to 1e-16 for one level.)
- (b) `bg_group`, `bg_feed_p`, `bg_feed_m` as ratios to `one_level` against `verify.py`: the feeding form above with
  its own Brune matrix (l = 1 neutral closed forms, the Brune amplitudes from the observed widths), integrated over the
  window with scipy's adaptive quadrature; the photon amplitude ratio gamma_4/gamma_3 from the widths with
  P_gamma = (|E_gamma|/hbar c)^3 at the level energy (the initial level's normalization cancels). 2e-5. The pole moves
  the window integral by +3.5 %, the fed pole by +19 % and -5 %.
- (c) the analytic gradient declines a group line shape (its nodes feed other channels than the exit's): the fit takes
  finite differences ("analytic block BAILED"), two step sizes agreeing to 1e-4.
- (d) refused: a capture pair into the group's J^pi that names no level of it; `line_shape group` with `--no-brune`
  (Brune only; the A-matrix route only); `line_shape` without `line_window` (`E_FIELD_NOT_APPLICABLE`).

**Origin.** The d+t session's request (2026-12-14): the JET LaBr3 spectrum of Rebai et al. (PRC 110, 014625 (2024))
cannot decide the gamma1 feeding (gamma1/gamma0 0.6-2.7 at equal chi2), so the feeding has to be fitted with the
capture data, which needs the background pole in the final state's line shape and a feeding amplitude per level.

**Run.** `./tests/line_window_group/check.sh build/src/AZURE2` (about a minute).
