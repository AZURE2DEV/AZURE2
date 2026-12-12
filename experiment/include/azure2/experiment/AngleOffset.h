#ifndef AZURE2_EXPERIMENT_ANGLEOFFSET_H
#define AZURE2_EXPERIMENT_ANGLEOFFSET_H

#include <string>

#include "azure2/experiment/Frames.h"

namespace azure2 {
namespace experiment {

/*!
 * An offset d (deg) of the detection angle of a measurement (an angle_scale record, kind angle_shift of the parameter
 * vector).  With the offset in the lab (frame lab) the detector stood at theta_lab + d; with it in the c.m. (frame cm)
 * the c.m. angle is theta_c.m. + d.  A row given at a lab angle is converted at theta_lab + d by ConvertRow (nothing
 * here).  A row given at a c.m. angle theta_c.m. with a lab offset is taken to the lab, offset, and taken back, at the
 * row's lab energy (after its energy shift), non-relativistically: with g = v_c.m. / v'_3 the speed of the c.m. over
 * the c.m. speed of the detected particle 3,
 *
 *   tan theta_lab = sin theta_c.m. / (cos theta_c.m. + g),        sin(theta_c.m. - theta_lab) = g sin theta_lab,   (1)
 *
 * g = m1/m2 for elastic scattering and g^2 = a13/a24 of Marion and Young (Nuclear Reaction Analysis, 1968) for a
 * reaction, a function of E_lab through the Q value.  For g > 1 two c.m. angles reach a lab angle inside the cone
 * sin theta_lab < 1/g; the one nearest the row's own c.m. angle is taken (the branch of the row).  The Jacobian
 * dOmega_lab/dOmega_c.m. is not touched: the value of a c.m.-angle row stays as given (the offset moves its angle).
 */

/// g = v_c.m. / v'_3 of a beam of lab energy eLab (MeV) for the partitions of `rule` (non-relativistic): m1/m2 of the
/// entrance for elastic scattering (rule.elastic), sqrt(a13/a24) for a reaction.  False below the exit's threshold.
bool EjectileSpeedRatio(const FrameRule &rule, double eLab, double &g);

/// theta_lab (deg) of a particle emitted at theta_c.m. (deg) with speed ratio g, Eq. (1).
double LabAngleOfCM(double g, double thetaCM);

/// The c.m. angle (deg) at which a particle reaches lab angle thetaLab (deg), Eq. (1): theta_lab + asin(g sin
/// theta_lab), or for g > 1 also theta_lab + 180 - asin(g sin theta_lab); of the angles that reach it, the one
/// nearest nearCM.  False where none does (outside [0, 180] deg, or beyond the cone g sin theta_lab > 1).
bool CMAngleOfLab(double g, double thetaLab, double nearCM, double &thetaCM);

/// The c.m. angle of a row given at c.m. angle thetaCM (deg) whose lab angle is off by dLab (deg), at lab energy eLab
/// (MeV): LabAngleOfCM, + dLab, CMAngleOfLab nearest thetaCM.  False, with `why`, below the exit's threshold or where
/// no c.m. angle reaches the offset lab angle.
bool OffsetCMAngleInLab(const FrameRule &rule, double eLab, double thetaCM, double dLab, double &out, std::string &why);

}  // namespace experiment
}  // namespace azure2

#endif
