#ifndef AZURE2_UPOSCHECKS_H
#define AZURE2_UPOSCHECKS_H

class CompoundSystem;
class Config;
class Segment;

/// Whether a data set or extrapolation with a secondary gamma ray (UPOS) can be set up; false after an ERROR in the
/// run's log.  A particle exit: the decay of the heavy partner only.  A photon exit: the capture cascade (the
/// secondary gamma ray of the capture final state after an unobserved primary photon), refused with the RMC
/// formalism and for an analysing power.
bool UPOSAllowed(const CompoundSystem *compound, const Segment &segment, int key, bool isTest, const Config &configure);
/// The same for one term of the data set: the secondary decay of exit pair `exitKey` (a term of a sum or ratio takes
/// the data set's secondary settings with its own exit pair).  A secondary gamma ray's L (and L + 1 when delta is
/// not 0) must couple the decaying state's spin to Ic; a secondary particle's l and s likewise.
bool UPOSTermAllowed(const CompoundSystem *compound, const Segment &segment, int exitKey, int key, bool isTest,
                     const Config &configure);

/// The WARNING of a UPOS data set given at a lab angle after a particle exit (the angle is converted with the
/// kinematics of the light ejectile, not the gamma ray's); nothing for a capture cascade, whose angle is converted as
/// for any capture gamma ray.
void UPOSLabNote(const CompoundSystem *compound, const Segment &segment, int key, bool isTest, const Config &configure);

#endif
