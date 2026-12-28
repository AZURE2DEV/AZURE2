// What the external-capture amplitudes depend on, fed to a hash: for the signature of a whole intEC file
// (ExternalCaptureSetup.cpp) and for the keys of its single columns (CaptureColumns.cpp), from one place, so that an
// input added to the one is in the other.
#include "ECSignatureHash.h"

#include <cinttypes>
#include <cstdio>

#include "CompoundSystem.h"
#include "Config.h"
#include "CoulombTable.h"
#include "PPair.h"
#include "PathwayTable.h"

void ECSignatureHash::Add(const char *text) {
  for (const char *c = text; *c; c++) {
    hash_ ^= (unsigned char)*c;
    hash_ *= 1099511628211ULL;
  }
  // A separator, so that ("1","23") and ("12","3") hash differently.
  hash_ ^= (unsigned char)';';
  hash_ *= 1099511628211ULL;
}

void ECSignatureHash::Add(double value) {
  char buffer[64];
  snprintf(buffer, sizeof(buffer), exact_ ? "%a" : "%.12e", value);
  Add(buffer);
}

void ECSignatureHash::Add(int value) {
  char buffer[32];
  snprintf(buffer, sizeof(buffer), "%d", value);
  Add(buffer);
}

std::string ECSignatureHash::Hex() const {
  char buffer[32];
  snprintf(buffer, sizeof(buffer), "%016" PRIx64, hash_);
  return buffer;
}

void HashECOptions(ECSignatureHash &hash, const Config &configure) {
  // Bump the version if what goes into the signature changes, so files written
  // under the old definition are recomputed rather than wrongly matched.
  // v2 (2026-10-23): the long-wavelength switch is part of the signature, and
  // the M1 amplitudes changed (sqrt(16/3) prefactor, no E1 charge function), so
  // every v1 file is recomputed once.
  // v3 (2026-10-26): the M1 spin-term sign for a cluster whose partner has
  // half-integer spin (ECIntegral.cpp), so every v2 file is recomputed once.
  // v4 (2026-10-26): the M1 orbital term is dropped on channel-spin-flip pathways (ECIntegral.cpp), so every
  // v3 file with such pathways is recomputed once.
  // v5 (2026-10-30): the file holds every digit (17 significant, was 6), so every v4 file is recomputed once.
  // v6 (2026-11-09): the Whittaker function of the final state is physics/coulomb's whittaker, not GSL's U
  // (coulomb.md section 1.4); the integrals move at ~1e-10 relative, so every v5 file is recomputed once.
  // v7 (2026-11-16): the Clebsch-Gordan and Racah coefficients of the amplitudes are those of physics/, not GSL's
  // 3j and 6j (AngCoeff.cpp); the integrals move at ~1e-14 relative, so every v6 file is recomputed once and a
  // result does not depend on whether a file from before was found.
  // v8 (2026-11-16): F of a neutral entrance pair (eta = 0) is the Riccati-Bessel function, no longer an upward
  // recurrence that was wrong for l >= 2 at rho << 1 (docs/upgrade/coulomb.md section 10); the integrals of a neutral
  // pair move (by ~1e-15 in the test projects), so every v7 file is recomputed once.
  // v9 (2026-11-18): the M1 amplitudes take the proton mass of CODATA 2018 (physics/ kProtonMass_MeV, 938.27208816 MeV,
  // 1.007276466617 u; was 1.00727638 u, 8.6e-8 lower; the owner's answer of 2026-11-18), so every v8 file is
  // recomputed once.
  hash.Add("AZURE2 EC signature v9");
  // The place of the option use_gsl_coul, retired on 2026-11-16 (docs/upgrade/coulomb.md section 9.1): a run with the
  // program's own Coulomb functions hashed 0 here, and they are the only ones now; the constant 0 is kept.
  hash.Add(0);
  hash.Add((configure.paramMask & Config::USE_LONGWAVELENGTH_APPROX) ? 1 : 0);
  // The convection current changes exact-form electric terms only; long-wavelength signatures stay as in v2.
  if (configure.ecConvectionCurrent && !(configure.paramMask & Config::USE_LONGWAVELENGTH_APPROX))
    hash.Add("convection current");
  hash.Add((configure.paramMask & Config::CALCULATE_REACTION_RATE) ? 1 : 0);
  hash.Add(configure.useHybridMethod ? 1 : 0);
  // Relativistic kinematics (relativistic=1 in <config>) change eta, rho and the flux factor of every amplitude.
  // Added only when on, so every non-relativistic file keeps its signature and is not recomputed; a relativistic
  // run no longer reads back a file written without the switch (2026-10-27, checklist t3-25).
  if (configure.relativistic) hash.Add("relativistic");
  // The Coulomb waves of the integrals come from the Coulomb table when one is used and can be read (CoulFunc), else
  // from the exact functions.  The table is named by what it holds (CoulombTable::ContentIdentity: header and a hash
  // of its values), not by its file, so a copy of the same table elsewhere reuses this file, and a table with other
  // values, or none, does not (tests/ec_table_signature).
  const CoulombTable *table = configure.useCoulombTable ? CoulombTable::Shared(configure.coulombTablePath) : nullptr;
  hash.Add(table ? ("coulomb table " + table->ContentIdentity()).c_str() : "exact Coulomb functions");
}

void HashECPathway(ECSignatureHash &hash, const CompoundSystem &compound, const azure2::EntrancePathways &pathways,
                   const azure2::ExternalRow &pathway, double level_energy) {
  const AChannel *finalChannel = compound.GetJGroup(pathway.final_group)->GetChannel(pathway.final_channel);
  hash.Add(pathway.l);
  hash.Add(pathway.mult);
  hash.Add((int)pathway.rad_type);
  hash.Add(pathway.J);
  hash.Add(finalChannel->GetL());
  hash.Add(finalChannel->GetS());
  hash.Add(compound.GetPair(finalChannel->GetPairNum())->GetPairKey());
  // A channel's own radius (<channelRadii>) only where it is not its pair's, which the pairs' part of the
  // signature holds: a file written before the records keeps its signature.
  {
    const azure2::InternalRow &through = pathways.internal[pathway.through_row];
    const AChannel *entranceChannel = compound.GetJGroup(through.group)->GetChannel(through.ch);
    const double finalRadius = finalChannel->GetRadius(), entranceRadius = entranceChannel->GetRadius();
    if (finalRadius != compound.GetPair(finalChannel->GetPairNum())->GetPairRadius() ||
        entranceRadius != compound.GetPair(entranceChannel->GetPairNum())->GetPairRadius()) {
      hash.Add("channel radii");
      hash.Add(finalRadius);
      hash.Add(entranceRadius);
    }
  }
  // An unbound final state is a narrow resonance (ECIntegral::IntegrateUnbound): marked only then, so
  // every other file keeps its signature.
  {
    const PPair *fp = compound.GetPair(finalChannel->GetPairNum());
    if (level_energy > fp->GetSepE() + fp->GetExE()) hash.Add("unbound final state v1");
  }
  hash.Add(pathway.channel_capture ? 1 : 0);
  if (pathway.channel_capture) {
    const azure2::InternalRow &chanCap = pathways.internal[pathway.cc_row];
    const AChannel *initial = compound.GetJGroup(chanCap.group)->GetChannel(chanCap.chp);
    hash.Add(initial->GetL());
    hash.Add(initial->GetS());
  }
}

void HashECPair(ECSignatureHash &hash, const PPair &pair,
                const std::optional<azure2::physics::HybridPotential> &potential) {
  hash.Add("pair");
  hash.Add(pair.GetPairKey());
  hash.Add(pair.GetPType());
  for (int i = 1; i <= 2; i++) {
    hash.Add(pair.GetZ(i));
    hash.Add(pair.GetM(i));
    hash.Add(pair.GetJ(i));
    hash.Add(pair.GetPi(i));
    hash.Add(pair.GetG(i));
  }
  hash.Add(pair.GetSepE());
  hash.Add(pair.GetExE());
  // the split between the two particles (column 32) only when it is set, so an older cache keeps its signature
  if (pair.GetLightExE() != 0.) {
    hash.Add("light excitation");
    hash.Add(pair.GetLightExE());
  }
  hash.Add(pair.GetPairRadius());
  // The hybrid potential bends the Coulomb functions of this pair, and so
  // both the entrance-channel phases and the final-state integrand.
  hash.Add(potential ? 1 : 0);
  if (potential)
    for (double v : azure2::physics::PotentialKey(potential)) hash.Add(v);
  // An interior background: its entrance waves are integrated directly, not from the energy table, since 2026-11-20
  // (the table was wrong near a pole of R0 and across a narrow resonance of the potential, ECTable.cpp), so a file
  // written before is recomputed.  Added only for a potential with a background: no other signature moves.
  bool background = false;
  if (potential)
    for (const azure2::physics::PartialWave &w : potential->waves) background = background || w.background.has_value();
  if (background) hash.Add("background direct v3");
}
