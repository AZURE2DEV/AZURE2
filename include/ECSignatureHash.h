#ifndef AZURE2_ECSIGNATUREHASH_H
#define AZURE2_ECSIGNATUREHASH_H

#include <cstdint>
#include <optional>
#include <string>

#include "azure2/physics/HybridPotential.h"

class CompoundSystem;
class Config;
class PPair;
namespace azure2 {
struct EntrancePathways;
struct ExternalRow;
}  // namespace azure2

/*!
 * 64-bit FNV-1a over a stream of values, each written as text.  For the signature of an intEC file
 * (WorkingCopy::ECSignature) doubles are printed at fixed precision (%.12e) rather than hashed bit for bit, so the
 * signature survives a value that went through a text file and back, while still moving for any change that matters
 * to the integrals.  With `exact` they are printed as %a, every bit: the keys of the stored columns
 * (CaptureColumns.h), whose values stand in for a recomputation digit for digit.
 */
class ECSignatureHash {
 public:
  explicit ECSignatureHash(bool exact = false) : exact_(exact) {}
  void Add(const char *text);
  void Add(double value);
  void Add(int value);
  std::string Hex() const;
  uint64_t Value() const { return hash_; }

 private:
  bool exact_;
  uint64_t hash_ = 14695981039346656037ULL;
};

/// The version of the amplitudes and the options that select how they are computed.
void HashECOptions(ECSignatureHash &hash, const Config &configure);

/// One external pathway into a channel of the final state in J group `final_group`: its quantum numbers, the final
/// channel, the radii where they are not their pairs', and the channel it captures through.
void HashECPathway(ECSignatureHash &hash, const CompoundSystem &compound, const azure2::EntrancePathways &pathways,
                   const azure2::ExternalRow &pathway, double level_energy);

/// What the amplitudes take from a pair, with `potential` as its hybrid potential.
void HashECPair(ECSignatureHash &hash, const PPair &pair, const std::optional<azure2::physics::HybridPotential> &potential);

#endif
