// Model data: a validated datum record resolved against <levels> (ModelDatum.h; project_format3.md section 3.10).
#include "azure2/experiment/ModelDatum.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "azure2/experiment/Quantities.h"

namespace azure2 {
namespace experiment {

bool ModelDataBuild::Ok() const {
  for (const Diagnostic &d : diagnostics)
    if (d.severity == Severity::Error) return false;
  return true;
}

namespace {

std::string Fmt(double x) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.6g", x);
  return buf;
}

std::string JpiText(int twoJ, int parity) {
  const std::string j = twoJ % 2 ? std::to_string(twoJ) + "/2" : std::to_string(twoJ / 2);
  return j + (parity < 0 ? "-" : "+");
}

class Builder {
 public:
  Builder(const std::vector<LevelInfo> &levels, const std::vector<PairInfo> &pairs, ModelDataBuild &out)
      : levels_(levels), pairs_(pairs), out_(out) {}

  void Add(const ValidatedRecord &r) {
    record_ = &r;
    ok_ = true;
    ModelDatum d;
    d.name = r.name;
    d.line = r.line;
    const Value *q = r.Get("quantity");
    const Value *value = r.Get("value");
    const Value *error = r.Get("error");
    if (!q || !value || !error || !value->unit || !error->unit) return;  // the validator said why
    d.quantityName = q->word;
    // The row of the quantity table (Quantities.cpp) says what the datum is to the engine and what the build checks
    // (DatumRule; docs/upgrade/data_model.md section 11).  A datum row without one: experiment_quantities, check 27.
    const Quantity *row = FindQuantity(q->word);
    if (!row || !row->datum.given) return;
    const DatumRule &rule = row->datum;
    d.quantity = rule.quantity;
    d.unit = value->unit->token;
    d.unitFactor = value->unit->factor;
    d.value = ToBase(value->number.value, value->unit);
    d.error = ToBase(error->number.value, error->unit);
    if (const Value *s = r.Get("source")) d.source = s->word;
    if (const Value *im = r.Get("imag")) {
      const Value *ie = r.Get("imag_error");
      if (!im->unit || !ie || !ie->unit) return;
      d.hasImag = true;
      d.imag = ToBase(im->number.value, im->unit);
      d.imagError = ToBase(ie->number.value, ie->unit);
    }
    if (rule.check == DatumCheck::kSWavePair) {
      ScatteringLengthPair(d);
    } else {
      const LevelInfo *level = Level(d);
      if (!level) return;
      LevelPairs(d, *level, rule);
    }
    if (ok_) out_.data.push_back(d);
  }

 private:
  void Report(Severity severity, const char *code, const std::string &field, const std::string &message,
              const std::vector<std::string> &allowed = {}) {
    Diagnostic x;
    x.severity = severity;
    x.code = code;
    x.section = "modelData";
    x.recordKind = "datum";
    x.record = record_->name;
    x.field = field;
    x.line = record_->line;
    for (const ValidatedField &f : record_->fields)
      if (f.key == field) {
        x.line = f.line;
        x.column = f.col;
      }
    x.allowed = allowed;
    x.message = "datum '" + record_->name + "'" + (field.empty() ? "" : ", field '" + field + "'") + ": " + message;
    out_.diagnostics.push_back(x);
    if (severity == Severity::Error) ok_ = false;
  }

  /// The level of the datum: its ID and J^pi (F13 (a)).
  const LevelInfo *Level(ModelDatum &d) {
    const Value *id = record_->Get("level");
    const Value *jpi = record_->Get("J");
    if (!id || !jpi) {
      ok_ = false;
      return nullptr;
    }
    d.levelId = (int)id->integer;
    d.jpi = jpi->spin.text;
    std::vector<const LevelInfo *> withId, matching;
    for (const LevelInfo &l : levels_)
      for (int i : l.ids)
        if (i == d.levelId) {
          withId.push_back(&l);
          if (l.twoJ == jpi->spin.twice && l.parity == jpi->spin.parity) matching.push_back(&l);
        }
    if (withId.empty()) {
      Report(Severity::Error, codes::kUnknownLevel, "level",
             "no active level of <levels> has the ID " + std::to_string(d.levelId));
      return nullptr;
    }
    if (matching.empty()) {
      const LevelInfo &l = *withId.front();
      Report(Severity::Error, codes::kLevelJpi, "J",
             "level " + std::to_string(d.levelId) + " is " + JpiText(l.twoJ, l.parity) + " (E_x = " + Fmt(l.energy) +
                 " MeV); the datum says " + jpi->spin.text);
      return nullptr;
    }
    // One ID and J^pi in several compound nuclei (an isospin level, whose members share the ID): the datum's
    // `nucleus`, else the compound nucleus of its `pair`, picks the member; a `nucleus` must match in every case.
    int wantZ = 0, wantA = 0;
    std::string wantText;
    if (const Value *nucleus = record_->Get("nucleus")) {
      wantZ = nucleus->nucleus.Z;
      wantA = nucleus->nucleus.A;
      wantText = nucleus->nucleus.text;
    } else if (const Value *pair = record_->Get("pair"); pair && matching.size() > 1) {
      wantZ = pair->pair.light.Z + pair->pair.heavy.Z;
      wantA = pair->pair.light.A + pair->pair.heavy.A;
      wantText = "the compound nucleus of the pair " + pair->pair.light.text + " + " + pair->pair.heavy.text;
    }
    if (wantA > 0) {
      std::vector<const LevelInfo *> inNucleus;
      for (const LevelInfo *l : matching)
        if (l->nucleusZ == wantZ && l->nucleusA == wantA) inNucleus.push_back(l);
      if (inNucleus.empty()) {
        std::string where;
        for (const LevelInfo *l : matching)
          where += (where.empty() ? "" : ", ") + std::string("E_x = ") + Fmt(l->energy) + " MeV in Z = " +
                   std::to_string(l->nucleusZ) + ", A = " + std::to_string(l->nucleusA);
        Report(Severity::Error, codes::kUnknownLevel, record_->Get("nucleus") ? "nucleus" : "pair",
               "level " + std::to_string(d.levelId) + " (" + jpi->spin.text + ") is not in " + wantText + " (Z = " +
                   std::to_string(wantZ) + ", A = " + std::to_string(wantA) + "): " + where);
        return nullptr;
      }
      matching = inNucleus;
    }
    if (matching.size() > 1) {
      Report(Severity::Error, codes::kUnknownLevel, "level",
             "two levels of J^pi " + jpi->spin.text + " have the ID " + std::to_string(d.levelId) + " (E_x = " +
                 Fmt(matching[0]->energy) + " and " + Fmt(matching[1]->energy) + " MeV): give them distinct IDs, or, "
                 "for an isospin level whose members share the ID, name the member's compound nucleus (nucleus <name>)");
      return nullptr;
    }
    d.group = matching[0]->group;
    d.level = matching[0]->level;
    return matching[0];
  }

  /// One pair key from a list of candidates, or 0 with a refusal.
  int OnePair(const std::vector<int> &keys, const std::string &field, const std::string &what) {
    if (keys.empty()) {
      Report(Severity::Error, codes::kUnknownPair, field, UnknownPairMessage(what), PairListing(pairs_));
      return 0;
    }
    if (keys.size() > 1) {
      Report(Severity::Error, codes::kAmbiguousPair, field,
             AmbiguousPairMessage(what, keys, "the label does not tell them apart (a datum cannot carry a pair key)"));
      return 0;
    }
    return keys[0];
  }

  bool IsChannel(const LevelInfo &level, int pairKey, int l = -1, int twoS = -1) const {
    for (const LevelChannelInfo &c : level.channels)
      if (c.pairKey == pairKey && (l < 0 || c.l == l) && (twoS < 0 || c.twoS == twoS)) return true;
    return false;
  }

  void NeedChannel(const LevelInfo &level, int pairKey, const std::string &field, int l = -1, int twoS = -1) {
    if (!ok_ || IsChannel(level, pairKey, l, twoS)) return;
    const PairInfo *p = PairByKey(pairKey, pairs_);
    std::string what = "pair " + std::to_string(pairKey) + (p ? " (" + PairLabel(*p) + ")" : "");
    if (l >= 0) what += " with l = " + std::to_string(l) + " and s = " + (twoS % 2 ? std::to_string(twoS) + "/2" : std::to_string(twoS / 2));
    Report(Severity::Error, codes::kNotAChannel, field,
           what + " is no channel of level " + std::to_string(record_->Get("level")->integer) + " (" +
               JpiText(level.twoJ, level.parity) + ")");
  }

  int ReactionPair(const SingleReaction &r, bool entrance) {
    const std::string what = entrance ? "the entrance " + r.projectile.text + " + " + r.target.text
                                      : "the exit " + r.ejectile.text + " + " + r.residual.text;
    if (entrance) return OnePair(PairsNamed(r.projectile, r.target, r.targetState, pairs_), "reaction", what);
    return OnePair(PairsNamed(r.ejectile, r.residual, r.state, pairs_), "reaction", what);
  }

  /// What the datum names in <levels>, from its fields (the row's fields decide which a validated record has): the
  /// frame; a reaction's entrance and exit pairs; a channel (pair, l, s); a pair; then the row's check (DatumCheck).
  void LevelPairs(ModelDatum &d, const LevelInfo &level, const DatumRule &rule) {
    if (const Value *frame = record_->Get("frame")) d.frame = frame->word;
    if (record_->Get("reaction")) {
      ReactionPairs(d, level);
    } else if (record_->Get("l")) {
      ChannelField(d, level, rule);
    } else if (record_->Get("pair")) {
      PairField(d, level);
    }
    if (ok_) Check(d, level, rule);
  }

  /// The entrance and exit pairs of a reaction (one reaction, no [total] exit), each a channel of the level.
  void ReactionPairs(ModelDatum &d, const LevelInfo &level) {
    const Value *reaction = record_->Get("reaction");
    if (reaction->reaction.terms.empty()) {
      ok_ = false;
      return;
    }
    const SingleReaction &r = reaction->reaction.terms[0].reaction;
    if (reaction->reaction.op != ReactionExpr::Single || r.state.kind == ResidualState::Total) {
      Report(Severity::Error, codes::kReactionNotAllowed, "reaction",
             "a " + d.quantityName + " names one entrance and one exit pair (no sum, ratio or [total])");
      return;
    }
    d.entrancePair = ReactionPair(r, true);
    d.exitPair = ReactionPair(r, false);
    if (!ok_) return;
    NeedChannel(level, d.entrancePair, "reaction");
    NeedChannel(level, d.exitPair, "reaction");
  }

  /// One channel (pair, l, s) of the level; s is one channel spin, not 'coherent'.
  void ChannelField(ModelDatum &d, const LevelInfo &level, const DatumRule &rule) {
    const Value *l = record_->Get("l");
    const Value *s = record_->Get("s");
    if (!s) {
      ok_ = false;
      return;
    }
    if (s->word == "coherent") {
      Report(Severity::Error, codes::kFieldNotApplicable, "s", rule.what + " belongs to one channel spin, not 'coherent'");
      return;
    }
    PairField(d, level);
    if (!ok_) return;
    d.l = (int)l->integer;
    d.twoS = s->Get("spin") ? s->Get("spin")->spin.twice : -1;
    NeedChannel(level, d.pair, "s", d.l, d.twoS);
  }

  /// The row's check of the level against a threshold (DatumCheck), after the fields resolved.
  void Check(const ModelDatum &d, const LevelInfo &level, const DatumRule &rule) {
    switch (rule.check) {
      case DatumCheck::kNone:
      case DatumCheck::kSWavePair:
        return;
      case DatumCheck::kResonance: {
        const PairInfo *in = PairByKey(d.entrancePair, pairs_);
        if (!in) return;
        const double Er = level.energy - in->threshold;  // MeV, c.m. of the entrance pair
        if (Er <= 0.0) {
          Report(Severity::Error, codes::kOutOfRange, "level",
                 "level " + std::to_string(d.levelId) + " lies " + Fmt(-Er) + " MeV below the " + PairLabel(*in) +
                     " threshold (E_r = " + Fmt(Er) + " MeV): a subthreshold level has no strength; use an anc");
          return;
        }
        Warnings(level, Er);
        return;
      }
      case DatumCheck::kClosedChannel: {
        const PairInfo *p = PairByKey(d.pair, pairs_);
        if (p && level.energy >= p->threshold)
          Report(Severity::Error, codes::kFieldNotApplicable, "pair",
                 "level " + std::to_string(d.levelId) + " lies " + Fmt(level.energy - p->threshold) + " MeV above the " +
                     PairLabel(*p) + " threshold: " + rule.what + " belongs to a closed channel (give a partial_width)");
        return;
      }
      case DatumCheck::kOpenChannel: {
        const PairInfo *p = PairByKey(d.pair, pairs_);
        if (p && level.energy <= p->threshold)
          Report(Severity::Error, codes::kFieldNotApplicable, "pair",
                 "level " + std::to_string(d.levelId) + " lies " + Fmt(p->threshold - level.energy) + " MeV below the " +
                     PairLabel(*p) + " threshold: " + rule.what + " belongs to an open channel (give an anc)");
        return;
      }
    }
  }

  void PairField(ModelDatum &d, const LevelInfo &level) {
    const Value *pair = record_->Get("pair");
    if (!pair) {
      ok_ = false;
      return;
    }
    d.pair = OnePair(PairsNamed(pair->pair.light, pair->pair.heavy, pair->pair.state, pairs_), "pair",
                     "the pair " + pair->pair.light.text + " + " + pair->pair.heavy.text);
    if (ok_) NeedChannel(level, d.pair, "pair");
  }

  void Warnings(const LevelInfo &level, double Er) {
    if (level.width < 0.0) return;
    if (level.width > 0.01 * Er)
      Report(Severity::Warning, codes::kBroadLevel, "level",
             "Gamma / E_r = " + Fmt(100.0 * level.width / Er) + " % > 1 % (Gamma = " + Fmt(1e3 * level.width) +
                 " keV, E_r = " + Fmt(1e3 * Er) + " keV, from <levels>): omega gamma of eq. (8) and the area of the "
                 "resonance differ (data_kinds.md section 4.7)");
    for (const LevelInfo &o : levels_)
      if (o.group == level.group && o.level != level.level && std::fabs(o.energy - level.energy) < 10.0 * level.width)
        Report(Severity::Warning, codes::kNearbyLevel, "level",
               "another level of J^pi " + JpiText(level.twoJ, level.parity) + " lies at E_x = " + Fmt(o.energy) +
                   " MeV, within 10 Gamma (" + Fmt(1e3 * level.width) + " keV) of this one at " + Fmt(level.energy) +
                   " MeV: the two interfere, and omega gamma of eq. (8) is not the area of the resonance");
  }

  void ScatteringLengthPair(ModelDatum &d) {
    const Value *pair = record_->Get("pair");
    const Value *s = record_->Get("s");
    if (!pair || !s) {
      ok_ = false;
      return;
    }
    d.pair = OnePair(PairsNamed(pair->pair.light, pair->pair.heavy, pair->pair.state, pairs_), "pair",
                     "the pair " + pair->pair.light.text + " + " + pair->pair.heavy.text);
    if (!ok_) return;
    const PairInfo *p = PairByKey(d.pair, pairs_);
    if (p->kind != 0) {
      Report(Severity::Error, codes::kNotAChannel, "pair", "a scattering length belongs to a particle pair");
      return;
    }
    if (s->word == "coherent") {
      d.coherent = true;
      if (p->identical)
        Report(Severity::Error, codes::kFieldNotApplicable, "s",
               "the coherent combination is not defined for a pair of identical particles");
      return;
    }
    d.twoS = s->Get("spin") ? s->Get("spin")->spin.twice : -1;
    // s-wave channel spins: |j1 - j2| ... j1 + j2; identical particles, s even (l + s even).
    const int lo = std::abs(p->twoJLight - p->twoJHeavy), hi = p->twoJLight + p->twoJHeavy;
    const bool allowed = d.twoS >= lo && d.twoS <= hi && (d.twoS - lo) % 2 == 0 && (!p->identical || d.twoS % 4 == 0);
    if (!allowed)
      Report(Severity::Error, codes::kNotAChannel, "s",
             "pair " + std::to_string(p->key) + " (" + PairLabel(*p) + ") has no s-wave channel with channel spin " +
                 s->Get("spin")->spin.text);
  }

  const std::vector<LevelInfo> &levels_;
  const std::vector<PairInfo> &pairs_;
  ModelDataBuild &out_;
  const ValidatedRecord *record_ = nullptr;
  bool ok_ = true;
};

}  // namespace

ModelDataBuild BuildModelData(const ValidationResult &validated, const std::vector<LevelInfo> &levels,
                              const std::vector<PairInfo> &pairs) {
  ModelDataBuild out;
  Builder b(levels, pairs, out);
  for (const ValidatedRecord &r : validated.records)
    if (r.kind == "datum") b.Add(r);
  return out;
}

}  // namespace experiment
}  // namespace azure2
