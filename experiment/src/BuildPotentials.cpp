// The `potential` records of <potentials> (BuildContext.h, BuildPotentials): docs/upgrade/project_format3.md section
// 3.11 and docs/upgrade/spin_orbit_potential.md section 3.3.  Each record names a particle pair of <levels> by its
// label (the pair-key rule of the data sets, section 3.5) and becomes that pair's HybridPotentialSetting; numbers are
// converted to fm and MeV with the unit table (bit-exact for fm and MeV).  A pair without a record has no potential.
#include <map>

#include "azure2/experiment/BuildContext.h"
#include "azure2/experiment/SpinOrbitChecks.h"

namespace azure2 {
namespace experiment {
namespace build {

namespace {

/// The pair as written: p+12C, a[3.0]+12C[4.439].
std::string PairText(const ParticlePair &p) {
  std::string s = p.light.text + (p.light.excited ? "[" + p.light.excitation.text + "]" : "") + "+" + p.heavy.text;
  if (p.state.kind == ResidualState::Excited) s += "[" + p.state.energy.text + "]";
  return s;
}

/// The value of a length or energy field or part in fm or MeV (the unit table's factor).
double InBase(const Value &v) { return Context::InBase(v.number, v.unit); }

/// The central term of the record into `s`.
void ReadCentral(const Value &central, HybridPotentialSetting &s) {
  const Value *depth = central.Get("depth");
  if (depth) s.V0 = InBase(*depth);
  if (central.word == "gaussian") {
    s.shape = physics::FormShape::Gaussian;
    if (const Value *w = central.Get("width")) s.r0 = InBase(*w);
    return;
  }
  s.shape = physics::FormShape::WoodsSaxon;
  if (const Value *r = central.Get("radius")) s.R = InBase(*r);
  if (const Value *a = central.Get("diffuseness")) s.a = InBase(*a);
}

/// The spin-orbit term of the record (spin_orbit woods_saxon depth radius diffuseness on light|heavy operator 2l.s).
physics::SpinOrbitTerm ReadSpinOrbit(const Value &so) {
  physics::SpinOrbitTerm t;
  if (const Value *d = so.Get("depth")) t.depth_MeV = InBase(*d);
  t.form.shape = physics::FormShape::WoodsSaxon;
  if (const Value *r = so.Get("radius")) t.form.radius_fm = InBase(*r);
  if (const Value *a = so.Get("diffuseness")) t.form.diffuseness_fm = InBase(*a);
  const Value *on = so.Get("on");
  t.acts_on = on && on->word == "heavy" ? physics::SpinOrbitParticle::Heavy : physics::SpinOrbitParticle::Light;
  return t;
}

/// "potential p12C: step not given, 0.0275 fm (the default)", the default as the schema row states it.
std::string DefaultNote(const ValidatedRecord &r, const std::string &field) {
  const RecordKind *kind = Schema::FindKind("potential");
  const FieldDef *f = kind ? kind->Find(field) : nullptr;
  return "potential " + r.name + ": " + field + " not given, " + (f ? f->defaultText : std::string("?")) + " (the default)";
}

/// The `wave` fields of the record (l, J, depth, width, background interior boundary subtract capture, only) into s.waves; false after an
/// error (reported).
/// The interior terms of a wave (absorption*, depth_slope, depth_reference; potential_background.md section 15), or
/// none.  `own` is the potential's pair.  False on an error (reported).
bool ReadInteriorTerms(Context &c, const ValidatedRecord &r, const Value &w, const physics::PartialWave &pw,
                       const HybridPotentialSetting &s, const PairInfo *own,
                       std::optional<physics::InteriorTerms> &out) {
  const Value *abs = w.Get("absorption"), *slope = w.Get("depth_slope"), *ref = w.Get("depth_reference");
  const Value *above = w.Get("absorption_above"), *onset = w.Get("absorption_onset"), *rise = w.Get("absorption_rise");
  const Value *shape = w.Get("absorption_shape");
  const std::string wave = "wave l " + std::to_string(pw.l) + ": ";
  auto fail = [&](const std::string &message) {
    c.Error(codes::kPotentialWave, r, "wave", wave + message);
    return false;
  };
  const bool gaussian = s.shape == physics::FormShape::Gaussian;
  if (!abs) {
    for (const char *word : {"absorption_shape", "absorption_radius", "absorption_diffuseness", "absorption_width",
                             "absorption_above", "absorption_onset", "absorption_rise"})
      if (w.Get(word)) return fail(std::string(word) + " belongs to an absorption: give absorption <W0>");
  }
  if (ref && !slope) return fail("depth_reference is the E0 of depth_slope: give depth_slope <V1>");
  if (!abs && !slope) return true;
  if (!pw.background)
    return fail("absorption and depth_slope act through the interior background (they change its R-function inside the "
                "channel radius): the wave needs background interior boundary <B_bg>");
  if (!pw.background->subtract_nodes.empty() || pw.background->capture)
    return fail("absorption and depth_slope are not built together with subtract or capture interior (the box states "
                "and the interior capture are those of the real, energy-independent potential)");
  physics::InteriorTerms t;
  if (abs) {
    t.absorption_MeV = InBase(*abs);
    if (!(t.absorption_MeV >= 0.0)) return fail("absorption W0 must not be negative (W0 > 0 removes flux)");
    if (shape && shape->word == "surface") {
      if (gaussian)
        return fail("absorption_shape surface is the derivative Woods-Saxon: it belongs to a woods_saxon central term");
      t.shape = physics::AbsorptionShape::Surface;
    }
    for (const char *word : {"absorption_radius", "absorption_diffuseness"})
      if (const Value *g = w.Get(word)) {
        if (gaussian) return fail(std::string(word) + " belongs to a woods_saxon central term");
        (std::string(word) == "absorption_radius" ? t.radius_fm : t.diffuseness_fm) = InBase(*g);
      }
    if (const Value *g = w.Get("absorption_width")) {
      if (!gaussian) return fail("absorption_width belongs to a gaussian central term");
      t.width_fm = InBase(*g);
    }
    if (above && onset) return fail("absorption_above and absorption_onset both give the onset: write one");
    if (onset) t.onset_MeV = InBase(*onset);
    if (above) {
      const std::string text = PairText(above->pair);
      const std::vector<int> keys = PairsNamed(above->pair.light, above->pair.heavy, above->pair.state, c.pairs_);
      if (keys.empty()) return fail("absorption_above: no pair of <levels> is " + text);
      if (keys.size() > 1)
        return fail("absorption_above: the label " + text + " names " + std::to_string(keys.size()) +
                    " pairs of <levels>; give the onset as a number, absorption_onset <energy>");
      const PairInfo *named = c.Pair(keys[0]);
      if (!named || !own) return fail("absorption_above: the pair " + text + " has no threshold to read");
      t.onset_MeV = named->threshold - own->threshold;
    }
    if (rise) {
      if (!t.onset_MeV)
        return fail("absorption_rise is the width of the rise above an onset: give absorption_above or "
                    "absorption_onset");
      t.rise_MeV = InBase(*rise);
    }
  }
  if (slope) t.depth_slope = slope->number.value;
  if (ref) t.depth_reference_MeV = InBase(*ref);
  out = t;
  return true;
}

bool ReadWaves(Context &c, const ValidatedRecord &r, HybridPotentialSetting &s, const PairInfo *own) {
  for (const Value *w : r.GetAll("wave")) {
    physics::PartialWave pw;
    if (const Value *l = w->Get("l")) pw.l = (int)l->integer;
    if (const Value *j = w->Get("J")) pw.two_j = j->spin.twice;
    if (const Value *d = w->Get("depth")) pw.depth_MeV = InBase(*d);
    if (const Value *wd = w->Get("width")) {
      if (s.shape != physics::FormShape::Gaussian) {
        c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + ": width belongs to a gaussian central term");
        return false;
      }
      pw.width_fm = InBase(*wd);
    }
    for (const char *word : {"radius", "diffuseness"})
      if (const Value *g = w->Get(word)) {
        if (s.shape != physics::FormShape::WoodsSaxon) {
          c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + ": " + word + " belongs to a woods_saxon central term");
          return false;
        }
        (std::string(word) == "radius" ? pw.radius_fm : pw.diffuseness_fm) = InBase(*g);
      }
    const Value *bg = w->Get("background"), *b = w->Get("boundary"), *sub = w->Get("subtract"), *cap = w->Get("capture");
    if (w->Get("only")) {
      if (bg) {
        c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + ": only bound_state and background exclude "
                                                    "each other (the background acts on the wave's channel functions)");
        return false;
      }
      pw.bound_state_only = true;
    }
    if (bg) {
      if (!b) {
        c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) +
                                                    ": background interior needs boundary <B_bg> (potential_background.md "
                                                    "section 2.2: the split depends on it)");
        return false;
      }
      physics::InteriorBackground ib;
      ib.boundary = b->number.value;
      if (sub) ib.subtract_nodes.push_back((int)sub->integer);
      ib.capture = cap != nullptr;
      for (const char *word : {"charge_e1", "charge_e2"})
        if (const Value *q = w->Get(word)) {
          if (!ib.capture) {
            c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + ": " + word +
                                                        " is the charge of the interior capture: it needs capture interior");
            return false;
          }
          (std::string(word) == "charge_e1" ? ib.charge_e1 : ib.charge_e2) = q->number.value;
        }
      pw.background = ib;
    } else if (b || sub || cap || w->Get("charge_e1") || w->Get("charge_e2")) {
      c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + ": boundary, subtract, capture and the interior charges belong to a background");
      return false;
    }
    if (!ReadInteriorTerms(c, r, *w, pw, s, own, pw.interior_terms)) return false;
    for (const physics::PartialWave &o : s.waves)
      if (o.l == pw.l && o.two_j == pw.two_j) {
        c.Error(codes::kPotentialWave, r, "wave", "wave l " + std::to_string(pw.l) + " is given twice for the same J");
        return false;
      }
    s.waves.push_back(pw);
  }
  // `only bound_state` serves the interior capture: without a wave that asks for it the field would do nothing
  bool bound = false, capture = false;
  for (const physics::PartialWave &w : s.waves) {
    bound = bound || w.bound_state_only;
    capture = capture || (w.background && w.background->capture);
  }
  if (bound && !capture) {
    c.Error(codes::kPotentialWave, r, "wave", "only bound_state gives the bound-state shape of the interior capture; no wave "
                                              "of this potential has capture interior");
    return false;
  }
  return true;
}

}  // namespace

void BuildPotentials(Context &c) {
  std::map<int, const ValidatedRecord *> recordOfPair;
  for (const ValidatedRecord &r : c.v_.records) {
    if (r.kind != "potential") continue;
    const Value *pair = r.Get("pair");
    const Value *central = r.Get("central");
    const Value *coulomb = r.Get("coulomb_radius");
    if (!pair || !central || !coulomb) continue;  // reported by the validator
    const std::string text = PairText(pair->pair);
    int key = 0;
    if (!ResolvePair(c, r, "pair", "the pair " + text, pair->pair.light, pair->pair.heavy, pair->pair.state, text, "pair_key", key))
      continue;
    const PairInfo *info = c.Pair(key);
    if (info && info->kind != 0) {
      c.Error(codes::kPotentialPairKind, r, "pair",
              "pair " + std::to_string(key) + " (" + PairLabel(*info) + ") is a " + PairKindWord(info->kind) +
                  " pair; a hybrid potential bends the radial waves of two particles and belongs to a particle pair");
      continue;
    }
    const auto first = recordOfPair.find(key);
    if (first != recordOfPair.end()) {
      c.Error(codes::kPotentialTwice, r, "pair",
              "pair " + std::to_string(key) + " (" + text + ") has a potential already (potential " + first->second->name +
                  ", line " + std::to_string(first->second->line) + "); one record per pair");
      continue;
    }
    recordOfPair[key] = &r;
    const Value *spinOrbit = r.Get("spin_orbit");
    if (spinOrbit && c.opt_.relativistic) {
      c.Error(codes::kSoRelativistic, r, "spin_orbit", "a spin-orbit term cannot be combined with relativistic=1 (<config>)");
      continue;
    }
    if (c.opt_.relativistic) {
      // The potential acts in a Schroedinger equation between a_c and the matching radius: no relativistic form.
      c.Error(codes::kPotentialRelativistic, r, "", "a hybrid potential cannot be combined with relativistic=1 (<config>)");
      continue;
    }
    HybridPotentialSetting s;
    s.enabled = true;
    ReadCentral(*central, s);
    if (spinOrbit) {
      s.spin_orbit = ReadSpinOrbit(*spinOrbit);
      const SpinOrbitRefusal refusal = info ? SpinOrbitPairRefusal(info->twoJLight, info->twoJHeavy, s.spin_orbit->acts_on,
                                                                   std::to_string(key) + " (" + PairLabel(*info) + ")")
                                            : SpinOrbitRefusal();
      if (refusal) {
        c.Error(refusal.code.c_str(), r, "spin_orbit", refusal.message);
        continue;
      }
    }
    if (!ReadWaves(c, r, s, info)) continue;
    s.coulomb_radius_fm = InBase(*coulomb);
    // r_m and the step: the table's defaults (HybridPotentialSetting's, the solver's) when absent, written to the log
    if (const Value *m = r.Get("matching_radius"))
      s.matching_radius_fm = InBase(*m);
    else
      c.out_.potentialNotes.push_back(DefaultNote(r, "matching_radius"));
    if (const Value *h = r.Get("step"))
      s.step_fm = InBase(*h);
    else
      c.out_.potentialNotes.push_back(DefaultNote(r, "step"));
    c.out_.potentials.pairs[key] = s;
    c.out_.potentialRecords[key] = {r.name, r.line};
  }

  // The THM vertex uses point-Coulomb waves: a THM data set or extrapolation whose entrance pair has a potential is
  // refused (the engine's ThmVertexAllowsPair makes the same check on an old project).
  for (const std::vector<Member> *members : {&c.data_, &c.extrapolations_})
    for (const Member &m : *members) {
      if (!m.record->Has("thm")) continue;
      const auto p = recordOfPair.find(m.entranceKey);
      if (p == recordOfPair.end()) continue;
      const PairInfo *info = c.Pair(m.entranceKey);
      const bool spinOrbit = p->second->Has("spin_orbit");
      c.Error(spinOrbit ? codes::kSoThm : codes::kThmHybridPotential, *m.record, "thm",
              "the entrance pair " + std::to_string(m.entranceKey) + " (" + (info ? PairLabel(*info) : std::string("?")) +
                  ") has a hybrid potential" + (spinOrbit ? " with a spin-orbit term" : "") + " (potential " +
                  p->second->name + "); the THM vertex uses point-Coulomb waves and is not built with a potential: "
                  "remove the potential record of the pair, or the THM data set");
    }
}

}  // namespace build
}  // namespace experiment
}  // namespace azure2
