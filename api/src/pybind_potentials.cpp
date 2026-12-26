// The hybrid potentials of a pyazr session (Session, pybind_api.cpp): the view pyazr's nuclear_potential reads, each
// pair's setting as the session's Config resolved it from the project's potential records.
#include <vector>

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "Config.h"

namespace py = pybind11;
using azure2::experiment::HybridPotentialSetting;

py::tuple SessionPotentialView(const Config &config, int pair) {
  const azure2::experiment::HybridPotentialSettings &p = config.potentials;
  const HybridPotentialSetting &s = pair ? p.For(pair) : p.defaults;
  const bool own = pair ? p.pairs.count(pair) > 0 : true;
  std::vector<double> spinOrbit;
  if (s.spin_orbit)
    spinOrbit = {s.spin_orbit->depth_MeV, s.spin_orbit->form.radius_fm, s.spin_orbit->form.diffuseness_fm,
                 s.spin_orbit->acts_on == azure2::physics::SpinOrbitParticle::Heavy ? 1.0 : 0.0};
  // the `wave` fields, one dict each (potential_background.md): None for a field the wave does not give
  py::list waves;
  for (const azure2::physics::PartialWave &w : s.waves) {
    py::dict d;
    d["l"] = w.l;
    d["J"] = w.two_j >= 0 ? py::object(py::float_(w.two_j / 2.0)) : py::object(py::none());
    d["depth"] = w.depth_MeV ? py::object(py::float_(*w.depth_MeV)) : py::object(py::none());
    d["width"] = w.width_fm ? py::object(py::float_(*w.width_fm)) : py::object(py::none());
    d["radius"] = w.radius_fm ? py::object(py::float_(*w.radius_fm)) : py::object(py::none());
    d["diffuseness"] = w.diffuseness_fm ? py::object(py::float_(*w.diffuseness_fm)) : py::object(py::none());
    if (w.background) {
      py::dict b;
      b["boundary"] = w.background->boundary;
      b["subtract"] = w.background->subtract_nodes;
      b["capture_interior"] = w.background->capture;
      b["charge_e1"] = w.background->charge_e1;
      b["charge_e2"] = w.background->charge_e2;
      d["background"] = b;
    } else {
      d["background"] = py::none();
    }
    d["only_bound_state"] = w.bound_state_only;
    // absorption and a depth slope inside the channel radius (potential_background.md section 15), or None
    if (w.interior_terms) {
      const azure2::physics::InteriorTerms &t = *w.interior_terms;
      auto optional = [](const std::optional<double> &x) {
        return x ? py::object(py::float_(*x)) : py::object(py::none());
      };
      py::dict i;
      i["absorption"] = t.absorption_MeV;
      i["absorption_shape"] = t.shape == azure2::physics::AbsorptionShape::Surface ? "surface" : "volume";
      i["absorption_radius"] = optional(t.radius_fm);
      i["absorption_diffuseness"] = optional(t.diffuseness_fm);
      i["absorption_width"] = optional(t.width_fm);
      i["absorption_onset"] = optional(t.onset_MeV);
      i["absorption_rise"] = t.rise_MeV;
      i["depth_slope"] = t.depth_slope;
      i["depth_reference"] = t.depth_reference_MeV;
      d["interior_terms"] = i;
    } else {
      d["interior_terms"] = py::none();
    }
    waves.append(d);
  }
  return py::make_tuple(s.enabled, s.ShapeName(), s.V0, s.R, s.a, s.r0, own, s.coulomb_radius_fm, spinOrbit,
                        s.matching_radius_fm, s.step_fm, waves);
}
