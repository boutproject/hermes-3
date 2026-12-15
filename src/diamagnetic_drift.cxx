#include <bout/derivs.hxx>
#include <bout/difops.hxx>
#include <bout/fv_ops.hxx>
#include <bout/vecops.hxx>

#include "../include/diamagnetic_drift.hxx"
#include "../include/div_ops.hxx"

using bout::globals::mesh;

DiamagneticDrift::DiamagneticDrift(std::string name, Options& alloptions,
                                   Solver* UNUSED(solver))
    : NamedComponent(name, {readIfSet("species:{all_species}:{input}"),
                            readWrite("species:{all_species}:{output}")}) {

  // Get options for this component
  auto& options = alloptions[name];
  const auto* coord = mesh->getCoordinates();
  bndry_flux =
      options["bndry_flux"].doc("Allow fluxes through boundary?").withDefault<bool>(true);

  diamag_form = options["diamag_form"]
                    .doc("Form of diamagnetic drift: 0 = gradient; 1 = divergence")
                    .withDefault(Field2D(1.0));

  // Read curvature vector
  Curlb_B.covariant = false; // Contravariant
  if (mesh->get(Curlb_B, "bxcv")) {
    Curlb_B.x = Curlb_B.y = Curlb_B.z = 0.0;
  }

  Options& paralleltransform = Options::root()["mesh"]["paralleltransform"];
  if (paralleltransform.isSet("type")
      and paralleltransform["type"].as<std::string>() == "shifted") {
    Field2D I;
    if (mesh->get(I, "sinty")) {
      I = 0.0;
    }
    Curlb_B.z += I * Curlb_B.x;
  }

  // Normalise

  // Get the units
  const auto& units = alloptions["units"];
  BoutReal Bnorm = get<BoutReal>(units["Tesla"]);
  BoutReal Lnorm = get<BoutReal>(units["meters"]);

  Curlb_B.x /= Bnorm;
  Curlb_B.y *= SQ(Lnorm);
  Curlb_B.z *= SQ(Lnorm);

  Curlb_B *= 2. / coord->Bxy();

  logB = log(coord->Bxy());

  if (mesh->isFci()) {
    bracket_factor = sqrt(coord->g_22()) / (coord->J() * coord->Bxy());
  } else {
    bracket_factor = 1.0;
  }

  // Fci does not use Curlb_B
  if (!mesh->isFci()) {
    // Set drift to zero through sheath boundaries.
    // Flux through those cell faces should be set by sheath.
    for (RangeIterator r = mesh->iterateBndryLowerY(); !r.isDone(); r++) {
      for (int k = 0; k < Curlb_B.y.getNz(); ++k) {
        Curlb_B.y(r.ind, mesh->ystart - 1, k) = -Curlb_B.y(r.ind, mesh->ystart, k);
      }
    }
    for (RangeIterator r = mesh->iterateBndryUpperY(); !r.isDone(); r++) {
      for (int k = 0; k < Curlb_B.y.getNz(); ++k) {
        Curlb_B.y(r.ind, mesh->yend + 1, k) = -Curlb_B.y(r.ind, mesh->yend, k);
      }
    }
  }

  // FIXME: density, pressure, and momentum will not be read even if
  // they are defined if charge and temperature were not defined for
  // that species.
  substitutePermissions("input",
                        {"charge", "temperature", "density", "pressure", "momentum"});
  // FIXME: These will actually only be written if density, pressure,
  // and momentum are set, respectively. They also require charge and
  // temperature to have been set.
  substitutePermissions("output", {"density_source", "energy_source", "momentum_source"});
}

void DiamagneticDrift::transform_impl(GuardedOptions& state) {
  // FCI meshes: the magnetic drift is v_d = (2 T / q) b x Grad(log B) / B, so
  // Div(f v_d) = Div_n_bxGrad_f_B_XPPM(2 T f / q, log B). This uses the operator and
  // the scheme (hermes:fci_exb_scheme) of the E x B advection, and conserves f with
  // arakawa and centred. With upwind the previous advective form is kept:
  // 2 [log B, T f / q] times bracket_factor = sqrt(g_22) / (J B) outside the bracket.
  const bool fci_flux_form = mesh->isFci() and (fciExbScheme() != FciExbScheme::upwind);

  // Iterate through all subsections
  GuardedOptions allspecies = state["species"];

  for (auto& kv : allspecies.getChildren()) {
    GuardedOptions species = allspecies[kv.first]; // Note: Need non-const

    if (!(species.isSet("charge") and species.isSet("temperature"))) {
      continue; // Skip, go to next species
    }

    // Calculate diamagnetic drift velocity for this species
    auto q = get<BoutReal>(species["charge"]);
    if (fabs(q) < 1e-5) {
      continue;
    }
    auto T = GET_VALUE(Field3D, species["temperature"]);

    // Diamagnetic drift velocity
    Vector3D vD = (T / q) * Curlb_B;

    if (IS_SET(species["density"])) {
      auto N = GET_VALUE(Field3D, species["density"]);
      if (fci_flux_form) {
        subtract(species["density_source"],
                 Div_n_bxGrad_f_B_XPPM(2. * T * N / q, logB, bndry_flux));
      } else if (mesh->isFci()) {

        subtract(species["density_source"],
                 2 * bracket(logB, T * N / q, BRACKET_ARAKAWA) * bracket_factor);

      } else {
        // Divergence form: Div(n v_D)
        Field3D div_form = FV::Div_f_v(N, vD, bndry_flux);
        // Gradient form: Curlb_B dot Grad(N T / q)
        Field3D grad_form = Curlb_B * Grad(N * T / q);

        subtract(species["density_source"],
                 diamag_form * div_form + (1. - diamag_form) * grad_form);
      }
    }

    if (IS_SET(species["pressure"])) {
      auto P = get<Field3D>(species["pressure"]);
      if (fci_flux_form) {
        subtract(species["energy_source"],
                 (5.0 / 2.0) * Div_n_bxGrad_f_B_XPPM(2. * T * P / q, logB, bndry_flux));
      } else if (mesh->isFci()) {

        subtract(species["energy_source"], (5.0 / 2.0) * 2.0
                                               * bracket(logB, T * P / q, BRACKET_ARAKAWA)
                                               * bracket_factor);

      } else {
        Field3D div_form = FV::Div_f_v(P, vD, bndry_flux);
        Field3D grad_form = Curlb_B * Grad(P * T / q);
        subtract(species["energy_source"],
                 (5. / 2) * (diamag_form * div_form + (1. - diamag_form) * grad_form));
      }
    }

    if (IS_SET(species["momentum"])) {
      auto NV = get<Field3D>(species["momentum"]);
      if (fci_flux_form) {
        subtract(species["momentum_source"],
                 Div_n_bxGrad_f_B_XPPM(2. * T * NV / q, logB, bndry_flux));
      } else if (mesh->isFci()) {

        subtract(species["momentum_source"],
                 2 * bracket(logB, T * NV / q, BRACKET_ARAKAWA) * bracket_factor);

      } else {
        Field3D div_form = FV::Div_f_v(NV, vD, bndry_flux);
        Field3D grad_form = Curlb_B * Grad(NV * T / q);
        subtract(species["momentum_source"],
                 diamag_form * div_form + (1. - diamag_form) * grad_form);
      }
    }
  }
}
