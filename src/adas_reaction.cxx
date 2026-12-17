///
/// Read and interpolate OpenADAS rate coefficients
///
/// Parts of this code are based on atomic++ by Thomas Body (2017)
///    https://github.com/TBody/atomicpp
///    Copyright (c) 2017 Tom Body
/// That was based on the TBody/atomic1D code,
///    https://github.com/TBody/atomicpp
/// which is in turn based on the cfe316/atomic code
///   https://github.com/cfe316/atomic
///   Copyright (c) 2016 David Wagner <wagdav@gmail.com>
///   Copyright (c) 2016 Jacob Schwartz <jschwart@pppl.gov>
///

#include "../include/adas_reaction.hxx"
#include "../include/hermes_utils.hxx"
#include "../include/integrate.hxx"

#include "../external/json.hxx"

#include <bout/constants.hxx>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iterator>

OpenADASRateCoefficient::OpenADASRateCoefficient(const std::string& filename,
                                                 std::size_t level,
                                                 bool extrapolate_below_tmin)
    : extrapolate_below_tmin(extrapolate_below_tmin) {

  // Read the rate file
  std::ifstream json_file(filename);

  if (!json_file.good()) {
    throw BoutException("Could not read ADAS file '{}'", filename);
  }

  nlohmann::json data;
  json_file >> data;

  // Get the log coefficients
  std::vector<std::vector<std::vector<double>>> extract_log_coeff = data["log_coeff"];
  std::vector<double> extract_log_temperature = data["log_temperature"];
  std::vector<double> extract_log_density = data["log_density"];

  log_coeff = extract_log_coeff[level];
  log_temperature = extract_log_temperature;
  log_density = extract_log_density;

  // Store the range of parameters
  Tmin = pow(10, log_temperature.front());
  Tmax = pow(10, log_temperature.back());

  nmin = pow(10, log_density.front());
  nmax = pow(10, log_density.back());

  // Effective activation energy [eV] for the optional Arrhenius continuation
  // below Tmin, fitted to the lowest two temperature points at the lowest
  // tabulated density:  ln(k1 / k0) = E_eff * (1 / T0 - 1 / T1)
  if (log_temperature.size() > 1) {
    const BoutReal T1 = pow(10, log_temperature[1]);
    E_eff = std::log(10.) * (log_coeff[1][0] - log_coeff[0][0]) / (1. / Tmin - 1. / T1);
  } else {
    E_eff = 0.0; // Degenerate table: no continuation, T is clamped
  }
}

bool adas_extrapolate_below_tmin(Options& options) {
  return options["reactions"]["extrapolate_below_tmin"]
      .doc("Continue ADAS ionisation and recombination rate and radiation "
           "coefficients below the table's Tmin with an Arrhenius form fitted "
           "to the lowest two temperature points, if the fitted activation "
           "energy is positive. Charge exchange coefficients are not continued. "
           "If false, T is clamped to Tmin.")
      .withDefault<bool>(false);
}

// ======== Helper functions to find indices/nodes in a coeff table =========
namespace {

auto get_high_index(const std::vector<BoutReal>& vec, BoutReal value) {
  ASSERT2(vec.size() > 1); // Need at least two elements

  // Iterator pointing to the first element greater than or equal to log10T
  auto high_it = lower_bound(vec.begin(), vec.end(), value);
  if (high_it == vec.end()) {
    --high_it; // Shift to the last element
  } else if (high_it == vec.begin()) {
    ++high_it; // Shift to the second element
  }
  const auto high_index = std::distance(vec.begin(), high_it);

  ASSERT2((high_index > 0) and (static_cast<std::size_t>(high_index) < vec.size()));
  return static_cast<std::size_t>(high_index);
}

/**
 * @brief Find the nearest index in a grid for a given value, choosing the lower
 * index if two grid points are equally close
 *
 * @param grid The grid of values to search
 * @param value The value to find the nearest index for
 * @return std::size_t The index of the nearest grid point
 */
std::size_t get_nearest_index(const std::vector<BoutReal>& grid, BoutReal value) {
  if (grid.size() == 1) {
    return 0;
  }
  const auto high = get_high_index(grid, value);
  const auto low = high - 1;
  return std::abs(grid[high] - value) < std::abs(grid[low] - value) ? high : low;
}

} // namespace

/**
 * @brief Return the table node (T,n,coeff) that is closest to the input values in log space.
 * If two grid points are equally close, return the lower index.
 *
 * @param T Electron temperature [eV]
 * @param n Electron density [m^-3]
 * @return OpenADASRateCoefficient::Node (T,n,coeff) at the nearest grid point
 */
OpenADASRateCoefficient::Node OpenADASRateCoefficient::nearest_node(BoutReal T,
                                                                    BoutReal n) const {
  const auto T_idx =
      get_nearest_index(log_temperature, std::log10(std::clamp(T, Tmin, Tmax)));
  const auto n_idx =
      get_nearest_index(log_density, std::log10(std::clamp(n, nmin, nmax)));
  return {std::pow(10., log_temperature[T_idx]), std::pow(10., log_density[n_idx]),
          std::pow(10., log_coeff[T_idx][n_idx])};
}

BoutReal OpenADASRateCoefficient::evaluate(BoutReal T, BoutReal n) {

  if (extrapolate_below_tmin and (E_eff > 0.0) and (T < Tmin)) {
    // Arrhenius continuation below the table edge, so that coefficients of
    // processes with a threshold (excitation, ionisation) go to zero for
    // T -> 0 instead of keeping their value at Tmin:
    //   k(T, n) = k(Tmin, n) * exp(-E_eff * (1 / T - 1 / Tmin))
    // with E_eff fitted in the constructor. The density is still clamped.
    if (T <= 0.0) {
      return 0.0; // Limit of the Arrhenius form for T -> 0+
    }
    return evaluate(Tmin, n) * std::exp(-E_eff * (1. / T - 1. / Tmin));
  }

  // Ensure that the inputs are in range
  BoutReal log10T = log10(std::clamp(T, Tmin, Tmax));
  BoutReal log10n = log10(std::clamp(n, nmin, nmax));

  // Get the upper index. Between 1 and size-1 inclusive
  const auto high_T_index = get_high_index(log_temperature, log10T);
  const auto high_n_index = get_high_index(log_density, log10n);

  // Construct the simple interpolation grid
  // Find weightings based on linear distance
  // w01 ------ w11    ne -> y
  //  | \     / |      |
  //  |  w(x,y) |    --/--Te -> x
  //  | /     \ |      |
  // w00 ------ w10

  // This is ok because high_T_index is >= 1
  const auto low_T_index = high_T_index - 1;

  BoutReal x = (log10T - log_temperature[low_T_index])
               / (log_temperature[high_T_index] - log_temperature[low_T_index]);

  const auto low_n_index = high_n_index - 1;

  BoutReal y = (log10n - log_density[low_n_index])
               / (log_density[high_n_index] - log_density[low_n_index]);

  BoutReal eval_log_coef = (log_coeff[low_T_index][low_n_index] * (1 - y)
                            + log_coeff[low_T_index][high_n_index] * y)
                               * (1 - x)
                           + (log_coeff[high_T_index][low_n_index] * (1 - y)
                              + log_coeff[high_T_index][high_n_index] * y)
                                 * x;
  return pow(10., eval_log_coef);
}

/**
 * @brief Return the (T,n,coeff) from the reaction's radiation table that are closest to the requested values.
 */
OpenADASRateCoefficient::Node OpenADAS::nearest_radiation_coef_node(BoutReal T,
                                                                    BoutReal n) const {
  return radiation_coef.nearest_node(T, n);
}

/**
 * @brief Getter for the signed energy transferred to the electrons per reaction [eV]
 */
BoutReal OpenADAS::get_electron_heating() const { return electron_heating; }

void OpenADAS::calculate_rates(GuardedOptions&& electron, GuardedOptions&& from_ion,
                               GuardedOptions&& to_ion) {

  Field3D Ne = GET_VALUE(Field3D, electron["density"]);
  Field3D Te = GET_VALUE(Field3D, electron["temperature"]);

  Field3D N1 = GET_VALUE(Field3D, from_ion["density"]);
  Field3D T1 = GET_VALUE(Field3D, from_ion["temperature"]);
  Field3D V1 = GET_VALUE(Field3D, from_ion["velocity"]);

  auto AA = get<BoutReal>(from_ion["AA"]);
  ASSERT1(AA == get<BoutReal>(to_ion["AA"]));

  const BoutReal from_charge =
      from_ion.isSet("charge") ? get<BoutReal>(from_ion["charge"]) : 0.0;
  const BoutReal to_charge =
      to_ion.isSet("charge") ? get<BoutReal>(to_ion["charge"]) : 0.0;

  Field3D reaction_rate = cellAverage(
      [&](BoutReal ne, BoutReal n1, BoutReal te) {
        // Note: densities can be (slightly) negative
        return floor(ne, 0.0) * floor(n1, 0.0)
               * rate_coef.evaluate(te * Tnorm, ne * Nnorm) * Nnorm / FreqNorm;
      },
      Ne.getRegion("RGN_NOBNDRY"))(Ne, N1, Te);

  // Particles
  subtract(from_ion["density_source"], reaction_rate);
  add(to_ion["density_source"], reaction_rate);

  if (from_charge != to_charge) {
    // To ensure quasineutrality, add electron density source
    add(electron["density_source"], (to_charge - from_charge) * reaction_rate);
  }

  // Momentum
  Field3D momentum_exchange = reaction_rate * AA * V1;

  subtract(from_ion["momentum_source"], momentum_exchange);
  add(to_ion["momentum_source"], momentum_exchange);

  // Ion energy
  Field3D energy_exchange = reaction_rate * (3. / 2) * T1;
  subtract(from_ion["energy_source"], energy_exchange);
  add(to_ion["energy_source"], energy_exchange);

  // Electron energy loss (radiation, ionisation potential)
  // Radiation coefficients (PLT, PRB) are in W m^3, so divide by qe to convert to eV
  Field3D energy_loss = cellAverage(
      [&](BoutReal ne, BoutReal n1, BoutReal te) {
        return floor(ne, 0.0) * floor(n1, 0.0)
               * radiation_coef.evaluate(te * Tnorm, ne * Nnorm) * Nnorm
               / (SI::qe * Tnorm * FreqNorm);
      },
      Ne.getRegion("RGN_NOBNDRY"))(Ne, N1, Te);

  // Loss is reduced by heating
  energy_loss -= (electron_heating / Tnorm) * reaction_rate;

  subtract(electron["energy_source"], energy_loss);
}

void OpenADASChargeExchange::calculate_rates(GuardedOptions&& electron,
                                             GuardedOptions&& from_A,
                                             GuardedOptions&& from_B,
                                             GuardedOptions&& to_A,
                                             GuardedOptions&& to_B) {

  // Check that the reaction conserves mass and charge
  ASSERT1(get<BoutReal>(from_A["AA"]) == get<BoutReal>(to_A["AA"]));
  ASSERT1(get<BoutReal>(from_B["AA"]) == get<BoutReal>(to_B["AA"]));
  // ASSERT1(get<BoutReal>(from_A["charge"]) + get<BoutReal>(from_B["charge"])
  //         == get<BoutReal>(to_A["charge"]) + get<BoutReal>(to_B["charge"]));

  // Note: Using electron temperature and density,
  // because ADAS website states that all rates are a function of Te
  const Field3D Te = GET_VALUE(Field3D, electron["temperature"]);
  const Field3D Ne = GET_VALUE(Field3D, electron["density"]);

  const Field3D Na = GET_VALUE(Field3D, from_A["density"]);
  const Field3D Nb = GET_VALUE(Field3D, from_B["density"]);

  const Field3D reaction_rate = cellAverage(
      [&](BoutReal na, BoutReal nb, BoutReal ne, BoutReal te) {
        return floor(na, 0.0) * floor(nb, 0.0)
               * rate_coef.evaluate(te * Tnorm, ne * Nnorm) * Nnorm / FreqNorm;
      },
      Ne.getRegion("RGN_NOBNDRY"))(Na, Nb, Ne, Te);

  // from_A -> to_A
  {
    // Particles
    subtract(from_A["density_source"], reaction_rate);
    add(to_A["density_source"], reaction_rate);

    // Momentum
    const Field3D momentum_exchange =
        reaction_rate * get<BoutReal>(from_A["AA"]) * get<Field3D>(from_A["velocity"]);

    subtract(from_A["momentum_source"], momentum_exchange);
    add(to_A["momentum_source"], momentum_exchange);

    // Energy
    const Field3D energy_exchange =
        reaction_rate * (3. / 2) * GET_VALUE(Field3D, from_A["temperature"]);
    subtract(from_A["energy_source"], energy_exchange);
    add(to_A["energy_source"], energy_exchange);
  }
  // from_B -> to_B
  {
    // Particles
    subtract(from_B["density_source"], reaction_rate);
    add(to_B["density_source"], reaction_rate);

    // Momentum
    const Field3D momentum_exchange = reaction_rate * get<BoutReal>(from_B["AA"])
                                      * GET_VALUE(Field3D, from_B["velocity"]);

    subtract(from_B["momentum_source"], momentum_exchange);
    add(to_B["momentum_source"], momentum_exchange);

    // Energy
    const Field3D energy_exchange =
        reaction_rate * (3. / 2) * GET_VALUE(Field3D, from_B["temperature"]);
    subtract(from_B["energy_source"], energy_exchange);
    add(to_B["energy_source"], energy_exchange);
  }
}
