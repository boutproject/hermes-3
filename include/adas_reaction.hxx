#pragma once
#ifndef ADAS_REACTION_H
#define ADAS_REACTION_H

#include "component.hxx"
#include "reaction.hxx"

#include <array>
#include <cstddef>
#include <iostream>
#include <string_view>
#include <vector>

/// Represent a 2D rate coefficient table (T,n)
/// Reads data from a file, then interpolates at required values.
struct OpenADASRateCoefficient {

  /// (T,n,coeff) triple associated with a single point in the coeff table.
  struct Node {
    BoutReal temperature; ///< Electron temperature [eV]
    BoutReal density;     ///< Electron density [m^-3]
    BoutReal coefficient; ///< Rate coefficient [m^3/s] or radiation coefficient [W m^3]
  };

  /// Read the file, extracting data for the given ionisation level
  /// @param filename   The file to read. Path relative to json_folder
  /// @param level      The first index in the log coefficient array
  ///                   (ionisation level)
  /// @param smooth_clamp_width  Width [decades of T and n] of the smooth
  ///                   transitions at the table edges, see smoothClamp().
  ///                   0 is a hard clamp to the table range.
  OpenADASRateCoefficient(const std::string& filename, std::size_t level,
                          BoutReal smooth_clamp_width = 0.0);

  std::vector<std::vector<BoutReal>> log_coeff;
  std::vector<BoutReal> log_temperature;
  std::vector<BoutReal> log_density;

  BoutReal Tmin, Tmax; ///< Range of T  [eV]
  BoutReal nmin, nmax; ///< Range of density [m^-3]

  /// Width [decades] of the smooth clamp of log10(T) and log10(n)
  /// to the table range. 0 is a hard clamp.
  BoutReal smooth_clamp_width;

  /// Inputs:
  /// @param  n  Electron density in m^-3
  /// @param  T  Electron temperature in eV
  ///
  /// @returns rate in units of m^3/s (rate coefficients) or W m^3 (radiation)
  BoutReal evaluate(BoutReal T, BoutReal n);

  /// Return the tabulated node nearest to the requested temperature and density
  Node nearest_node(BoutReal T, BoutReal n) const;
};

/// Read the option [reactions] adas_smooth_clamp_width: the width, in decades
/// of T and n, of the smooth transitions at the edges of the OpenADAS tables.
BoutReal adas_smooth_clamp_width(Options& options);

/// Read in and perform calculations with OpenADAS data
/// https://open.adas.ac.uk/
///
/// Uses the JSON files produced by:
///   https://github.com/TBody/OpenADAS_to_JSON
struct OpenADAS : public hermes::ReactionBase {
  ///
  /// Inputs
  /// ------
  /// @param units       Options tree containing normalisation constants
  /// @param rate_file   A JSON file containing reaction rate <σv> rates (e.g. SCD, ACD)
  /// @param radiation_file   A JSON file containing radiation loss rates (e.g. PLT, PRB)
  /// @param level       The lower ionisation state in the transition
  ///               e.g. 0 for neutral -> 1st ionisation
  ///               and 1st -> neutral recombination
  /// @param electron_heating   The heating of the electrons per reaction [eV]
  ///               This is the ionisation energy, positive for recombination
  ///               and negative for ionisation
  ///
  /// Notes
  ///  - The rate and radiation file names have `json_db_dir` prepended
  ///
  OpenADAS(std::string name, Options& options, const std::string& rate_file,
           const std::string& radiation_file, std::string from_ion, std::string to_ion,
           std::size_t level, BoutReal electron_heating)
      : hermes::ReactionBase(
            std::move(name),
            {readIfSet("species:{sp}:charge"), readOnly("species:{sp}:AA"),
             readOnly("species:{from_ion}:{val}"), readOnly("species:e:{e_val}"),
             readWrite("species:{sp}:{w_val}"), readWrite("species:e:{ew_val}")}),
        json_db_dir(get_json_db_dir(options)),
        rate_coef(json_db_dir / rate_file, level, adas_smooth_clamp_width(options)),
        radiation_coef(json_db_dir / radiation_file, level,
                       adas_smooth_clamp_width(options)),
        electron_heating(electron_heating) {
    // Get the units
    auto& units = options["units"];
    Tnorm = get<BoutReal>(units["eV"]);
    Nnorm = get<BoutReal>(units["inv_meters_cubed"]);
    FreqNorm = 1. / get<BoutReal>(units["seconds"]);
    substitutePermissions("val", {"density", "temperature", "velocity"});
    substitutePermissions("e_val", {"density", "temperature"});
    substitutePermissions("w_val",
                          {"density_source", "momentum_source", "energy_source"});
    // FIXME: electron density_source only written if from_ion charge != to_ion charge.
    substitutePermissions("ew_val",
                          {"density_source", "momentum_source", "energy_source"});
    substitutePermissions("sp", {from_ion, to_ion});
    substitutePermissions("from_ion", {from_ion});
  }

  /// Perform the calculation of rates, and transfer of particles/momentum/energy
  ///
  /// @param electron  The electron species e.g. state["species"]["e"]
  /// @param from_ion  The ion on the left of the reaction
  /// @param to_ion    The ion on the right of the reaction
  void calculate_rates(GuardedOptions&& electron, GuardedOptions&& from_ion,
                       GuardedOptions&& to_ion);

  ///
  OpenADASRateCoefficient::Node nearest_radiation_coef_node(BoutReal T, BoutReal n) const;

  ///
  BoutReal get_electron_heating() const;

private:
  std::filesystem::path json_db_dir;
  OpenADASRateCoefficient rate_coef;      ///< Reaction rate coefficient
  OpenADASRateCoefficient radiation_coef; ///< Energy loss (radiation) coefficient

  BoutReal electron_heating; ///< Heating per reaction [eV]

  BoutReal Tnorm, Nnorm, FreqNorm; ///< Normalisations
};

struct OpenADASChargeExchange : public hermes::ReactionBase {
  OpenADASChargeExchange(std::string name, Options& options, const std::string& rate_file,
                         std::string from_A, std::string from_B, std::string to_A,
                         std::string to_B, std::size_t level)
      : hermes::ReactionBase(std::move(name), {readIfSet("species:{sp}:charge"),
                                               readOnly("species:{sp}:AA"),
                                               readOnly("species:{from_ion}:{val}"),
                                               readOnly("species:e:{e_val}"),
                                               readWrite("species:{sp}:{w_val}")}),
        rate_coef(get_json_db_dir(options) / rate_file, level,
                  adas_smooth_clamp_width(options)) {

    // Get the units
    auto& units = options["units"];
    Tnorm = get<BoutReal>(units["eV"]);
    Nnorm = get<BoutReal>(units["inv_meters_cubed"]);
    FreqNorm = 1. / get<BoutReal>(units["seconds"]);
    substitutePermissions("val", {"density", "temperature", "velocity"});
    substitutePermissions("e_val", {"density", "temperature"});
    substitutePermissions("w_val",
                          {"density_source", "momentum_source", "energy_source"});
    substitutePermissions("sp", {from_A, from_B, to_A, to_B});
    substitutePermissions("from_ion", {from_A, from_B});
  }
  /// Perform charge exchange
  ///
  /// from_A + from_B -> to_A + to_B
  ///
  /// from_A and to_A must have the same atomic mass
  /// from_B and to_B must have the same atomic mass
  /// The charge of from_A + from_B must equal the charge of to_A + to_B
  void calculate_rates(GuardedOptions&& electron, GuardedOptions&& from_A,
                       GuardedOptions&& from_B, GuardedOptions&& to_A,
                       GuardedOptions&& to_B);

private:
  OpenADASRateCoefficient rate_coef; ///< Reaction rate coefficient
  BoutReal Tnorm, Nnorm, FreqNorm;   ///< Normalisations
};

/// Subclasses of OpenADAS clsses that implements the typeName method via CRTP.
template <typename T>
struct NamedOpenADAS : public OpenADAS {
  using OpenADAS::OpenADAS;

  std::string typeName() const final { return T::type; }
};

template <typename T>
struct NamedOpenADASChargeExchange : public OpenADASChargeExchange {
  using OpenADASChargeExchange::OpenADASChargeExchange;

  std::string typeName() const final { return T::type; }
};

template <std::size_t N>
constexpr std::string_view to_string_view(const char (&char_array)[N]) {
  return std::string_view(char_array, N);
}

template <template <int> typename species_name, int level>
struct izn_component_name {
  static constexpr std::string_view reactant =
      std::string_view(species_name<level>::value);
  static constexpr std::string_view product =
      std::string_view(species_name<level + 1>::value);
  static constexpr char other_reactants_arr[] = {' ', '+', ' ', 'e', ' ', '-', '>', ' '};
  static constexpr char other_products_arr[] = {' ', '+', ' ', '2', 'e'};
  static constexpr std::string_view other_reactants = to_string_view(other_reactants_arr);
  static constexpr std::string_view other_products = to_string_view(other_products_arr);
  static constexpr std::string_view value =
      join_v<reactant, other_reactants, product, other_products>;
};
template <template <int> typename species_name, int level>
constexpr auto izn_component_name_v = izn_component_name<species_name, level>::value;

template <template <int> typename species_name, int level>
struct rec_component_name {
  static constexpr std::string_view reactant =
      std::string_view(species_name<level + 1>::value);
  static constexpr std::string_view product =
      std::string_view(species_name<level>::value);
  static constexpr char other_reactants_arr[] = {' ', '+', ' ', 'e', ' ', '-', '>', ' '};
  static constexpr std::string_view other_reactants = to_string_view(other_reactants_arr);
  static constexpr std::string_view value = join_v<reactant, other_reactants, product>;
};
template <template <int> typename species_name, int level>
constexpr auto rec_component_name_v = rec_component_name<species_name, level>::value;

template <template <int> typename species_name, int level, char isotope>
struct cx_component_name {
  static constexpr std::string_view reactant =
      std::string_view(species_name<level + 1>::value);
  static constexpr std::string_view product =
      std::string_view(species_name<level>::value);
  static constexpr char other_reactants_arr[] = {' ', '+', ' ', isotope,
                                                 ' ', '-', '>', ' '};
  static constexpr char other_products_arr[] = {' ', '+', ' ', isotope, '+'};
  static constexpr std::string_view other_reactants = to_string_view(other_reactants_arr);
  static constexpr std::string_view other_products = to_string_view(other_products_arr);
  static constexpr std::string_view value =
      join_v<reactant, other_reactants, product, other_products>;
};
template <template <int> typename species_name, int level, char isotope>
constexpr auto cx_component_name_v =
    cx_component_name<species_name, level, isotope>::value;

#endif // ADAS_REACTION_H
