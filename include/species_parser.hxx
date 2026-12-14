#pragma once
#ifndef SPECIES_PARSER_H
#define SPECIES_PARSER_H

#include <string>

#include "bout/bout_enum_class.hxx"

/// Enum used to categorise different species
BOUT_ENUM_CLASS(SpeciesType, electron, ion, molecular_ion, atom, molecule);

/// True for atomic or molecular ions of either charge sign.
inline bool isIonSpeciesType(SpeciesType type) {
  return type == SpeciesType::ion or type == SpeciesType::molecular_ion;
}

/// True for (neutral) atoms or molecules.
inline bool isNeutralSpeciesType(SpeciesType type) {
  return type == SpeciesType::atom or type == SpeciesType::molecule;
}

/**
 * @brief Class to parse species strings and extract charge information.
 *
 */
class SpeciesParser {

public:
  /// Canonical symbol for the electron species
  static constexpr char electron_lbl[] = "e";

  static SpeciesType get_type(const std::string& species_str);
  /// Test whether a name is a supported electron component label
  static bool is_electron_name(const std::string& species_str);
  /**
   * @brief Construct a new SpeciesParser object by extracting the base species and charge
   * from a species string.
   * @details Valid string requirements:
   * - Base species (atom, molecule, or electron) consists of 1 or 2 letters optionally
   * followed by an integer, and is stored in lower case. e.g. "he" or "h2"
   * - Any integer can *precede* the base species, but is discarded
   *     e.g. "2he" is parsed as "he"
   * - A "+" or a "-", optionally followed by an integer is interpreted as the charge.
   *     e.g. "he-1" (-1), "H" (0) or "ne+8" (+8)
   * - Electrons are a special case and can be specified as "e", "e-" or "ebeam"
   * - The legacy generic ion species "i" is assigned a charge +1
   *
   * @param species_str The species string to parse
   * @throws BoutException if the string cannot be parsed or contains invalid information
   */
  SpeciesParser(const std::string& species_str);

  int get_charge() const { return this->charge; }
  std::string get_base_species() const { return this->base_species; }
  std::string get_str() const { return this->species_str; }
  /// Retrieve the species string that was supplied to the parser
  std::string get_supplied_str() const { return this->supplied_species_str; }
  SpeciesType get_type() const;

  /**
   * @brief Get an appropriate long name for the base species (e.g. "hydrogen" for "h").
   *
   * @return std::string The long name of the species, or the base species name if no long
   * name is defined
   */
  std::string long_name() const;

  /**
   * @brief Construct a new object with the charge increased by 1.
   *
   * @return SpeciesParser Ionised species object
   */
  SpeciesParser ionised();

  std::string get_element() const { return this->element; }

  bool is_molecule() const { return this->_is_molecule; }

  bool is_neutral() const { return this->charge == 0; }

  /**
   * @brief Construct a new object with the charge reduced by 1.
   *
   * @return SpeciesParser Recombined species object
   */
  SpeciesParser recombined();

private:
  /// Almost-copy constructor that allows charge to be changed. Used by ionised() and recombined().
  SpeciesParser(const SpeciesParser& other, const int charge);

  /// Base species. Can be an atom, a molecule (made up of a single element), or an electron
  std::string base_species;

  /// Charge of the species
  int charge;

  /// Element symbol (e.g. "H" for hydrogen)
  std::string element;

  /// Flag indicating if the species is a molecule
  bool _is_molecule;

  /// Canonical/sanitised species string
  std::string species_str;

  /// Original species string supplied to the parser
  std::string supplied_species_str;
};

#endif // SPECIES_PARSER_H
