#include "species_parser.hxx"

#include <regex>

#include "bout/utils.hxx"
namespace {
const std::map<std::string, std::string> long_names = {
    {"e", "electron"}, {"h", "hydrogen"}, {"d", "deuterium"},
    {"t", "tritium"},  {"he", "helium"},
};

std::string construct_species_str(std::string base_species, int charge) {
  if (base_species == "e") {
    // Special case for electrons
    if (charge != -1) {
      throw BoutException(
          fmt::format("Unexpected charge for electron species! ({})", charge));
    }
    return "e";
  }

  std::string charge_str("");
  switch (charge) {
  case 0:
    charge_str = "";
    break;
  case 1:
    charge_str = "+";
    break;
  case -1:
    charge_str = "-";
    break;
  default:
    if (charge > 0) {
      charge_str = "+" + std::to_string(charge);
    } else if (charge < 0) {
      charge_str = "-" + std::to_string(-charge);
    }
  }
  return base_species + charge_str;
}

/// Identify special-case strings that should be interpreted as electrons
bool is_electron_str(const std::string& species_str) {
  return species_str == "e" or species_str == "ebeam";
}

} // namespace

SpeciesType SpeciesParser::get_type(const std::string& species_str) {
  return SpeciesParser(species_str).get_type();
}

/**
 * @brief Map the parsed species to a SpeciesType.
 *
 * @details Recognise electrons by their element. For other species, use the
 * parsed charge and molecular status to determine type
 *
 * @return SpeciesType
 */
SpeciesType SpeciesParser::get_type() const {
  // Electrons are assigned an 'element' of 'e'
  if (get_element() == "e") {
    return SpeciesType::electron;
  }

  // Molecules and molecular ions
  if (is_molecule()) {
    if (get_charge() == 0) {
      return SpeciesType::molecule;
    }
    return SpeciesType::molecular_ion;
  }
  // Monatomic neutral species => atom
  if (get_charge() == 0) {
    return SpeciesType::atom;
  }
  // Monatomic species with non-zero charge => ion
  return SpeciesType::ion;
}

///
SpeciesParser::SpeciesParser(const std::string& species_str)
    : supplied_species_str(species_str) {

  // Bypass the normal parsing for special-case electron strings
  if (is_electron_str(species_str)) {
    this->base_species = "e";
    this->charge = -1;
    this->element = "e";
    this->_is_molecule = false;
    this->species_str = species_str;
    return;
  }

  /*
  Capture the base species in group 1, with its element and optional molecule count in
  groups 2 and 3. Groups 4 and 5 capture the charge sign and magnitude. Any leading number
  is discarded in a non-capturing group.
  */
  static const std::regex pattern(
      "(?:[1-9][0-9]*)?(([a-zA-Z]{1,2})([1-9][0-9]*)?)([+-]?)([1-9][0-9]*)?");
  std::smatch all_components;
  if (!std::regex_match(species_str, all_components, pattern)) {
    throw BoutException(fmt::format(
        "Unable to extract species properties from string '{}'", species_str));
  }

  // Store base species (atom or molecule) in lower case
  this->base_species = all_components[1];
  std::transform(this->base_species.begin(), this->base_species.end(),
                 this->base_species.begin(), ::tolower);
  // Store element, also in lower case
  this->element = this->base_species.substr(
      0, static_cast<std::string::size_type>(all_components[2].length()));
  this->_is_molecule = all_components[3].matched;

  // Store charge
  int sign = all_components[4] == "+" ? 1 : all_components[4] == "-" ? -1 : 0;
  int num = (all_components[5].length() == 0) ? 1 : stringToInt(all_components[5]);
  this->charge = sign * num;

  // The stored species string is a sanitized version of the input;
  // Any leading number is discarded and the string is always lower case
  this->species_str = construct_species_str(this->base_species, this->charge);

  // Give the legacy generic ion species a charge of +1
  if (this->species_str == "i") {
    this->charge = 1;
  }
}

///
SpeciesParser::SpeciesParser(const SpeciesParser& other, const int charge)
    : base_species(other.base_species), charge(charge), element(other.element),
      _is_molecule(other._is_molecule),
      species_str(construct_species_str(other.base_species, charge)),
      supplied_species_str(species_str) {}

///
std::string SpeciesParser::long_name() const {
  auto it = long_names.find(this->base_species);
  if (it != long_names.end()) {
    return it->second;
  } else {
    return this->base_species;
  }
}

///
SpeciesParser SpeciesParser::ionised() {
  if (this->element == "e") {
    throw BoutException("Cannot change electron charge!");
  }
  return SpeciesParser(*this, this->charge + 1);
}

///
SpeciesParser SpeciesParser::recombined() {
  if (this->element == "e") {
    throw BoutException("Cannot change electron charge!");
  }
  return SpeciesParser(*this, this->charge - 1);
}
