// Energies, forces and stresses of the potentials in the rgpot library
// (https://github.com/OmniPotentRPC/rgpot).

#include <cpp11.hpp>

#include <algorithm>
#include <cstdlib>
#include <functional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <readcon-core.hpp>
#include <rgpot/EMT/EMTPot.hpp>
#include <rgpot/LennardJones/LJClusterPot.hpp>
#include <rgpot/LennardJones/LJPot.hpp>
#include <rgpot/Morse/MorsePot.hpp>
#include <rgpot/PotHelpers.hpp>
#include <rgpot/SuttonChen/SuttonChenPot.hpp>
#include <rgpot/ZBL/ZBLPot.hpp>
#include <rgpot/fortran/FortranPots.hpp>
#include <rgpot/nlist/Linkcell.hpp>
#include <rgpot/units.hpp>

namespace {

using cpp11::literals::operator""_nm;

// A member of one of rgpot's configuration structures.
template <class Config> struct Field {
  std::string name;
  std::variant<double Config::*, int Config::*, bool Config::*> member;
  std::string unit;
  std::string meaning;
};

// The configuration of a potential without parameters.
struct Fixed {};

// A potential as R sees it. A list of values names every parameter.
struct Entry {
  std::string name;
  std::string description;
  std::vector<int> elements; // atomic numbers, none for any element
  std::vector<std::string> units;
  std::vector<std::string> meanings;
  std::function<cpp11::list()> defaults;
  std::function<rgpot::PotCaps(const cpp11::list &)> caps;
  std::function<void(const cpp11::list &, const rgpot::ForceInput &,
                     rgpot::ForceOut *)>
      evaluate;
};

template <class Config>
cpp11::list as_list(const Config &config,
                    const std::vector<Field<Config>> &fields) {
  cpp11::writable::list values;
  for (const auto &field : fields) {
    cpp11::named_arg name(field.name.c_str());
    std::visit([&](auto member) { values.push_back(name = config.*member); },
               field.member);
  }
  return values;
}

template <class Config>
Config from_list(Config config, const std::vector<Field<Config>> &fields,
                 const cpp11::list &values) {
  for (const auto &field : fields) {
    const cpp11::sexp value(values[field.name.c_str()]);
    std::visit(
        [&](auto member) {
          using T = std::remove_reference_t<decltype(config.*member)>;
          config.*member = cpp11::as_cpp<T>(value);
        },
        field.member);
  }
  return config;
}

// Some of the potentials can be neither copied nor moved.
template <class Pot, class Config> Pot make(const Config &config) {
  if constexpr (std::is_same_v<Config, Fixed>) {
    return Pot();
  } else {
    return Pot(config);
  }
}

template <class Pot, class Config>
Entry entry(std::string name, std::string description,
            std::vector<int> elements, const Config &defaults,
            const std::vector<Field<Config>> &fields) {
  std::vector<std::string> units;
  std::vector<std::string> meanings;
  for (const auto &field : fields) {
    units.push_back(field.unit);
    meanings.push_back(field.meaning);
  }
  return {std::move(name),
          std::move(description),
          std::move(elements),
          std::move(units),
          std::move(meanings),
          [=] { return as_list(defaults, fields); },
          [=](const cpp11::list &values) {
            return make<Pot>(from_list(defaults, fields, values)).caps();
          },
          [=](const cpp11::list &values, const rgpot::ForceInput &in,
              rgpot::ForceOut *out) {
            const Pot pot = make<Pot>(from_list(defaults, fields, values));
            rgpot::guardForceCall(in, out, rgpot::kernelNeedsCell(pot));
            pot.forceImpl(in, out);
          }};
}

template <class Pot>
Entry entry(std::string name, std::string description,
            std::vector<int> elements) {
  return entry<Pot, Fixed>(std::move(name), std::move(description),
                           std::move(elements), {}, {});
}

template <class Config> std::vector<Field<Config>> lennard_jones_fields() {
  return {
      {"u0", &Config::u0, "eV", "well depth"},
      {"psi", &Config::psi, "angstrom",
       "distance at which the pair energy without a cutoff is zero"},
      {"cutoff", &Config::cutoff, "angstrom", "truncation distance"},
      {"switch_width", &Config::switch_width, "angstrom",
       "switching range below the cutoff; 0 shifts the pair energy instead"},
  };
}

// Since version 3.9, rgpot gives the stress only when it is requested.
template <class Input> void request_stress(Input &in) {
  if constexpr (requires { in.compute_stress; }) {
    in.compute_stress = true;
  }
}

const std::vector<Entry> &potentials() {
  using namespace rgpot;
  using namespace rgpot::fortranpots;
  static const std::vector<Entry> table{
      entry<LJPot>("LJ", "Lennard-Jones 12-6 in a periodic cell", {},
                   LJConfig{}, lennard_jones_fields<LJConfig>()),
      entry<LJClusterPot>("LJCluster", "Lennard-Jones 12-6 without images", {},
                          LJClusterConfig{},
                          lennard_jones_fields<LJClusterConfig>()),
      entry<MorsePot, MorseConfig>(
          "Morse", "Morse pair potential, by default for platinum", {}, {},
          {
              {"De", &MorseConfig::De, "eV", "well depth"},
              {"a", &MorseConfig::a, "1/angstrom", "inverse width of the well"},
              {"re", &MorseConfig::re, "angstrom",
               "distance at the minimum of the pair energy"},
              {"cutoff", &MorseConfig::cutoff, "angstrom",
               "truncation distance"},
              {"switch_width", &MorseConfig::switch_width, "angstrom",
               "switching range below the cutoff; 0 shifts the pair energy "
               "instead"},
          }),
      entry<EMTPot, EMTConfig>(
          "EMT", "Effective medium theory for metals",
          {1, 12, 13, 28, 29, 46, 47, 78, 79}, {},
          {
              {"rasmussen", &EMTConfig::rasmussen, "",
               "use the Rasmussen parameters, which cover Al, Cu, Ag and Au"},
          }),
      entry<ZBLPot, ZBLConfig>(
          "ZBL", "Screened nuclear repulsion of Ziegler, Biersack and Littmark",
          {}, {},
          {
              {"cut_inner", &ZBLConfig::cut_inner, "angstrom",
               "distance from which the pair energy is switched off"},
              {"cut_global", &ZBLConfig::cut_global, "angstrom",
               "truncation distance"},
          }),
      entry<SuttonChenPot, SuttonChenConfig>(
          "SuttonChen",
          "Sutton-Chen metals, by default Pt and Au in reduced units", {},
          {.stress = true},
          {
              {"epsilon", &SuttonChenConfig::epsilon, "eV", "energy scale"},
              {"c", &SuttonChenConfig::c, "", "weight of the density term"},
              {"a", &SuttonChenConfig::a, "angstrom", "length scale"},
              {"n", &SuttonChenConfig::n, "", "exponent of the pair repulsion"},
              {"m", &SuttonChenConfig::m, "", "exponent of the density"},
              {"cutoff", &SuttonChenConfig::cutoff, "angstrom",
               "truncation distance; 0 keeps every pair"},
              {"periodic", &SuttonChenConfig::periodic, "",
               "use the images in the cell"},
          }),
      entry<CuH2Pot>("CuH2", "Embedded atom method for copper and hydrogen",
                     {1, 29}),
      entry<SWPot>("SWSi", "Stillinger-Weber silicon", {14}),
      entry<TersoffPot>("TersoffSi", "Tersoff silicon and silicon carbide",
                        {6, 14}),
      entry<EDIPPot>("EDIP",
                     "Environment-dependent interatomic potential for silicon",
                     {14}),
      entry<LenoskyPot>("LenoskySi",
                        "Modified embedded atom method for silicon of Lenosky",
                        {14}),
      entry<EAMAlPot>("EAMAl", "Embedded atom method for aluminium", {13}),
      entry<FeHePot>("FeHe", "Embedded atom method for iron with helium",
                     {2, 26}),
      entry<WaterHPot>(
          "WaterH",
          "One hydrogen atom, listed last, with water molecules; no energy "
          "between the water molecules",
          {1, 8}),
  };
  return table;
}

const Entry &find(const std::string &name) {
  for (const auto &candidate : potentials()) {
    if (candidate.name == name) {
      return candidate;
    }
  }
  throw std::invalid_argument("unknown potential '" + name + "'");
}

std::string element_symbols(const Entry &potential) {
  std::string symbols;
  for (const int number : potential.elements) {
    symbols += (symbols.empty() ? "" : ", ") + readcon::z_to_symbol(number);
  }
  return symbols.empty() ? "any" : symbols;
}

// Several kernels for a single element do not look at the atomic numbers.
void check_elements(const Entry &potential, const cpp11::integers &numbers) {
  const std::vector<int> &covered = potential.elements;
  const auto outside =
      std::find_if(numbers.begin(), numbers.end(), [&](int number) {
        return std::find(covered.begin(), covered.end(), number) ==
               covered.end();
      });
  if (!covered.empty() && outside != numbers.end()) {
    throw std::invalid_argument(
        "the '" + potential.name + "' potential covers " +
        element_symbols(potential) + ", and atom " +
        std::to_string(outside - numbers.begin() + 1) +
        " has the atomic number " + std::to_string(*outside));
  }
}

} // namespace

// Tells rgpot where the linkcell library is. The environment variable that
// rgpot reads for the same purpose comes first.
[[cpp11::init]] void set_linkcell_library(DllInfo *dll) {
  const char *chosen = std::getenv(rgpot::nlist::kLinkcellLibraryEnv);
  if ((chosen == nullptr || *chosen == '\0') &&
      !rgpot::nlist::linkcellLoaded()) {
    rgpot::nlist::setLinkcellLibrary(LINKCELL_LIBRARY);
  }
}

[[cpp11::register]] cpp11::writable::list available_potentials_() {
  std::vector<std::string> names;
  std::vector<std::string> descriptions;
  std::vector<std::string> elements;
  std::vector<bool> periodic;
  std::vector<bool> stress;
  for (const auto &potential : potentials()) {
    const rgpot::PotCaps caps = potential.caps(potential.defaults());
    names.push_back(potential.name);
    descriptions.push_back(potential.description);
    elements.push_back(element_symbols(potential));
    periodic.push_back(caps.periodic);
    stress.push_back(caps.stress);
  }
  return {"name"_nm = names, "description"_nm = descriptions,
          "elements"_nm = elements, "periodic"_nm = periodic,
          "stress"_nm = stress};
}

[[cpp11::register]] cpp11::writable::list
potential_parameters_(std::string potential) {
  const Entry &found = find(potential);
  return {"default"_nm = found.defaults(), "unit"_nm = found.units,
          "meaning"_nm = found.meanings};
}

[[cpp11::register]] bool potential_is_periodic_(std::string potential,
                                                cpp11::list values) {
  return find(potential).caps(values).periodic;
}

// Positions and cell are in angstrom, one row after the other, and the results
// are in eV and angstrom in the same order.
[[cpp11::register]] cpp11::writable::list
energy_forces_(std::string potential, cpp11::list values,
               cpp11::doubles positions, cpp11::integers numbers,
               cpp11::sexp cell) {
  const Entry &found = find(potential);
  check_elements(found, numbers);
  std::vector<double> forces(positions.size());
  rgpot::ForceInput in{
      .nAtoms = static_cast<size_t>(numbers.size()),
      .pos = REAL(positions.data()),
      .atmnrs = INTEGER(numbers.data()),
      .box = Rf_isNull(cell) ? nullptr : REAL(cell),
  };
  request_stress(in);
  rgpot::ForceOut out{.F = forces.data()};
  found.evaluate(values, in, &out);
  cpp11::writable::list result{"energy"_nm = out.energy, "forces"_nm = forces,
                               "stress"_nm = R_NilValue};
  if (out.has_stress != 0) {
    result["stress"] = cpp11::writable::doubles(out.stress, out.stress + 9);
  }
  return result;
}

[[cpp11::register]] double unit_factor_(std::string quantity, std::string from,
                                        std::string to) {
  rgpot::units::validate_unit(quantity, from);
  rgpot::units::validate_unit(quantity, to);
  return rgpot::units::unit_conversion_factor(from, to);
}
