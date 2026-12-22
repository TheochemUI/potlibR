// Frames of con and convel files, read with the readcon-core library
// (https://github.com/lode-org/readcon-core).

#include <cpp11.hpp>

#include <array>
#include <optional>
#include <string>
#include <vector>

#include <readcon-core.hpp>

namespace {

using cpp11::literals::operator""_nm;

// The x, y and z columns of one vector for each atom.
using Columns = std::array<std::vector<double>, 3>;

void append(Columns &columns, const std::optional<std::array<double, 3>> &row) {
  for (size_t axis = 0; axis < columns.size(); ++axis) {
    columns[axis].push_back(row ? (*row)[axis] : NA_REAL);
  }
}

cpp11::writable::list atom_data(const readcon::ConFrame &frame) {
  std::vector<std::string> symbol;
  std::vector<int> number;
  std::vector<bool> is_fixed;
  std::vector<bool> fixed_x;
  std::vector<bool> fixed_y;
  std::vector<bool> fixed_z;
  std::vector<double> id;
  std::vector<double> mass;
  std::vector<double> energy;
  Columns position;
  Columns velocity;
  Columns force;
  for (const readcon::Atom &atom : frame.atoms()) {
    symbol.push_back(readcon::z_to_symbol(atom.atomic_number));
    number.push_back(static_cast<int>(atom.atomic_number));
    is_fixed.push_back(atom.fixed_x || atom.fixed_y || atom.fixed_z);
    fixed_x.push_back(atom.fixed_x);
    fixed_y.push_back(atom.fixed_y);
    fixed_z.push_back(atom.fixed_z);
    id.push_back(static_cast<double>(atom.atom_id));
    mass.push_back(atom.mass);
    energy.push_back(atom.energy_value().value_or(NA_REAL));
    append(position, {{atom.x, atom.y, atom.z}});
    append(velocity, atom.velocity());
    append(force, atom.force());
  }

  cpp11::writable::list columns{
      "symbol"_nm = symbol,   "atmNum"_nm = number,   "x"_nm = position[0],
      "y"_nm = position[1],   "z"_nm = position[2],   "is_fixed"_nm = is_fixed,
      "fixed_x"_nm = fixed_x, "fixed_y"_nm = fixed_y, "fixed_z"_nm = fixed_z,
      "atom_id"_nm = id,      "mass"_nm = mass,
  };
  if (frame.has_velocities()) {
    columns.push_back("vx"_nm = velocity[0]);
    columns.push_back("vy"_nm = velocity[1]);
    columns.push_back("vz"_nm = velocity[2]);
  }
  if (frame.has_forces()) {
    columns.push_back("fx"_nm = force[0]);
    columns.push_back("fy"_nm = force[1]);
    columns.push_back("fz"_nm = force[2]);
  }
  if (frame.has_energies()) {
    columns.push_back("energy"_nm = energy);
  }
  return columns;
}

template <class T, size_t N>
std::vector<T> as_vector(const std::array<T, N> &values) {
  return {values.begin(), values.end()};
}

cpp11::writable::list as_list(const readcon::ConFrame &frame) {
  return {"prebox_header"_nm = as_vector(frame.prebox_header()),
          "boxl"_nm = as_vector(frame.cell()),
          "angles"_nm = as_vector(frame.angles()),
          "postbox_header"_nm = as_vector(frame.postbox_header()),
          "metadata"_nm = frame.metadata_json(),
          "energy"_nm = frame.energy_opt().value_or(NA_REAL),
          "atom_data"_nm = atom_data(frame)};
}

} // namespace

// The first frame has index 0.
[[cpp11::register]] cpp11::writable::list read_con_(std::string path,
                                                    int index) {
  return as_list(
      readcon::read_nth_frame(path, static_cast<std::size_t>(index)));
}

[[cpp11::register]] cpp11::writable::list read_con_frames_(std::string path) {
  cpp11::writable::list frames;
  for (const readcon::ConFrame &frame : readcon::read_all_frames(path)) {
    frames.push_back(as_list(frame));
  }
  return frames;
}
