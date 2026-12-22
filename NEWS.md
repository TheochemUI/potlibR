# potlibR (development version)

* `energy_forces()` evaluates fourteen potentials of the
  [rgpot](https://github.com/OmniPotentRPC/rgpot) library, with a choice of
  units for the coordinates and the results. It also gives the stress when the
  potential does. `available_potentials()` and `potential_parameters()` list
  the potentials and their parameters.

* `read_con()` and `read_con_frames()` read con and convel files with the
  [readcon-core](https://github.com/lode-org/readcon-core) library. The frames
  can be passed to `energy_forces()`, which converts their unit of length.

* `cuh2pot_list()` has the new argument `box`. It can now set single components
  of the forces to zero, and it accepts atomic numbers that are integers.

* The package now uses installed rgpot, linkcell and readcon-core libraries. It
  could not be installed before: its `configure` script put its own builds of
  potlib, as rgpot was called, and readCon where the linker did not look, and
  the registration of its C++ functions was missing. The readme says how to
  install the libraries.

# potlibR 1.0

* `cuh2pot_list()` gives the energy and the forces of copper with hydrogen from
  an embedded atom potential.
