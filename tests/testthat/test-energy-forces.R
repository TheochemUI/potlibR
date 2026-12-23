cube <- c(20, 20, 20)

# The energy and the largest force on an atom.
summarized <- function(result) {
  c(result$energy, max(sqrt(rowSums(result$forces^2))))
}

test_that("energies and forces are those of the C++ tests", {
  # These references have six decimals.
  for (case in list(
    list("SWSi", silicon, c(-16.204955, 0.005232)),
    list("EDIP", silicon, c(-18.838135, 0.730971)),
    list("LenoskySi", silicon, c(-17.284558, 0.456933)),
    list("EAMAl", aluminium, c(-5.217864, 0.968647)),
    list("EMT", copper, c(5.129167, 1.914263))
  )) {
    result <- energy_forces(case[[1]], case[[2]], cube)
    expect_within(summarized(result), case[[3]], 5e-7)
  }

  result <- energy_forces("TersoffSi", silicon_carbon, cube)
  expect_within(result$energy, -6.437125564429529, 1e-12)

  result <- energy_forces("CuH2", copper_hydrogen, copper_hydrogen_cell)
  expect_within(result$energy, -2.7114096242662238, 1e-12)
  expect_within(result$forces, rbind(
    c(1.4919411183978113, -3.9273058476626193E-004, 1.8260603127768336E-004),
    c(-1.4919411183978113, 3.9273058476626193E-004, -1.8260603127768336E-004),
    c(-4.9118653085630006, -1.3944215503304855E-005, 4.7990036210569753E-006),
    c(4.9118653085630006, 1.3944215503304855E-005, -4.7990036210569753E-006)
  ), 1e-12)

  # A hydrogen atom below a water molecule at four distances.
  result <- vapply(c(2, 2.5, 3, 4), function(distance) {
    result <- energy_forces("WaterH", water(distance), c(30, 30, 30))
    c(result$energy, result$forces[4, "z"])
  }, numeric(2))
  expect_within(
    result[1, ], c(0.16942952, 0.02660980, -0.00325681, -0.00407819), 5e-9
  )
  expect_within(
    result[2, ], c(-0.511424, -0.126691, -0.018707, 0.003843), 5e-7
  )
})

test_that("energies and forces are those of the kernels in eOn", {
  # From client/potentials/Tersoff and client/potentials/FeHe in eOn 2.17.10,
  # compiled with constants in double precision. As they stand, in single
  # precision, the constants change the energies by 2e-5 and 3e-5 eV. The sums
  # have some hundred terms below 1000 eV, which leaves rounding errors below
  # 1e-10 eV.
  result <- energy_forces("TersoffSi", silicon, cube)
  expect_within(
    summarized(result), c(-17.44028209423970, 1.082719006884), 1e-10
  )
  result <- energy_forces("FeHe", iron, cube)
  expect_within(
    summarized(result), c(-43.95974795295057, 1.245090378094), 1e-10
  )
})

test_that("energies and forces of clusters are those of the C++ tests", {
  # The deviations are relative, because the terms are large.
  open <- energy_forces("LJCluster", cluster)
  expect_within(
    summarized(open) / c(-39.9653513626179, 0.00470419517301762), 1, 1e-9
  )
  periodic <- energy_forces("LJ", cluster, cluster_cell)
  expect_within(periodic$energy, open$energy, 1e-12)
  expect_within(periodic$forces, open$forces, 1e-12)

  result <- energy_forces("Morse", cluster, cluster_cell)
  expect_within(
    summarized(result) / c(7483.1166203812, 2480.28362300107), 1, 1e-9
  )
  first <- c(-2056.95286055812, 333.678513150438, 1022.83140169994)
  expect_within(result$forces[1, ] / first, 1, 1e-9)

  # The energy of 38 platinum atoms that Doye and Wales give has four decimals.
  platinum <- as.matrix(read.table(test_path("pt38.txt"), skip = 1))
  result <- energy_forces("SuttonChen", atoms_at(t(platinum), 78))
  expect_within(result$energy, -10117.2454, 5e-5)
})

test_that("energies, forces and stresses are those of LAMMPS", {
  # 108 platinum atoms in a sheared periodic cell. The tolerances are those of
  # the same comparison in the C++ tests.
  lines <- strsplit(readLines(test_path("pt-sheared.txt")), " ")
  header <- lapply(lines[2:6], function(line) as.numeric(line[-1]))
  names(header) <- vapply(lines[2:6], `[`, "", 1)
  rows <- t(vapply(lines[-(1:6)], as.numeric, numeric(6)))
  expect_identical(nrow(rows), 108L)

  result <- energy_forces(
    "SuttonChen", atoms_at(t(rows[, 1:3]), 78),
    cell = matrix(header$box, ncol = 3, byrow = TRUE),
    parameters = list(
      epsilon = 1.98330e-2, a = 3.92, cutoff = header$cutoff, periodic = TRUE
    )
  )
  expect_within(result$energy, header$energy, 1e-9)
  expect_within(result$forces, rows[, 4:6], 1e-8)
  # LAMMPS lists xx, yy, zz, yz, xz and xy.
  order <- rbind(c(1, 1), c(2, 2), c(3, 3), c(2, 3), c(1, 3), c(1, 2))
  expect_within(result$stress[order], header$stress, 1e-11)
  expect_identical(result$stress, t(result$stress))

  # Silicon next to gold. LAMMPS prints eight and five decimals.
  pair <- c(9.40, 9.35, 9.30, 10.60, 10.65, 10.70)
  result <- energy_forces("ZBL", atoms_at(pair, c(14, 79)))
  expect_within(result$energy, 0.38537731, 1e-8)
  expect_within(
    result$forces, rbind(-1, 1) %*% c(2.37926, 2.57753, 2.77580), 1e-5
  )
})

test_that("every parameter reaches its potential", {
  # The energies of two atoms in closed form.
  dimer <- function(distance, numbers = 18) {
    atoms_at(c(0, 0, 0, distance, 0, 0), numbers)
  }
  pair_energy <- function(potential, distance, parameters, ...) {
    energy_forces(
      potential, dimer(distance, ...), c(60, 60, 60), parameters
    )$energy
  }

  lennard_jones <- function(r) 4 * 0.0104 * ((3.4 / r)^12 - (3.4 / r)^6)
  morse <- function(r) 0.4 * (exp(-2.6 * (r - 3)) - 2 * exp(-1.3 * (r - 3)))
  for (case in list(
    list("LJ", lennard_jones, list(u0 = 0.0104, psi = 3.4)),
    list("LJCluster", lennard_jones, list(u0 = 0.0104, psi = 3.4)),
    list("Morse", morse, list(De = 0.4, a = 1.3, re = 3))
  )) {
    energy <- case[[2]]
    shifted <- c(case[[3]], cutoff = 8)
    expect_within(
      pair_energy(case[[1]], 3.7, shifted), energy(3.7) - energy(8), 1e-15
    )
    expect_identical(pair_energy(case[[1]], 8.1, shifted), 0)
    switched <- c(shifted, switch_width = 2)
    expect_within(pair_energy(case[[1]], 3.7, switched), energy(3.7), 1e-15)
    expect_within(pair_energy(case[[1]], 8 - 1e-6, switched), 0, 1e-15)
  }

  # With a cutoff of 9, the second atom only sees the first one at 2.8 through
  # the periodic boundary.
  sutton_chen <- function(r) 0.5 * (2.5 / r)^9 - 2 * 0.5 * 20 * (2.5 / r)^3
  parameters <- list(epsilon = 0.5, c = 20, a = 2.5, n = 9, m = 6, cutoff = 9)
  expect_within(
    pair_energy("SuttonChen", 2.8, parameters), sutton_chen(2.8), 1e-14
  )
  expect_identical(pair_energy("SuttonChen", 57.2, parameters), 0)
  parameters$periodic <- TRUE
  expect_within(
    pair_energy("SuttonChen", 57.2, parameters), sutton_chen(2.8), 1e-13
  )

  # Up to cut_inner, the energy is that of Ziegler, Biersack and Littmark plus a
  # constant that makes the switch smooth.
  screened <- function(r) {
    x <- r * 2 * 18^0.23 / 0.46850
    screening <- 0.18175 * exp(-3.19980 * x) + 0.50986 * exp(-0.94229 * x) +
      0.28022 * exp(-0.40290 * x) + 0.02817 * exp(-0.20162 * x)
    14.399645 * 18^2 / r * screening
  }
  parameters <- list(cut_inner = 3, cut_global = 4)
  expect_within(
    pair_energy("ZBL", 1.2, parameters) - pair_energy("ZBL", 2.9, parameters),
    screened(1.2) - screened(2.9), 1e-13
  )
  expect_gt(pair_energy("ZBL", 3.9, parameters), 0)
  expect_identical(pair_energy("ZBL", 4.1, parameters), 0)

  # The second set of parameters has different values for copper and none for
  # nickel.
  expect_gt(abs(
    energy_forces("EMT", copper, cube, list(rasmussen = TRUE))$energy -
      energy_forces("EMT", copper, cube)$energy
  ), 0.1)
  nickel <- transform(copper, atmNum = 28)
  expect_no_error(energy_forces("EMT", nickel, cube))
  expect_error(
    energy_forces("EMT", nickel, cube, list(rasmussen = TRUE)), "^EMTPot: "
  )
})

test_that("forces are derivatives of the energy", {
  platinum <- atoms_at(
    t(as.matrix(read.table(test_path("pt38.txt"), skip = 1))), 78
  )
  helium <- rbind(iron, atoms_at(c(9.3, 8.6, 10.1), 2))
  for (case in list(
    list("LJ", displaced(cluster), cluster_cell),
    list("LJCluster", displaced(cluster)),
    list("Morse", displaced(cluster), cluster_cell),
    list("EMT", displaced(copper), cube),
    list("ZBL", displaced(cluster)),
    list("SuttonChen", displaced(platinum, 0.02)),
    list("CuH2", displaced(copper_hydrogen), copper_hydrogen_cell),
    list("SWSi", displaced(silicon), cube),
    list("TersoffSi", displaced(silicon_carbon), cube),
    list("EDIP", displaced(silicon), cube),
    list("LenoskySi", displaced(silicon), cube),
    list("EAMAl", displaced(aluminium), cube),
    list("FeHe", displaced(helium), cube),
    list("WaterH", displaced(water(2.5)), cube)
  )) {
    expect_lt(do.call(force_deviation, case), 1, label = case[[1]])
  }
})

test_that("stresses are derivatives of the energy", {
  # Some potentials give the stress only in later versions of rgpot than 3.8,
  # and EDIP and WaterH in none so far. The list says which of them do.
  #
  # Crystals in a sheared cell. The cutoffs lie between two shells of
  # neighbours, because energy or force would jump there.
  shear <- rbind(c(1, 0, 0), c(0.03, 1.01, 0), c(-0.02, 0.01, 0.99))
  sheared <- function(...) {
    atoms <- displaced(crystal(...))
    atoms[c("x", "y", "z")] <- as.matrix(atoms[c("x", "y", "z")]) %*% shear
    atoms
  }
  diamond <- rbind(c(0, 0, 0), c(1, 1, 1) / 4)
  crystalline <- sheared(5.43, 2, 14, diamond)
  platinum <- sheared(3.92, 3, 78)
  argon <- sheared(5.26, 3, 18)
  smooth <- list(u0 = 0.0104, psi = 3.4, cutoff = 7.4, switch_width = 1)
  cases <- list(
    list("LJ", argon, 3 * 5.26 * shear, smooth),
    list("LJCluster", argon, 3 * 5.26 * shear, smooth),
    list("Morse", platinum, 3 * 3.92 * shear, list(cutoff = 4.35)),
    list("EMT", displaced(copper), diag(cube)),
    list("ZBL", sheared(3.2, 2, 79), 2 * 3.2 * shear),
    list(
      "SuttonChen", platinum, 3 * 3.92 * shear,
      list(epsilon = 1.98330e-2, a = 3.92, cutoff = 4.35, periodic = TRUE)
    ),
    list("CuH2", displaced(copper_hydrogen), diag(copper_hydrogen_cell)),
    list("SWSi", crystalline, 2 * 5.43 * shear),
    list("TersoffSi", crystalline, 2 * 5.43 * shear),
    list("EDIP", crystalline, 2 * 5.43 * shear),
    list("LenoskySi", displaced(silicon), diag(cube)),
    list("EAMAl", displaced(aluminium), diag(cube)),
    list("FeHe", displaced(iron), diag(cube)),
    list("WaterH", displaced(water(2.5)), diag(cube))
  )
  potentials <- available_potentials()
  expect_identical(vapply(cases, `[[`, "", 1), potentials$name)
  for (case in cases[potentials$stress]) {
    expect_lt(do.call(stress_deviation, case), 1, label = case[[1]])
  }
  for (case in cases[!potentials$stress]) {
    expect_null(do.call(energy_forces, case)$stress, label = case[[1]])
  }
})

test_that("the rows of a cell are its lattice vectors", {
  cell <- 11.76 * rbind(c(1, 0, 0), c(0.2, 1, 0), c(-0.1, 0.15, 1))
  atoms <- displaced(crystal(3.92, 3, 78))
  atoms[c("x", "y", "z")] <-
    as.matrix(atoms[c("x", "y", "z")]) %*% (cell / 11.76)
  energy <- function(atoms) {
    energy_forces("Morse", atoms, cell, list(cutoff = 4.35))$energy
  }
  for (row in 1:3) {
    moved <- atoms
    moved[7, c("x", "y", "z")] <- moved[7, c("x", "y", "z")] + cell[row, ]
    expect_within(energy(moved) / energy(atoms), 1, 1e-13)
  }
  moved <- atoms
  moved[7, c("x", "y", "z")] <- moved[7, c("x", "y", "z")] + cell[, 1]
  expect_gt(abs(energy(moved) - energy(atoms)), 0.01)

  # Three lengths are the edges of a rectangular cell.
  expect_identical(
    energy_forces("SWSi", silicon, c(18, 19, 20)),
    energy_forces("SWSi", silicon, diag(c(18, 19, 20)))
  )
})

test_that("a repeated cell has the same forces", {
  # With 512 atoms the neighbours come from the linkcell library.
  small <- displaced(crystal(5.43, 2, 14, rbind(c(0, 0, 0), c(1, 1, 1) / 4)))
  shifts <- as.matrix(expand.grid(0:1, 0:1, 0:1)) * 10.86
  large <- do.call(rbind, lapply(seq_len(nrow(shifts)), function(i) {
    transform(small,
      x = x + shifts[i, 1], y = y + shifts[i, 2], z = z + shifts[i, 3]
    )
  }))
  for (potential in c("SWSi", "TersoffSi", "EDIP", "LenoskySi")) {
    one <- energy_forces(potential, small, rep(10.86, 3))
    eight <- energy_forces(potential, large, rep(21.72, 3))
    expect_within(eight$energy / (8 * one$energy), 1, 1e-12)
    expect_within(
      eight$forces, one$forces[rep(seq_len(nrow(small)), 8), ], 1e-11
    )
  }
})

test_that("coordinates, cell and results have the units asked for", {
  # The first number is exact in the SI. The others are the Bohr radius and the
  # Hartree energy of CODATA 2018 and 2022, which agree to 1e-9.
  expect_within(
    unit_factor("energy", "eV", "kJ/mol") / 96.485332123310018, 1, 1e-14
  )
  expect_within(unit_factor("length", "bohr", "angstrom"), 0.529177210903, 1e-9)
  expect_within(unit_factor("energy", "hartree", "eV"), 27.211386245988, 1e-9)
  expect_identical(unit_factor("energy", "eV", "eV"), 1)
  expect_identical(unit_factor("length", "angstrom", "angstrom"), 1)

  atoms <- displaced(silicon)
  reference <- energy_forces("SWSi", atoms, cube)
  expect_identical(reference$units, list(
    energy = "eV", length = "angstrom", force = "eV/angstrom",
    stress = "eV/angstrom^3"
  ))
  atoms[c("x", "y", "z")] <- atoms[c("x", "y", "z")] / 10
  result <- energy_forces("SWSi", atoms, cube / 10,
    energy_unit = "kJ/mol", length_unit = "nm"
  )
  factor <- 96.485332123310018
  expect_within(result$energy / (reference$energy * factor), 1, 1e-12)
  expect_within(result$forces, reference$forces * factor * 10, 1e-9)
  expect_within(result$stress, reference$stress * factor * 1000, 1e-9)
  expect_identical(result$units, list(
    energy = "kJ/mol", length = "nm", force = "kJ/mol/nm",
    stress = "kJ/mol/nm^3"
  ))

  energy <- function(...) energy_forces("SWSi", silicon, cube, ...)
  expect_error(energy(energy_unit = "angstrom"), "energy")
  expect_error(energy(length_unit = "eV"), "length")
  expect_error(energy(energy_unit = "furlong"), "furlong")
  expect_error(energy(energy_unit = NA), "unit of energy must be a name")
})

test_that("stress needs a cell", {
  expect_null(energy_forces("LJCluster", cluster)$stress)
  expect_null(energy_forces("ZBL", cluster)$stress)
  result <- energy_forces("ZBL", displaced(cluster), cluster_cell)
  axes <- c("x", "y", "z")
  expect_identical(dimnames(result$stress), list(axes, axes))
})

test_that("invalid parameters are errors", {
  energy <- function(parameters, potential = "Morse") {
    energy_forces(potential, cluster, cluster_cell, parameters)
  }
  expect_error(
    energy(list(depth = 1, De = 1)),
    "'Morse' potential has no parameter 'depth'; it has 'De', 'a', 're'"
  )
  expect_error(energy(list(depth = 1), "CuH2"), "has no parameter 'depth'$")
  expect_error(energy(list(1)), "must have a name of its own")
  expect_error(energy(list(De = 1, De = 2)), "must have a name of its own")
  expect_error(energy(list(De = "1")), "'De' must be a finite number")
  expect_error(energy(list(De = c(1, 2))), "'De' must be a finite number")
  expect_error(energy(list(De = NA_real_)), "'De' must be a finite number")
  expect_error(energy(list(n = 9.5), "SuttonChen"), "must be a whole number")
  expect_error(
    energy(list(periodic = 1), "SuttonChen"), "'periodic' must be TRUE or FALSE"
  )
  expect_error(
    energy(list(cut_inner = 3), "ZBL"), "0.0 < cut_inner < cut_global"
  )
})

test_that("invalid atoms are errors", {
  energy <- function(atoms, potential = "SWSi") {
    energy_forces(potential, atoms, cube)
  }
  expect_error(energy(as.matrix(silicon)), "must be a data frame or a frame")
  expect_error(energy(silicon[c("x", "z")]), "has no column 'y', 'atmNum'")
  expect_error(energy(silicon[0, ]), "has no rows")
  expect_error(energy(transform(silicon, y = NA_real_)), "must be finite")
  expect_error(energy(transform(silicon, y = "1")), "must be finite")
  for (number in list(0, 119, 14.5, NA_real_, "Si")) {
    expect_error(energy(transform(silicon, atmNum = number)), "atomic number")
  }
  # Without this check the kernel would take every atom for silicon.
  expect_error(
    energy(transform(silicon, atmNum = c(14, 14, 32, 14, 14, 14, 14, 14))),
    "'SWSi' potential covers Si, and atom 3 has the atomic number 32"
  )
  expect_error(
    energy(transform(silicon_carbon, atmNum = c(14, 14, 14, 8)), "TersoffSi"),
    "covers C, Si, and atom 4 has the atomic number 8"
  )
})

test_that("invalid cells are errors", {
  energy <- function(cell) energy_forces("Morse", cluster, cell)
  for (cell in list(1, c(1, 2), diag(2), c(20, NA, 20), c("1", "2", "3"))) {
    expect_error(energy(cell), "3 by 3 matrix")
  }
  expect_error(energy(NULL), "'Morse' potential is periodic and needs a 'cell'")
  expect_error(
    energy_forces("SuttonChen", cluster, parameters = list(periodic = TRUE)),
    "'SuttonChen' potential is periodic and needs a 'cell'"
  )
  expect_error(energy(c(20, 20, 0)), "needs a 'cell' with a volume")
  flat <- rbind(c(1, 2, 3), c(4, 5, 6), c(5, 7, 9))
  expect_error(energy(flat), "needs a 'cell' with a volume")
  # Copper needs more than twice the cutoff.
  expect_error(energy_forces("EMT", copper, c(10, 10, 10)), "^EMTPot: ")
})
