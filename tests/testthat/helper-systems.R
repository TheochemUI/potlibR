# The geometries and the references for them come from the C++ tests in
# CppCore/tests of rgpot 3.8.0. Lengths are in angstrom and energies in eV.

atoms_at <- function(positions, numbers) {
  positions <- matrix(positions, ncol = 3, byrow = TRUE)
  data.frame(
    x = positions[, 1], y = positions[, 2], z = positions[, 3],
    atmNum = numbers
  )
}

silicon <- atoms_at(c(
  7.2850, 7.2850, 7.2850, 8.6425, 8.6425, 8.6425,
  10.0000, 10.0000, 7.2850, 11.3575, 11.3575, 8.6425,
  10.0000, 7.2850, 10.0000, 11.3575, 8.6425, 11.3575,
  7.2850, 10.0000, 10.0000, 8.6425, 11.3575, 11.3575
), 14)

silicon_carbon <- atoms_at(c(
  0.00, 0.00, 0.00, 2.30, 0.15, 0.05, 0.40, 2.25, 0.20, 1.15, 0.90, 1.40
), c(14, 14, 14, 6))

aluminium <- atoms_at(c(
  7.975, 7.975, 7.975, 10.000, 10.000, 7.975,
  10.000, 7.975, 10.000, 7.975, 10.000, 10.000
), 13)

copper <- atoms_at(c(
  8.1925, 8.1925, 8.1925, 10.0000, 10.0000, 8.1925,
  10.0000, 8.1925, 10.0000, 8.1925, 10.0000, 10.0000
), 29)

iron <- atoms_at(c(
  7.130, 7.130, 7.130, 8.565, 8.565, 8.565,
  7.130, 7.130, 10.000, 8.565, 8.565, 11.435,
  7.130, 10.000, 7.130, 8.565, 11.435, 8.565,
  7.130, 10.000, 10.000, 8.565, 11.435, 11.435,
  10.000, 7.130, 7.130, 11.435, 8.565, 8.565,
  10.000, 7.130, 10.000, 11.435, 8.565, 11.435,
  10.000, 10.000, 7.130, 11.435, 11.435, 8.565,
  10.000, 10.000, 10.000, 11.435, 11.435, 11.435
), 26)

copper_hydrogen <- atoms_at(c(
  0.63940268750835, 0.90484742551374, 6.97516498544584,
  3.19652040936288, 0.90417430354811, 6.97547796369474,
  8.98363230369760, 9.94703496017833, 7.83556854923689,
  7.64080177576300, 9.94703114803832, 7.83556986121272
), c(29, 29, 1, 1))

copper_hydrogen_cell <- c(15.345599999999999, 21.702000000000002, 100)

cluster <- atoms_at(c(
  50.594227, 52.017165, 52.277482, 51.578540, 52.642148, 51.195222,
  51.243758, 52.919086, 52.218383, 50.490127, 52.736378, 51.417663,
  51.522643, 50.884535, 51.656125, 50.927263, 51.743087, 51.272643,
  51.240676, 50.960436, 50.573042, 51.275727, 52.061877, 50.284160,
  50.434110, 50.976423, 51.879062, 51.695007, 51.919472, 52.038680,
  51.363596, 52.199101, 53.064923, 52.017483, 51.639074, 51.008389,
  51.187843, 51.165217, 52.678225
), 1)

cluster_cell <- c(101.9424, 103.1426, 102.6055)

# A water molecule with the oxygen atom in the origin and its hydrogen atoms
# above it, and a hydrogen atom at the given distance below it.
water <- function(distance) {
  angle <- 52.26 * pi / 180
  atoms_at(c(
    0.9572 * sin(angle), 0, 0.9572 * cos(angle),
    -0.9572 * sin(angle), 0, 0.9572 * cos(angle),
    0, 0, 0,
    0, 0, -distance
  ), c(1, 1, 8, 1))
}

# A crystal with the atoms of `basis` at every point of a face-centred cubic
# lattice.
crystal <- function(edge, repeats, number, basis = rbind(c(0, 0, 0))) {
  corners <- rbind(c(0, 0, 0), c(0, 1, 1), c(1, 0, 1), c(1, 1, 0)) / 2
  sites <- do.call(rbind, lapply(
    seq_len(nrow(basis)), function(i) sweep(corners, 2, basis[i, ], "+")
  ))
  shifts <- as.matrix(expand.grid(
    seq_len(repeats) - 1, seq_len(repeats) - 1, seq_len(repeats) - 1
  ))
  positions <- do.call(rbind, lapply(
    seq_len(nrow(shifts)), function(i) sweep(sites, 2, shifts[i, ], "+")
  ))
  atoms_at(t(positions * edge), number)
}

# Moves every coordinate by up to `size`, always in the same way, so that no
# force vanishes by symmetry.
displaced <- function(atoms, size = 0.05) {
  n <- nrow(atoms)
  shifts <- matrix(size * sin(seq_len(3 * n)^2), n)
  atoms[c("x", "y", "z")] <- atoms[c("x", "y", "z")] + shifts
  atoms
}
