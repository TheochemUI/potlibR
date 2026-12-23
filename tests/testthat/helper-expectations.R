# Compares numbers with their references. The tolerance is absolute.
expect_within <- function(object, expected, tolerance) {
  label <- paste("the largest deviation of", deparse1(substitute(object)))
  stopifnot(length(object) > 0, length(expected) %in% c(1, length(object)))
  testthat::expect_lte(max(abs(object - expected)), tolerance, label = label)
}

# Central difference of an energy with the steps h and 2h. With
#   D(h) = E' + E''' h^2 / 6 + ...
# the difference D(2h) - D(h) = E''' h^2 / 2 is three times the error of D(h).
# The second term of the bound allows for the rounding of the energies.
central_difference <- function(energy, h = 1e-4) {
  slope <- function(h) (energy(h) - energy(-h)) / (2 * h)
  c(
    slope = slope(h),
    bound = abs(slope(2 * h) - slope(h)) +
      64 * .Machine$double.eps * abs(energy(0)) / h
  )
}

# The largest deviation between the forces and the differences of the energy, in
# units of its bound.
force_deviation <- function(potential, atoms, ...) {
  forces <- energy_forces(potential, atoms, ...)$forces
  deviation <- outer(
    seq_len(nrow(atoms)), 1:3, Vectorize(function(atom, axis) {
      difference <- central_difference(function(h) {
        atoms[[axis]][atom] <- atoms[[axis]][atom] + h
        energy_forces(potential, atoms, ...)$energy
      })
      abs(forces[atom, axis] + difference[["slope"]]) / difference[["bound"]]
    })
  )
  max(deviation)
}

# The same for the stress. The strain takes each row r to r (1 + strain).
stress_deviation <- function(potential, atoms, cell, ...) {
  stress <- energy_forces(potential, atoms, cell, ...)$stress
  positions <- as.matrix(atoms[c("x", "y", "z")])
  volume <- abs(det(cell))
  deviation <- outer(1:3, 1:3, Vectorize(function(row, column) {
    difference <- central_difference(function(h) {
      strain <- diag(3)
      strain[row, column] <- strain[row, column] + h
      atoms[c("x", "y", "z")] <- positions %*% strain
      energy_forces(potential, atoms, cell %*% strain, ...)$energy
    })
    abs(volume * stress[row, column] - difference[["slope"]]) /
      difference[["bound"]]
  }))
  max(deviation)
}
