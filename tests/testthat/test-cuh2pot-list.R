test_that("the energy and the forces are those of the CuH2 potential", {
  reference <- energy_forces("CuH2", copper_hydrogen, copper_hydrogen_cell)
  result <- cuh2pot_list(copper_hydrogen, hasFixedCol = FALSE)
  expect_named(result, c("energy", "forces"))
  expect_identical(result$energy, reference$energy)
  expect_identical(result$forces, unname(reference$forces))

  # Atomic numbers can be integers.
  atoms <- transform(copper_hydrogen, atmNum = as.integer(atmNum))
  expect_identical(cuh2pot_list(atoms, hasFixedCol = FALSE), result)

  # In this box, a hydrogen atom is just within the cutoff of an image of a
  # copper atom, which changes the energy by much more than rounding does.
  narrow <- c(15.5, 12.5, 100)
  result <- cuh2pot_list(copper_hydrogen, FALSE, box = narrow)
  expect_identical(
    result$energy, energy_forces("CuH2", copper_hydrogen, narrow)$energy
  )
  expect_gt(abs(result$energy - reference$energy), 1e-6)
  expect_identical(cuh2pot_list(copper_hydrogen, FALSE, diag(narrow)), result)
})

test_that("the forces on fixed atoms are zero", {
  free <- cuh2pot_list(copper_hydrogen, hasFixedCol = FALSE)
  atoms <- transform(copper_hydrogen, is_fixed = c(TRUE, TRUE, FALSE, FALSE))
  result <- cuh2pot_list(atoms)
  expect_identical(result$energy, free$energy)
  expect_identical(result$forces[1:2, ], matrix(0, 2, 3))
  expect_identical(result$forces[3:4, ], free$forces[3:4, ])
  atoms <- transform(atoms, is_fixed = c(1, 1, 0, 0))
  expect_identical(cuh2pot_list(atoms), result)

  # An atom can be fixed in some directions only.
  atoms <- transform(copper_hydrogen,
    is_fixed = c(TRUE, TRUE, FALSE, FALSE),
    fixed_x = c(TRUE, TRUE, FALSE, FALSE),
    fixed_y = FALSE,
    fixed_z = c(FALSE, TRUE, FALSE, FALSE)
  )
  expected <- free$forces
  expected[1:2, 1] <- 0
  expected[2, 3] <- 0
  expect_identical(cuh2pot_list(atoms)$forces, expected)
})

test_that("the column with the fixed atoms has to be as announced", {
  expect_error(cuh2pot_list(copper_hydrogen), "'is_fixed' column expected")
  atoms <- transform(copper_hydrogen, is_fixed = TRUE)
  expect_warning(
    result <- cuh2pot_list(atoms, hasFixedCol = FALSE),
    "'is_fixed' column found"
  )
  expect_identical(result, cuh2pot_list(copper_hydrogen, hasFixedCol = FALSE))
})
