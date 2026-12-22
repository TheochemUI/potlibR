test_that("every potential is listed", {
  potentials <- available_potentials()
  expect_named(
    potentials, c("name", "description", "elements", "periodic", "stress")
  )
  expect_identical(potentials$name, c(
    "LJ", "LJCluster", "Morse", "EMT", "ZBL", "SuttonChen", "CuH2", "SWSi",
    "TersoffSi", "EDIP", "LenoskySi", "EAMAl", "FeHe", "WaterH"
  ))
  expect_identical(
    potentials$name[!potentials$periodic],
    c("LJCluster", "ZBL", "SuttonChen")
  )
  # Later versions of rgpot than 3.8 add to these.
  expect_identical(setdiff(
    c("LJ", "Morse", "ZBL", "SuttonChen", "SWSi", "TersoffSi"),
    potentials$name[potentials$stress]
  ), character())
  expect_identical(potentials$elements[potentials$name == "LJ"], "any")
  expect_identical(potentials$elements[potentials$name == "CuH2"], "H, Cu")
})

test_that("the parameters have defaults, units and meanings", {
  parameters <- potential_parameters("SuttonChen")
  expect_identical(
    setNames(parameters$default, parameters$parameter),
    list(
      epsilon = 1, c = 34.408, a = 1, n = 10L, m = 8L, cutoff = 40,
      periodic = FALSE
    )
  )
  expect_identical(
    parameters$unit, c("eV", "", "angstrom", "", "", "angstrom", "")
  )
  for (name in available_potentials()$name) {
    parameters <- potential_parameters(name)
    expect_named(parameters, c("parameter", "default", "unit", "meaning"))
    expect_true(all(nzchar(parameters$meaning)))
  }
  expect_identical(nrow(potential_parameters("CuH2")), 0L)
})

test_that("only the names in the list are potentials", {
  expect_error(potential_parameters("Buckingham"), "must be one of 'LJ', 'LJC")
  expect_error(potential_parameters(c("LJ", "Morse")), "must be one of 'LJ'")
  expect_error(potential_parameters(1), "must be one of 'LJ'")
})
