example <- system.file("extdata", "cuh2.con", package = "potlibR")

# The lines of a con file with the atoms, which must be sorted by element.
con_lines <- function(atoms, lengths, angles = c(90, 90, 90), ...) {
  numbers <- function(...) sprintf("%.17g", c(...))
  metadata <- list(con_spec_version = 2, ...)
  components <- split(atoms, factor(atoms$atmNum, unique(atoms$atmNum)))
  c(
    "", jsonlite::toJSON(metadata, auto_unbox = TRUE, digits = NA),
    paste(numbers(lengths), collapse = " "),
    paste(numbers(angles), collapse = " "),
    "0 0", "0 0 0", length(components),
    paste(vapply(components, nrow, 1L), collapse = " "),
    paste(rep(1, length(components)), collapse = " "),
    unlist(lapply(seq_along(components), function(i) {
      rows <- components[[i]]
      c(
        c("1" = "H", "14" = "Si", "29" = "Cu")[[names(components)[i]]],
        paste("Coordinates of Component", i),
        paste(numbers(rows$x), numbers(rows$y), numbers(rows$z), 0)
      )
    }))
  )
}

con_file <- function(..., env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".con", .local_envir = env)
  writeLines(con_lines(...), path)
  path
}

test_that("a file without metadata has the defaults of the format", {
  frame <- read_con(example)
  expect_s3_class(frame, "conFrame")
  expect_named(frame, c(
    "prebox_header", "boxl", "angles", "postbox_header", "cell", "pbc", "units",
    "energy", "metadata", "atom_data"
  ))
  expect_identical(frame$prebox_header, c(
    "Two hydrogen atoms moving apart above two copper atoms", ""
  ))
  expect_identical(frame$postbox_header, c("0 0", "0 0 0"))
  expect_identical(frame$boxl, copper_hydrogen_cell)
  expect_identical(frame$angles, c(90, 90, 90))
  expect_identical(frame$cell, diag(copper_hydrogen_cell))
  expect_identical(frame$pbc, c(TRUE, TRUE, TRUE))
  expect_identical(
    frame$units, list(length = "angstrom", energy = "eV", mass = "amu")
  )
  expect_identical(frame$energy, NA_real_)

  atoms <- frame$atom_data
  expect_named(atoms, c(
    "symbol", "atmNum", "x", "y", "z", "is_fixed", "fixed_x", "fixed_y",
    "fixed_z", "atom_id", "mass"
  ))
  expect_identical(atoms$symbol, c("Cu", "Cu", "H", "H"))
  expect_identical(atoms$atmNum, c(29L, 29L, 1L, 1L))
  expect_identical(atoms[c("x", "y", "z")], copper_hydrogen[c("x", "y", "z")])
  for (column in c("is_fixed", "fixed_x", "fixed_y", "fixed_z")) {
    expect_identical(atoms[[column]], c(TRUE, TRUE, FALSE, FALSE))
  }
  expect_identical(atoms$atom_id, c(0, 1, 2, 3))
  expect_identical(atoms$mass, c(63.546, 63.546, 1.00793, 1.00793))
})

test_that("a file with metadata gives masks, velocities and forces", {
  # The example in the specification of version 3.1 of the format.
  frame <- read_con(test_path("spec-3.1.con"))
  expect_identical(frame$metadata$con_spec_version, 3L)
  expect_identical(frame$cell, diag(c(10, 10, 20)))
  expect_identical(frame$pbc, c(TRUE, TRUE, FALSE))
  expect_identical(frame$units$length, "angstrom")
  expect_identical(frame$units$time, "(amu*angstrom^2/eV)^0.5")

  atoms <- frame$atom_data
  expect_identical(atoms$atmNum, c(78L, 78L, 1L))
  # The masks are 0, 3 and 7.
  expect_identical(atoms$is_fixed, c(FALSE, TRUE, TRUE))
  expect_identical(atoms$fixed_x, c(FALSE, TRUE, TRUE))
  expect_identical(atoms$fixed_y, c(FALSE, TRUE, TRUE))
  expect_identical(atoms$fixed_z, c(FALSE, FALSE, TRUE))
  expect_identical(atoms$atom_id, c(2, 0, 1))
  expect_identical(
    unname(as.matrix(atoms[c("vx", "vy", "vz")])), diag(c(0.01, 0.02, 0.03))
  )
  expect_identical(
    unname(as.matrix(atoms[c("fx", "fy", "fz")])), diag(c(0.1, -0.2, 0.3))
  )
})

test_that("the energy of a frame and of its atoms are read", {
  lines <- con_lines(silicon[1:2, ], cube <- c(20, 20, 20),
    energy = -8.5, sections = list("energies")
  )
  path <- withr::local_tempfile(fileext = ".con")
  writeLines(c(
    lines, "", "Si", "Energies of Component 1", "-4.25 0 0", "-4.25 0 1"
  ), path)
  frame <- read_con(path)
  expect_identical(frame$energy, -8.5)
  expect_identical(frame$atom_data$energy, c(-4.25, -4.25))
  expect_identical(frame$boxl, cube)
})

test_that("the cell follows from the lengths and the angles", {
  angles <- c(75, 82, 68)
  frame <- read_con(con_file(silicon, c(12, 13, 14), angles))
  cell <- frame$cell
  lengths <- sqrt(rowSums(cell^2))
  expect_within(lengths, c(12, 13, 14), 1e-14)
  cosines <- cell %*% t(cell) / outer(lengths, lengths)
  expect_within(
    acos(c(cosines[2, 3], cosines[1, 3], cosines[1, 2])) * 180 / pi,
    angles, 1e-12
  )
  expect_identical(cell[upper.tri(cell)], c(0, 0, 0))
  x <- cos(angles * pi / 180)
  expect_within(
    det(cell), prod(lengths) * sqrt(1 - sum(x^2) + 2 * prod(x)), 1e-11
  )

  # Lattice vectors in the metadata come first.
  rows <- rbind(c(11, 1, 2), c(-3, 12, 1), c(2, -1, 13))
  lengths <- sqrt(rowSums(rows^2))
  cosines <- rows %*% t(rows) / outer(lengths, lengths)
  angles <- acos(c(cosines[2, 3], cosines[1, 3], cosines[1, 2])) * 180 / pi
  path <- con_file(silicon, lengths, angles, lattice_vectors = rows)
  expect_identical(read_con(path)$cell, rows)
})

test_that("a frame from a file can go to a potential", {
  reference <- energy_forces("CuH2", copper_hydrogen, copper_hydrogen_cell)
  expect_identical(energy_forces("CuH2", read_con(example)), reference)

  # The cell of the frame gives way to an explicit one.
  wide <- copper_hydrogen_cell + 1
  expect_identical(
    energy_forces("CuH2", read_con(example), wide),
    energy_forces("CuH2", copper_hydrogen, wide)
  )
})

test_that("the unit of length in a file is converted", {
  reference <- energy_forces("CuH2", copper_hydrogen, copper_hydrogen_cell)
  scaled <- function(factor, unit) {
    atoms <- copper_hydrogen
    atoms[c("x", "y", "z")] <- atoms[c("x", "y", "z")] * factor
    read_con(con_file(atoms, copper_hydrogen_cell * factor,
      units = list(length = unit, energy = "eV"), env = parent.frame()
    ))
  }
  for (unit in c("nm", "nanometer")) {
    result <- energy_forces("CuH2", scaled(0.1, unit))
    expect_within(result$energy, reference$energy, 1e-12)
    expect_within(result$forces, reference$forces, 1e-11)
  }
  for (unit in c("m", "meter", "metre")) {
    result <- energy_forces("CuH2", scaled(1e-10, unit))
    expect_within(result$energy, reference$energy, 1e-12)
  }
  for (unit in c("angstrom", "Angstrom", "A", "\u00e5", "\u00c5")) {
    expect_identical(energy_forces("CuH2", scaled(1, unit)), reference)
  }
  # The Bohr radii of CODATA 2018 and 2022 differ by 7e-10 of their value.
  for (unit in c("bohr", "a0")) {
    result <- energy_forces("CuH2", scaled(1 / 0.529177210903, unit))
    expect_within(result$energy, reference$energy, 1e-7)
  }
})

test_that("a periodic potential refuses a frame with an open direction", {
  frame <- read_con(test_path("spec-3.1.con"))
  expect_error(
    energy_forces("Morse", frame), "periodic in all directions and the frame is"
  )
  expect_no_error(energy_forces("Morse", frame, cell = c(10, 10, 40)))
  expect_no_error(energy_forces("ZBL", frame))

  # A parameter decides whether the Sutton-Chen potential is periodic.
  expect_no_error(energy_forces("SuttonChen", frame))
  expect_error(
    energy_forces("SuttonChen", frame, parameters = list(periodic = TRUE)),
    "periodic in all directions and the frame is"
  )
})

test_that("every frame of a file can be read", {
  frames <- read_con_frames(example)
  expect_length(frames, 3)
  for (i in 1:3) {
    expect_identical(read_con(example, i), frames[[i]])
  }
  distances <- vapply(frames, function(frame) {
    frame$atom_data$x[3] - frame$atom_data$x[4]
  }, 0)
  expect_within(
    distances - distances[1], c(0, 0.5, 1), 1e-14
  )
  expect_error(read_con(example, 4), "frame")
  for (frame in list(0, 1.5, NA_real_, c(1, 2), "1")) {
    expect_error(read_con(example, frame), "must be a whole number from 1")
  }
})

test_that("files compressed with gzip can be read", {
  path <- withr::local_tempfile(fileext = ".con.gz")
  connection <- gzfile(path, "w")
  writeLines(readLines(example), connection)
  close(connection)
  expect_identical(read_con_frames(path), read_con_frames(example))
})

test_that("a frame can be empty", {
  path <- withr::local_tempfile(fileext = ".con")
  writeLines(c(
    "", "", "10 10 10", "90 90 90", "0 0", "0 0 0", "0", "", ""
  ), path)
  frame <- read_con(path)
  expect_identical(nrow(frame$atom_data), 0L)
  expect_error(energy_forces("Morse", frame), "has no rows")
})

test_that("files that cannot be read are errors", {
  expect_error(read_con(c(example, example)), "path of a file")
  expect_error(read_con(NA_character_), "path of a file")
  expect_error(read_con(tempfile(fileext = ".con")))
  path <- withr::local_tempfile(fileext = ".con")
  writeLines(readLines(example)[1:12], path)
  expect_error(read_con(path), "atom|frame", ignore.case = TRUE)
  expect_error(read_con_frames(path), "atom|frame", ignore.case = TRUE)
})

test_that("rounded numbers of atoms give a warning", {
  lines <- con_lines(silicon[1:2, ], c(20, 20, 20))
  last <- length(lines)
  lines[last - 1:0] <- paste(lines[last - 1:0], c("9007199254740993", "2"))
  path <- withr::local_tempfile(fileext = ".con")
  writeLines(lines, path)
  expect_warning(frame <- read_con(path), "from 2\\^53 on are rounded")
  expect_identical(frame$atom_data$atom_id, c(9007199254740992, 2))
})
