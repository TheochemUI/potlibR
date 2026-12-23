#' Potentials and their parameters
#'
#' `available_potentials()` lists the potentials of the
#' [rgpot](https://rgpot.rgoswami.me) library that [energy_forces()] can
#' evaluate, and `potential_parameters()` the parameters of one of them.
#'
#' Two kinds of potential in rgpot read their parameters from files and are not
#' available here: tabulated embedded atom potentials and the modified embedded
#' atom method for general elements.
#'
#' @param potential Name of a potential.
#'
#' @return `available_potentials()` returns a data frame with one row for each
#'   potential:
#'   \describe{
#'     \item{name}{name of the potential}
#'     \item{description}{what it describes}
#'     \item{elements}{elements that it covers, or `"any"`}
#'     \item{periodic}{whether it uses the images in a periodic cell}
#'     \item{stress}{whether it gives the stress}
#'   }
#'   The last two hold for the default parameters.
#'
#'   `potential_parameters()` returns a data frame with one row for each
#'   parameter and the columns `parameter`, `default`, `unit` and `meaning`. The
#'   defaults are a list, because some of them are numbers and others `TRUE` or
#'   `FALSE`.
#'
#' @references
#' The potentials have the forms of these papers. The documentation of rgpot
#' says where each set of numbers comes from.
#'
#' - `LJ`, `LJCluster`: Jones (1924), \doi{10.1098/rspa.1924.0082}
#' - `Morse`: Morse (1929), \doi{10.1103/PhysRev.34.57}
#' - `EMT`: Jacobsen, Stoltze and Norskov (1996),
#'   \doi{10.1016/0039-6028(96)00816-3}
#' - `ZBL`: Ziegler, Biersack and Littmark, The Stopping and Range of Ions in
#'   Matter, Pergamon (1985)
#' - `SuttonChen`: Sutton and Chen (1990), \doi{10.1080/09500839008206493}
#' - `CuH2`, `EAMAl`: Daw and Baskes (1984), \doi{10.1103/PhysRevB.29.6443};
#'   Voter and Chen (1986), \doi{10.1557/PROC-82-175}
#' - `SWSi`: Stillinger and Weber (1985), \doi{10.1103/PhysRevB.31.5262}
#' - `TersoffSi`: Tersoff (1989), \doi{10.1103/PhysRevB.39.5566}
#' - `EDIP`: Bazant, Kaxiras and Justo (1997), \doi{10.1103/PhysRevB.56.8542};
#'   Justo and others (1998), \doi{10.1103/PhysRevB.58.2539}
#' - `LenoskySi`: Lenosky and others (2000), \doi{10.1088/0965-0393/8/6/305}
#' - `FeHe`: Ackland and others (2004), \doi{10.1088/0953-8984/16/27/003}, for
#'   iron; Aziz, Janzen and Moldover (1995), \doi{10.1103/PhysRevLett.74.1586},
#'   for helium
#' - `WaterH`: Andersson and others (2006), \doi{10.1063/1.2162901}
#'
#' @seealso [energy_forces()]
#' @export
#'
#' @examples
#' available_potentials()[c("name", "elements", "periodic", "stress")]
#'
#' potential_parameters("Morse")
available_potentials <- function() {
  list2DF(available_potentials_())
}

#' @rdname available_potentials
#' @export
potential_parameters <- function(potential) {
  check_potential(potential)
  table <- potential_parameters_(potential)
  list2DF(list(
    parameter = as.character(names(table$default)),
    default = unname(table$default),
    unit = table$unit,
    meaning = table$meaning
  ))
}

#' Energy, forces and stress of a set of atoms
#'
#' Evaluates one of the potentials that [available_potentials()] lists.
#'
#' @section Units:
#' The coordinates in a data frame and an explicit `cell` are in `length_unit`.
#' A frame from [read_con()] has its own unit of length, from which its
#' coordinates and its cell are converted. The results are in `energy_unit` and
#' `length_unit`. The parameters always have the units that
#' [potential_parameters()] gives.
#'
#' Energies can be in `"eV"`, `"meV"`, `"hartree"`, `"rydberg"`, `"kJ/mol"`,
#' `"kcal/mol"` or `"J"`, and lengths in `"angstrom"`, `"bohr"`, `"nm"` or
#' `"m"`. Write them as they are here: rgpot up to version 3.10 does not
#' distinguish upper and lower case and takes `"MeV"` for `"meV"`.
#'
#' @section Periodic cells:
#' Some of the periodic potentials use only the nearest image of each atom. The
#' cell should therefore be wider than twice the cutoff of the potential in
#' every direction. Repeat a smaller cell first.
#'
#' @section Fixed atoms:
#' The forces are the derivatives of the energy for every atom, also for atoms
#' that a con file marks as fixed. The columns `fixed_x`, `fixed_y` and
#' `fixed_z` of such a file select the components to set to zero:
#'
#' ```
#' fixed <- frame$atom_data[c("fixed_x", "fixed_y", "fixed_z")]
#' forces[as.matrix(fixed)] <- 0
#' ```
#'
#' @param potential Name of a potential.
#' @param atoms Data frame with the coordinates in the columns `x`, `y` and `z`
#'   and the atomic numbers in `atmNum`, or a frame from [read_con()].
#' @param cell Matrix with the three lattice vectors as rows, or the three edges
#'   of a rectangular cell. It replaces the cell of a frame from [read_con()].
#'   Potentials that are not periodic only use it to give the stress.
#' @param parameters List with the values of the parameters that differ from the
#'   defaults in [potential_parameters()].
#' @param energy_unit,length_unit Units of the results, and of the coordinates
#'   and the cell unless they come from [read_con()].
#'
#' @return A list with
#'   \describe{
#'     \item{energy}{the energy}
#'     \item{forces}{matrix with one row for each atom and the columns `x`, `y`
#'       and `z`}
#'     \item{stress}{matrix with the derivatives of the energy with respect to
#'       the strain, divided by the volume of the cell. Its diagonal is positive
#'       in a stretched cell, which would shrink. `NULL` when the potential does
#'       not give it or when there is no cell.}
#'     \item{units}{the units of the energy, the lengths, the forces and the
#'       stress}
#'   }
#'
#' @seealso [available_potentials()], [read_con()]
#' @export
#'
#' @examples
#' frame <- read_con(system.file("extdata", "cuh2.con", package = "potlibR"))
#' energy_forces("CuH2", frame)
#'
#' # Two argon atoms at the minimum of a Lennard-Jones potential
#' argon <- data.frame(x = c(0, 2^(1 / 6) * 3.4), y = 0, z = 0, atmNum = 18)
#' energy_forces("LJCluster", argon,
#'   parameters = list(u0 = 0.0104, psi = 3.4, cutoff = 12),
#'   energy_unit = "kJ/mol"
#' )$energy
energy_forces <- function(potential, atoms, cell = NULL, parameters = list(),
                          energy_unit = "eV", length_unit = "angstrom") {
  check_potential(potential)
  values <- parameter_values(potential, parameters)
  periodic <- potential_is_periodic_(potential, values)
  energy_factor <- unit_factor("energy", "eV", energy_unit)
  length_factor <- unit_factor("length", length_unit, "angstrom")

  if (!is.null(cell)) {
    cell <- as_cell(cell) * length_factor
  }
  atom_factor <- length_factor
  if (inherits(atoms, "conFrame")) {
    atom_factor <- unit_factor("length", atoms$units$length, "angstrom")
    if (is.null(cell)) {
      if (periodic && !all(atoms$pbc)) {
        stop("the '", potential, "' potential is periodic in all directions ",
          "and the frame is not; give a 'cell' with enough empty space ",
          "along the open directions",
          call. = FALSE
        )
      }
      cell <- as_cell(atoms$cell) * atom_factor
    }
    atoms <- atoms$atom_data
  }
  if (periodic && (is.null(cell) || !has_volume(cell))) {
    stop("the '", potential, "' potential is periodic and needs a 'cell' ",
      "with a volume",
      call. = FALSE
    )
  }

  positions <- atom_positions(atoms) * atom_factor
  result <- energy_forces_(
    potential, values, as.double(t(positions)), atom_numbers(atoms),
    if (!is.null(cell)) as.double(t(cell))
  )
  axes <- c("x", "y", "z")
  list(
    energy = result$energy * energy_factor,
    forces = matrix(result$forces,
      ncol = 3, byrow = TRUE, dimnames = list(NULL, axes)
    ) * (energy_factor * length_factor),
    stress = if (!is.null(result$stress)) {
      matrix(result$stress,
        ncol = 3, byrow = TRUE, dimnames = list(axes, axes)
      ) * (energy_factor * length_factor^3)
    },
    units = list(
      energy = energy_unit, length = length_unit,
      force = paste0(energy_unit, "/", length_unit),
      stress = paste0(energy_unit, "/", length_unit, "^3")
    )
  )
}

#' Energy and forces of copper and hydrogen
#'
#' Evaluates the `CuH2` potential in eV and angstrom and can set the forces on
#' fixed atoms to zero. [energy_forces()] does the same for every potential and
#' returns the forces on all atoms.
#'
#' @param df Data frame with the coordinates in the columns `x`, `y` and `z` and
#'   the atomic numbers in `atmNum`, such as the `atom_data` of a frame from
#'   [read_con()].
#' @param hasFixedCol Whether `df` says in the column `is_fixed` which atoms are
#'   fixed. The forces on those atoms are set to zero. When `df` also has the
#'   columns `fixed_x`, `fixed_y` and `fixed_z`, only the fixed components are.
#'   It is an error if `TRUE` and the column `is_fixed` is missing. There is a
#'   warning if `FALSE` and the column is present.
#' @param box Matrix with the three lattice vectors as rows, or the three edges
#'   of a rectangular cell.
#'
#' @return A list with the `energy` and the matrix `forces`, which has one row
#'   for each atom.
#'
#' @export
#'
#' @examples
#' frame <- read_con(system.file("extdata", "cuh2.con", package = "potlibR"))
#' cuh2pot_list(frame$atom_data, box = frame$cell)
cuh2pot_list <- function(df, hasFixedCol = TRUE, # nolint: object_name_linter.
                         box = c(15.345599999999999, 21.702000000000002, 100)) {
  has_column <- "is_fixed" %in% names(df)
  if (hasFixedCol && !has_column) {
    stop("Error: 'is_fixed' column expected but not found in dataframe.")
  }
  if (!hasFixedCol && has_column) {
    warning(
      "Warning: 'is_fixed' column found in dataframe, but 'hasFixedCol' is ",
      "set to FALSE. Forces may not be physically relevant."
    )
  }
  result <- energy_forces("CuH2", df, cell = box)
  forces <- unname(result$forces)
  if (hasFixedCol) {
    components <- c("fixed_x", "fixed_y", "fixed_z")
    fixed <- if (all(components %in% names(df))) {
      as.matrix(df[components])
    } else {
      matrix(as.logical(df$is_fixed), nrow(df), 3)
    }
    forces[fixed] <- 0
  }
  list(energy = result$energy, forces = forces)
}

quoted <- function(names) {
  paste0("'", names, "'", collapse = ", ")
}

check_potential <- function(potential) {
  known <- available_potentials_()$name
  valid <- is.character(potential) && length(potential) == 1 &&
    potential %in% known
  if (!valid) {
    stop("'potential' must be one of ", quoted(known), call. = FALSE)
  }
}

# The defaults of a potential with the given values in their place.
parameter_values <- function(potential, parameters) {
  values <- potential_parameters_(potential)$default
  parameters <- as.list(parameters)
  given <- names(parameters)
  if (length(parameters) != length(unique(given[nzchar(given)]))) {
    stop("each value in 'parameters' must have a name of its own",
      call. = FALSE
    )
  }
  unknown <- setdiff(given, names(values))
  if (length(unknown) > 0) {
    stop("the '", potential, "' potential has no parameter ", quoted(unknown),
      if (length(values) > 0) c("; it has ", quoted(names(values))),
      call. = FALSE
    )
  }
  for (name in given) {
    values[[name]] <- parameter_value(name, parameters[[name]], values[[name]])
  }
  values
}

# The value of a parameter in the type of its default.
parameter_value <- function(name, value, default) {
  type <- typeof(default)
  valid <- length(value) == 1 && switch(type,
    logical = is.logical(value) && !is.na(value),
    integer = is.numeric(value) && is.finite(value) && value %% 1 == 0,
    double = is.numeric(value) && is.finite(value)
  )
  if (!valid) {
    stop("the parameter '", name, "' must be ",
      switch(type,
        logical = "TRUE or FALSE",
        integer = "a whole number",
        double = "a finite number"
      ),
      call. = FALSE
    )
  }
  as.vector(value, type)
}

# Names for lengths that a con file can have and that rgpot does not know.
con_lengths <- c(
  "\u00c5" = "angstrom", "\u00e5" = "angstrom", a0 = "bohr", metre = "meter"
)

unit_factor <- function(quantity, from, to) {
  units <- vapply(list(from, to), function(unit) {
    if (!is.character(unit) || length(unit) != 1 || !nzchar(unit)) {
      stop("the unit of ", quantity, " must be a name", call. = FALSE)
    }
    if (unit %in% names(con_lengths)) con_lengths[[unit]] else unit
  }, character(1))
  unit_factor_(quantity, units[1], units[2])
}

as_cell <- function(cell) {
  if (is.numeric(cell) && !is.matrix(cell) && length(cell) == 3) {
    cell <- diag(cell)
  }
  valid <- is.numeric(cell) && identical(dim(cell), c(3L, 3L)) &&
    all(is.finite(cell))
  if (!valid) {
    stop("'cell' must be a 3 by 3 matrix with the lattice vectors as rows, ",
      "or three lengths",
      call. = FALSE
    )
  }
  cell
}

# The volume of a cell is at most the product of its edges. Below 1e-12 of that
# the vectors lie in a plane up to rounding.
has_volume <- function(cell) {
  abs(det(cell)) > 1e-12 * prod(sqrt(rowSums(cell^2)))
}

atom_positions <- function(atoms) {
  if (!is.data.frame(atoms)) {
    stop("'atoms' must be a data frame or a frame from read_con()",
      call. = FALSE
    )
  }
  absent <- setdiff(c("x", "y", "z", "atmNum"), names(atoms))
  if (length(absent) > 0) {
    stop("'atoms' has no column ", quoted(absent), call. = FALSE)
  }
  positions <- as.matrix(atoms[c("x", "y", "z")])
  if (nrow(positions) == 0) {
    stop("'atoms' has no rows", call. = FALSE)
  }
  if (!is.numeric(positions) || !all(is.finite(positions))) {
    stop("the coordinates must be finite numbers", call. = FALSE)
  }
  positions
}

atom_numbers <- function(atoms) {
  numbers <- atoms$atmNum
  if (!is.numeric(numbers) || !all(numbers %in% 1:118)) {
    stop("'atmNum' must have the atomic number of each atom", call. = FALSE)
  }
  as.integer(numbers)
}
