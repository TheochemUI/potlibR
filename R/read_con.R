#' Read con files
#'
#' Reads frames of con and convel files, the formats of the
#' [eOn](https://eondocs.org) program, with the
#' [readcon-core](https://github.com/lode-org/readcon-core) library. Files that
#' are compressed with gzip can be read directly.
#'
#' @param path Path of the file.
#' @param frame Number of the frame, counted from 1.
#'
#' @return `read_con()` returns one frame and `read_con_frames()` a list of all
#'   frames. A frame is a list of class `conFrame` with
#'   \describe{
#'     \item{prebox_header, postbox_header}{the two lines of the header before
#'       and after the cell}
#'     \item{boxl, angles}{the lengths of the lattice vectors and the angles
#'       between them in degrees}
#'     \item{cell}{matrix with the lattice vectors as rows}
#'     \item{pbc}{whether the frame is periodic along each lattice vector}
#'     \item{units}{the units of length, energy and mass}
#'     \item{energy}{the energy, `NA` when the file does not have it}
#'     \item{metadata}{the metadata in the header}
#'     \item{atom_data}{data frame with one row for each atom}
#'   }
#'   The columns of `atom_data` are `symbol`, `atmNum`, `x`, `y`, `z`,
#'   `is_fixed`, `fixed_x`, `fixed_y`, `fixed_z`, `atom_id` and `mass`.
#'   `is_fixed` is `TRUE` when at least one component is fixed. The velocities
#'   `vx`, `vy`, `vz`, the forces `fx`, `fy`, `fz` and the `energy` of each atom
#'   follow when the file has them.
#'
#' @seealso [energy_forces()]
#' @export
#'
#' @examples
#' path <- system.file("extdata", "cuh2.con", package = "potlibR")
#' frame <- read_con(path)
#' frame$cell
#' frame$atom_data[c("symbol", "x", "y", "z", "is_fixed")]
#'
#' frames <- read_con_frames(path)
#' vapply(frames, function(frame) energy_forces("CuH2", frame)$energy, 0)
read_con <- function(path, frame = 1) {
  valid <- is.numeric(frame) && length(frame) == 1 && is.finite(frame) &&
    frame >= 1 && frame %% 1 == 0
  if (!valid) {
    stop("'frame' must be a whole number from 1", call. = FALSE)
  }
  con_frame(read_con_(con_path(path), as.integer(frame - 1)))
}

#' @rdname read_con
#' @export
read_con_frames <- function(path) {
  lapply(read_con_frames_(con_path(path)), con_frame)
}

con_path <- function(path) {
  if (!is.character(path) || length(path) != 1 || is.na(path)) {
    stop("'path' must be the path of a file", call. = FALSE)
  }
  path.expand(path)
}

# The defaults for keys that are not in the metadata are those of the format.
con_frame <- function(frame) {
  metadata <- parse_json(frame$metadata, simplifyVector = TRUE)
  units <- list(length = "angstrom", energy = "eV", mass = "amu")
  units[names(metadata$units)] <- metadata$units
  cell <- metadata$lattice_vectors
  if (is.null(cell)) {
    cell <- cell_from_lengths(frame$boxl, frame$angles)
  }
  storage.mode(cell) <- "double"
  pbc <- metadata$pbc
  if (is.null(pbc)) {
    pbc <- c(TRUE, TRUE, TRUE)
  }
  atom_data <- list2DF(frame$atom_data)
  if (any(atom_data$atom_id >= 2^53)) {
    warning("numbers in 'atom_id' from 2^53 on are rounded", call. = FALSE)
  }
  structure(
    list(
      prebox_header = frame$prebox_header,
      boxl = frame$boxl,
      angles = frame$angles,
      postbox_header = frame$postbox_header,
      cell = cell,
      pbc = pbc,
      units = units,
      energy = frame$energy,
      metadata = metadata,
      atom_data = atom_data
    ),
    class = "conFrame"
  )
}

# The first vector lies along x and the second in the xy plane, as the format
# asks. The angles are between vectors 2 and 3, 1 and 3, and 1 and 2. cospi() is
# exactly zero at 90 degrees, so that a rectangular cell is diagonal.
cell_from_lengths <- function(lengths, angles) {
  cosine <- cospi(angles / 180)
  sine <- sinpi(angles[3] / 180)
  y <- (cosine[1] - cosine[2] * cosine[3]) / sine
  z <- sqrt(max(0, 1 - cosine[2]^2 - y^2))
  lengths * rbind(c(1, 0, 0), c(cosine[3], sine, 0), c(cosine[2], y, z))
}
