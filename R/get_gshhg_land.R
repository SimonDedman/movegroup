#' Get the GSHHG land layer (high-resolution coastline) for a specific map extent
#'
#' Downloads and reads the land polygons of the Global Self-consistent, Hierarchical,
#' High-resolution Geography Database (GSHHG; Wessel & Smith 1996) for a map extent. Only the
#' four files of the needed layer are downloaded from the NOAA NCEI archive, not the whole
#' GSHHG zip. They are stored in \code{cache_dir} and reused by later calls, so the download
#' is not repeated every time the land layer is needed. Only the shapes inside the requested
#' extent are read from the file, so maps stay fast even with the full resolution. Internal
#' helper of movegroup, used by \code{plotUDmap()} with \code{landsource = "gshhg"}.
#'
#' @keywords internal
#' @importFrom sf sf_use_s2 st_as_sfc st_as_text st_bbox st_collection_extract st_crop st_crs
#'   st_difference st_geometry st_geometry_type st_is_empty st_is_longlat st_make_valid st_read
#'   st_sf st_sfc st_transform st_union
#' @importFrom utils download.file
#'
#' @param bbox Map extent in decimal degrees (WGS84). No default. One of: (1) a list or named
#'   vector with \code{lon1}, \code{lon2}, \code{lat1}, \code{lat2}; (2) an \code{sf} bbox
#'   (\code{sf::st_bbox()}) in lon/lat; (3) a data frame of positions, one row per position,
#'   with the columns \code{lon_col} and \code{lat_col}. For (3) the extent is the bounding box
#'   of the positions, without a buffer; missing values (NA) are ignored. A
#'   single point, or positions that all lie on the same longitude or latitude, give an
#'   extent of size 0 and stop with an error.
#' @param lon_col,lat_col Character. Names of the longitude and latitude columns when
#'   \code{bbox} is a data frame of positions. Default \code{"lon"} and \code{"lat"}. Ignored
#'   for the other types of \code{bbox}.
#' @param res Character. GSHHG resolution. Default \code{"auto"}. One of \code{"auto"},
#'   \code{"f"} (full), \code{"h"} (high), \code{"i"} (intermediate), \code{"l"} (low) or
#'   \code{"c"} (crude). \code{"auto"} chooses by the longer side of \code{bbox} (without
#'   \code{margin}): below 2 degrees full, below 10 degrees high, below 30 degrees
#'   intermediate, below 90 degrees low, otherwise crude.
#' @param lakes Logical. Default \code{FALSE}. By default, the land is taken as in GSHHG
#'   level 1, i.e. lakes are part of the land. If \code{TRUE}, the lakes (level 2) are cut out
#'   and islands in lakes (level 3) are added back. This needs two more layers per resolution,
#'   which are downloaded automatically the first time.
#' @param margin Numeric. Degrees added on each side of \code{bbox} before cropping. Default
#'   \code{0}. Use a small margin when the land is drawn on a map with these limits, so that
#'   the cut edges of the land lie outside the map. Does not change the resolution chosen
#'   by \code{"auto"}.
#' @param cache_dir Folder where the GSHHG files are stored and looked up again. Default
#'   \code{tempdir()}, i.e. deleted when R closes. As the full-resolution land layer is about
#'   200 MB, a permanent folder is recommended, e.g.
#'   \code{file.path("Project", "Data_input", "Map_layers")}. Auto-created if it doesn't exist.
#' @param base_url Character. Folder of the GSHHG 2.3.7 shapefiles in the NOAA NCEI archive.
#'   Only needs to be changed if NOAA moves the data.
#' @param timeout Numeric. Seconds allowed for each file download. Default \code{3600}; the R
#'   default of 60 s is too short for the large files.
#' @param show_plot Logical. Default \code{FALSE}. If \code{TRUE}: a check plot is printed
#'   (needs \code{ggplot2}), showing the land polygons in grey and the requested
#'   \code{bbox} as a red dashed box, with the resolution and number of polygons in the
#'   title. The extent of the plot includes \code{margin}.
#'
#' @return An \code{sf} object (CRS EPSG:4326) with the land polygons inside the extent plus
#'   \code{margin}, and one column \code{level} (1 = land, 3 = island in a lake). It has 0
#'   rows if there is no land in the extent. Attributes: \code{gshhg_res} (the resolution
#'   used, e.g. \code{"f"}) and \code{gshhg_files} (paths of the shapefiles used, e.g. for
#'   the download date in a citation).
#'
#' @details
#'   1. Files and sizes. Per resolution and level, four files are downloaded:
#'   \code{GSHHS_<res>_L<level>.shp}, \code{.shx}, \code{.dbf} and \code{.prj}. The land
#'   layer (level 1) is about 200 MB at full, 66 MB at high, 15 MB at intermediate, and a
#'   few MB at low and crude resolution. Each file is first saved under a temporary name
#'   (\code{.part}) and only renamed when complete, so an interrupted download is not
#'   mistaken for a complete file later. Files that already exist in \code{cache_dir} are
#'   not downloaded again. The data cover the whole world, a download of only a region is
#'   not possible.
#'
#'   2. Levels. GSHHG is hierarchical: level 1 is the boundary between land and ocean,
#'   level 2 between lakes and land, level 3 between islands in lakes and the lake, level 4
#'   ponds on those islands (not used). Antarctica is not part of level 1 (it is in levels 5
#'   and 6, not used): use Natural Earth for Antarctic maps.
#'
#'   3. Reading. Only the shapes that intersect the extent are read (\code{sf::st_read()} with
#'   \code{wkt_filter}). They are cropped to the extent, repaired with
#'   \code{sf::st_make_valid()} if needed, and returned in EPSG:4326. Cropping is done with
#'   \code{s2} switched off (planar lon/lat); the previous \code{sf_use_s2()} setting is
#'   restored afterwards, also on error. Extents that cross the antimeridian (180 degrees)
#'   are not supported.
#'
#'   4. Country borders. GSHHG contains no up-to-date country borders (they come from the
#'   CIA World Data Bank II from the 1980s). \code{plotUDmap()} therefore takes the borders
#'   from Natural Earth.
#'
#'   5. Side effects. Only the downloads into \code{cache_dir}, and with
#'   \code{show_plot = TRUE} the check plot on the current graphics device. The working
#'   directory is not changed, and the \code{timeout} option is restored after the download.
#'
#'   6. Citation: Wessel, P., and W. H. F. Smith (1996). A global, self-consistent,
#'   hierarchical, high-resolution shoreline database. Journal of Geophysical Research
#'   101(B4), 8741-8743. https://doi.org/10.1029/96JB00104. GSHHG version 2.3.7,
#'   distributed under the GNU Lesser General Public License (LGPL-3).
#'
#'   7. Dependencies: \code{sf} and the base package \code{utils} (imported, DESCRIPTION
#'   'Imports'); \code{ggplot2} only for \code{show_plot = TRUE} (called with
#'   \code{ggplot2::}; already a movegroup import). Tested with R 4.4.1, sf 1.1.1 and ggplot2
#'   4.0.3.
#'
#' @author Vital Heim
#'
#' @seealso \code{plotUDmap()}, \code{\link[sf]{st_read}}, \code{\link[sf]{st_crop}}
#'
#' @examples
#' \dontrun{
#' # needs internet the first time (full resolution: about 200 MB)
#' map_layers <- file.path("Project", "Data_input", "Map_layers")
#'
#' # Bimini, The Bahamas: the extent is smaller than 2 degrees, so full resolution
#' bimini <- get_gshhg_land(list(lon1 = -79.40, lon2 = -79.15, lat1 = 25.50, lat2 = 25.80),
#'                          cache_dir = map_layers)
#' attr(bimini, "gshhg_res")   # "f"
#' ggplot2::ggplot(bimini) + ggplot2::geom_sf(fill = "gray80")
#'
#' # same, with a quick check plot (land and requested extent)
#' bimini <- get_gshhg_land(list(lon1 = -79.40, lon2 = -79.15, lat1 = 25.50, lat2 = 25.80),
#'                          margin = 1, cache_dir = map_layers, show_plot = TRUE)
#'
#' # larger extent, high resolution, with lakes cut out
#' land <- get_gshhg_land(list(lon1 = -86, lon2 = -79, lat1 = 24, lat2 = 31), res = "h",
#'                        lakes = TRUE, cache_dir = map_layers)
#'
#' # extent straight from geographic positions (no buffer), columns named "x" and "y"
#' tracks_ex <- data.frame(x = c(-79.3, -79.2), y = c(25.6, 25.7))
#' land <- get_gshhg_land(tracks_ex, lon_col = "x", lat_col = "y", margin = 0.2,
#'                        cache_dir = map_layers)
#' }
#'
get_gshhg_land <- function(bbox,
                           lon_col = "lon",
                           lat_col = "lat",
                           res = "auto",
                           lakes = FALSE,
                           margin = 0,
                           cache_dir = tempdir(),
                           base_url = paste0("https://www.ncei.noaa.gov/data/oceans/archive/",
                                             "arc0234/0304143/1.1/data/0-data/GSHHS_shp"),
                           timeout = 3600,
                           show_plot = FALSE) {

  ## (a) input checks ----
  if (!requireNamespace("sf", quietly = TRUE))
    stop("Package 'sf' is needed: install.packages(\"sf\").", call. = FALSE)
  bb_names <- c("lon1", "lon2", "lat1", "lat2")
  if (!(is.character(lon_col) && length(lon_col) == 1 && !is.na(lon_col) &&
        is.character(lat_col) && length(lat_col) == 1 && !is.na(lat_col)))
    stop("`lon_col` and `lat_col` must each be a single column name.")
  size0_msg <- paste0(" A point or a line has no area, so no land can be cut out for it. ",
                      "Give a box instead, e.g. list(lon1 = , lon2 = , lat1 = , lat2 = ).")
  ### extent: sf bbox (lon/lat)
  if (inherits(bbox, "bbox")) {
    bb_crs <- sf::st_crs(bbox)
    if (!is.na(bb_crs) && !isTRUE(sf::st_is_longlat(bb_crs)))
      stop("`bbox` must be in lon/lat (WGS84), not in a projected CRS.")
    bbox <- list(lon1 = bbox[["xmin"]], lon2 = bbox[["xmax"]],
                 lat1 = bbox[["ymin"]], lat2 = bbox[["ymax"]])
  }

  ### a single point (e.g. c(lon = , lat = )) is not possible: extent of size 0
  if (!is.data.frame(bbox) && (is.list(bbox) || is.numeric(bbox)) &&
      all(c(lon_col, lat_col) %in% names(bbox)) && !all(bb_names %in% names(bbox)) &&
      length(bbox[[lon_col]]) == 1 && length(bbox[[lat_col]]) == 1)
    stop("`bbox` is a single point, which gives an extent of size 0.", size0_msg,
         call. = FALSE)

  ### extent from positions check: bounding box of a data frame with one row per position
  if (is.data.frame(bbox) && !all(bb_names %in% names(bbox))) {
    if (!all(c(lon_col, lat_col) %in% names(bbox)))
      stop("`bbox` is a data frame without the columns \"", lon_col, "\" and \"", lat_col,
           "\". Set `lon_col` and `lat_col` to the names of the position columns.",
           call. = FALSE)
    if (!is.numeric(bbox[[lon_col]]) || !is.numeric(bbox[[lat_col]]))
      stop("Columns \"", lon_col, "\" and \"", lat_col, "\" of `bbox` must be numeric ",
           "(decimal degrees).", call. = FALSE)
    lon <- bbox[[lon_col]][is.finite(bbox[[lon_col]])] # NA ignored
    lat <- bbox[[lat_col]][is.finite(bbox[[lat_col]])]
    if (length(lon) == 0 || length(lat) == 0)
      stop("Columns \"", lon_col, "\" and \"", lat_col, "\" of `bbox` contain no ",
           "positions (only NA).", call. = FALSE)
    bbox <- list(lon1 = min(lon), lon2 = max(lon), lat1 = min(lat), lat2 = max(lat))
    if (bbox$lon1 == bbox$lon2 || bbox$lat1 == bbox$lat2)
      stop("The positions in `bbox` give an extent of size 0 (a single position, or all ",
           "positions on the same longitude or latitude).", size0_msg, call. = FALSE)
  }

  ### extent from vector check: list/named vector with lon1, lon2, lat1, lat2
  bb_ok <- (is.list(bbox) || is.numeric(bbox)) && all(bb_names %in% names(bbox)) &&
    all(vapply(bb_names, function(n) is.numeric(bbox[[n]]) && length(bbox[[n]]) == 1 &&
                 !is.na(bbox[[n]]), logical(1)))
  if (!bb_ok)
    stop("`bbox` must be a list (or named vector) with single numbers lon1, lon2, lat1, ",
         "lat2, an sf bbox in lon/lat, or a data frame ",
         "of positions with the columns `lon_col` and `lat_col`.")
  bbox <- as.list(bbox)[bb_names]
  if (bbox$lon1 >= bbox$lon2 || bbox$lat1 >= bbox$lat2)
    stop("`bbox`: lon1 must be smaller than lon2 and lat1 smaller than lat2.")
  if (bbox$lon1 < -180 || bbox$lon2 > 180 || bbox$lat1 < -90 || bbox$lat2 > 90)
    stop("`bbox` must lie within -180 to 180 (lon) and -90 to 90 (lat).")

  ### resolution, lakes, margin, cache folder, URL, timeout checks
  res_names <- c(f = "full", h = "high", i = "intermediate", l = "low", c = "crude")
  if (!(is.character(res) && length(res) == 1 && res %in% c("auto", names(res_names))))
    stop("`res` must be \"auto\", \"f\" (full), \"h\" (high), \"i\" (intermediate), ",
         "\"l\" (low) or \"c\" (crude).")
  if (!(is.logical(lakes) && length(lakes) == 1 && !is.na(lakes)))
    stop("`lakes` must be TRUE or FALSE.")
  if (!(is.numeric(margin) && length(margin) == 1 && is.finite(margin) && margin >= 0))
    stop("`margin` must be a single number >= 0 (degrees).")
  if (!(is.character(cache_dir) && length(cache_dir) == 1 && !is.na(cache_dir) &&
        nchar(cache_dir) > 0))
    stop("`cache_dir` must be a single folder path.")
  cache_dir <- sub("[/\\\\]+$", "", cache_dir) # remove trailing slash(es)
  if (!(is.character(base_url) && length(base_url) == 1 && !is.na(base_url)))
    stop("`base_url` must be a single URL.")
  base_url <- sub("/+$", "", base_url)
  if (!(is.numeric(timeout) && length(timeout) == 1 && is.finite(timeout) && timeout > 0))
    stop("`timeout` must be a single number > 0 (seconds).")
  if (!(is.logical(show_plot) && length(show_plot) == 1 && !is.na(show_plot)))
    stop("`show_plot` must be TRUE or FALSE.")
  if (show_plot && !requireNamespace("ggplot2", quietly = TRUE))
    stop("Package 'ggplot2' is needed for `show_plot = TRUE`: install.packages(\"ggplot2\").",
         call. = FALSE)

  ## (b) resolution choice: "auto" chooses by the longer side of the extent (without margin) ----
  if (res == "auto") {
    span <- max(bbox$lon2 - bbox$lon1, bbox$lat2 - bbox$lat1)
    res <- if (span < 2) "f" else if (span < 10) "h" else if (span < 30) "i" else
      if (span < 90) "l" else "c"
  }

  ## (c) download the needed files once (level 1 = land; levels 2 and 3 only for lakes) ----
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)
  get_files <- function(level) {
    stem <- paste0("GSHHS_", res, "_L", level)
    files <- file.path(cache_dir, paste0(stem, c(".shp", ".shx", ".dbf", ".prj")))
    todo <- files[!file.exists(files)]
    if (length(todo) > 0) {
      old_timeout <- options(timeout = max(timeout, getOption("timeout")))
      on.exit(options(old_timeout), add = TRUE) # restored when get_files() ends
      message("Downloading GSHHG ", res_names[[res]], " resolution, level ", level, " (",
              c("land", "lakes", "islands in lakes")[level], ") once into `cache_dir` ...")
      for (f in todo) {
        part <- paste0(f, ".part") # temporary name until the download is complete
        dl_ok <- tryCatch({
          utils::download.file(paste0(base_url, "/", res, "/", basename(f)), destfile = part,
                               mode = "wb", quiet = TRUE)
          TRUE
        }, error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
        if (!isTRUE(dl_ok) || !file.exists(part) || file.size(part) == 0) {
          if (file.exists(part)) file.remove(part)
          stop("Could not download ", basename(f), " from the NOAA NCEI archive (no ",
               "internet, or the archive moved). Download ", stem, ".shp, .shx, .dbf and ",
               ".prj manually from ", base_url, "/", res, "/ into `cache_dir`, or set ",
               "`base_url`, or use Natural Earth instead.\nOriginal error: ",
               if (isTRUE(dl_ok)) "empty file" else dl_ok, call. = FALSE)
        }
        file.rename(part, f)
      }
    }
    files[1] # path of the .shp
  }
  shp <- vapply(if (lakes) 1:3 else 1, get_files, character(1))

  ## (d) read only the shapes inside the extent, crop, and repair ----
  ext <- sf::st_bbox(c(xmin = max(bbox$lon1 - margin, -180), ymin = max(bbox$lat1 - margin, -90),
                       xmax = min(bbox$lon2 + margin, 180),  ymax = min(bbox$lat2 + margin, 90)),
                     crs = sf::st_crs(4326))
  wkt <- sf::st_as_text(sf::st_as_sfc(ext))
  old_s2 <- suppressMessages(sf::sf_use_s2(FALSE)) # planar crop in lon/lat
  on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  ### keep polygons only (cropping and cutting can leave lines, points or collections)
  keep_polys <- function(x) {
    if (nrow(x) == 0) return(x)
    if (any(as.character(sf::st_geometry_type(x)) == "GEOMETRYCOLLECTION"))
      x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
    x <- x[as.character(sf::st_geometry_type(x)) %in% c("POLYGON", "MULTIPOLYGON"), ]
    x[!sf::st_is_empty(x), ]
  }
  read_level <- function(f, level) {
    x <- sf::st_read(f, wkt_filter = wkt, quiet = TRUE)
    if (nrow(x) == 0)
      return(sf::st_sf(level = integer(0), geometry = sf::st_sfc(crs = sf::st_crs(4326))))
    x <- sf::st_sf(level = rep(as.integer(level), nrow(x)), geometry = sf::st_geometry(x))
    x <- sf::st_transform(x, 4326) # the .prj is WGS84; this sets the EPSG code
    ## crop first (fast on the large polygons); repair only if cropping fails
    x <- tryCatch(suppressWarnings(suppressMessages(sf::st_crop(x, ext))),
                  error = function(e) suppressWarnings(suppressMessages(
                    sf::st_crop(sf::st_make_valid(x), ext))))
    keep_polys(sf::st_make_valid(x))
  }
  land <- read_level(shp[1], 1)
  if (lakes && nrow(land) > 0) {
    lk <- read_level(shp[2], 2)
    if (nrow(lk) > 0) # cut out the lakes
      land <- keep_polys(suppressWarnings(suppressMessages(
        sf::st_difference(land, sf::st_union(lk)))))
    isl <- read_level(shp[3], 3)
    if (nrow(isl) > 0) land <- rbind(land, isl) # add back islands in lakes
  }

  ## (e) optional map display: land in grey, requested extent as red dashed box ----
  if (show_plot) {
    if (nrow(land) == 0) message("No GSHHG land in the extent; the plot shows the extent only.")
    print(
      ggplot2::ggplot() +
        (if (nrow(land) > 0)
          ggplot2::geom_sf(data = land, fill = "gray80", colour = "black", linewidth = 0.3)) +
        ggplot2::annotate("rect", xmin = bbox$lon1, xmax = bbox$lon2, ymin = bbox$lat1,
                          ymax = bbox$lat2, fill = NA, colour = "red", linetype = "dashed") +
        ggplot2::coord_sf(xlim = c(ext[["xmin"]], ext[["xmax"]]),
                          ylim = c(ext[["ymin"]], ext[["ymax"]]),
                          crs = sf::st_crs(4326), expand = FALSE) +
        ggplot2::labs(title = paste0("GSHHG ", res_names[[res]], " resolution",
                                     if (lakes) ", lakes cut out" else ""),
                      subtitle = paste0(nrow(land), " polygon(s); red dashed box = bbox",
                                        if (margin > 0) paste0(" (plot includes margin of ",
                                                               margin, " degrees)") else ""),
                      x = NULL, y = NULL) +
        ggplot2::theme_bw())
  }

  attr(land, "gshhg_res") <- res
  attr(land, "gshhg_files") <- shp
  land
}
