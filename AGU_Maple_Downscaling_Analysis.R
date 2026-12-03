# =============================================================================
# Author : Sajad Khoshnnod  /// Contact: sajad.khoshnoodmotlagh@usu.edu
# agu_climava_vs_loca2_miroc6.R
# PRISM vs LOCA2 vs ClimAVA (SW + NW) sap-day comparison, MIROC6 r1i1p1f1 (1981-2100)

# =============================================================================
suppressPackageStartupMessages({
  library(terra); library(mapler); library(stringr)
})

# ------------------------------- CONFIG --------------------------------------
cfg <- list(
  quick  = toupper(Sys.getenv("AGU_QUICK", "FALSE")) == "TRUE",  # FALSE = FULL period (default); AGU_QUICK=TRUE for a 3-year test
  root   = "/scratch/general/vast/u6055107/agu",
  model  = "MIROC6", run = "r1i1p1f1",
  scen   = strsplit(Sys.getenv("AGU_SCEN", "ssp585"), ",")[[1]],   # e.g. AGU_SCEN=ssp245,ssp585 for more
  west   = c(xmin = -125, xmax = -103.5, ymin = 31, ymax = 49.5),
  cores  = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")),
  # tmax > upper & tmin < lower   (same convention as mapler::sap_day)
  thresholds = list(
    sugar    = c(upper = 2.2, lower = -1.1),   # Skinner et al. 2010
    boxelder = c(upper = 6.2, lower = -6.2),   # Mathews et al. 2024
    norway   = c(upper = 6.6, lower = -5.1)    # Mathews et al. 2024
  ),
  elev   = Sys.getenv("AGU_DEM", "/uufs/chpc.utah.edu/common/home/u6055107/Documents/codes/AGU/shp/DEM_WEST.tif")   # DEM (metres) for the elevation analysis
)
if (cfg$quick) {
  cfg$hist <- 1981:1983; cfg$fut <- 2098:2100
  cfg$mid <- 2098:2100; cfg$late <- 2098:2100; cfg$trend <- 2098:2100
  cfg$out  <- file.path(cfg$root, "results_quick")
} else {
  cfg$hist <- 1981:2014; cfg$fut <- 2015:2100
  cfg$mid <- 2041:2070; cfg$late <- 2071:2100; cfg$trend <- 2015:2100
  cfg$out  <- file.path(cfg$root, "results")
}
dir.create(file.path(cfg$out, "cache"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$out, "figs"),  recursive = TRUE, showWarnings = FALSE)


cfg$thresholds <- cfg$thresholds[strsplit(Sys.getenv("AGU_THRESHOLDS", "sugar"), ",")[[1]]]
cfg$task <- Sys.getenv("AGU_TASK", "")
cfg$mode <- Sys.getenv("AGU_MODE", "all")

# horizontal strips instead, all days per strip, so each file is read about once.
cfg$tiled <- toupper(Sys.getenv("AGU_TILED", "FALSE")) == "TRUE"   

cfg$reader <- toupper(Sys.getenv("AGU_READER", "NCDF4"))
cfg$tile_budget <- 3e8     

cfg$panel_w <- 7.5; cfg$panel_h <- 7.0; cfg$chart_h <- 7.5
terraOptions(todisk = FALSE, memfrac = 0.7)   

# ------------------------------ FILE FINDERS ---------------------------------
start_year <- function(f, pat) as.integer(str_match(basename(f), pat)[, 2])

loca_files <- function(var, scen) {
  f <- list.files(file.path(cfg$root, "loca_subset"),
                  pattern = sprintf("^%s\\.%s\\.%s\\.%s\\..*\\.nc$",
                                    var, cfg$model, scen, cfg$run),
                  full.names = TRUE)
  f[order(start_year(f, "\\.(\\d{4})-\\d{4}\\."))]
}
climava_files <- function(var, scen, region) {   # region: "s" or "n"
  d <- file.path(cfg$root, "ClimAVA", paste0(cfg$model, "_", region), scen, var)
  f <- list.files(d, pattern = "\\.nc$", full.names = TRUE)
  f[order(start_year(f, "_(\\d{4})\\d{4}[_-]\\d{8}\\.nc$"))]
}
prism_files <- function(var) {                    # returns list by region
  f <- list.files(file.path(cfg$root, "prism", "stack_days"),
                  pattern = sprintf("^prism_[a-z]+_%s_\\d{8}_\\d{8}\\.nc$", var),
                  full.names = TRUE)
  reg <- str_match(basename(f), "^prism_([a-z]+)_")[, 2]
  lapply(split(f, reg), function(x)
    x[order(start_year(x, "_(\\d{4})\\d{4}[_-]\\d{8}\\.nc$"))])
}

# ------------------------------ HELPERS --------------------------------------
# Dates for a file from its name: "_YYYYMMDD_YYYYMMDD.nc" (PRISM, ClimAVA)
file_dates <- function(f) {
  b <- basename(f)
  m <- str_match(b, "_(\\d{8})[_-](\\d{8})\\.nc$")
  if (!is.na(m[1, 1])) return(as.Date(c(m[1, 2], m[1, 3]), format = "%Y%m%d"))
  m <- str_match(b, "\\.(\\d{4})-(\\d{4})\\.")
  as.Date(c(paste0(m[1, 2], "-01-01"), paste0(m[1, 3], "-12-31")))
}
# Load files as one stack. 
# from the file names (assumes complete daily series; handles 365-day calendars).
load_stack <- function(files) {
  r <- terra::rast(files)
  tt <- terra::time(r)
  if (!is.null(tt) && !any(is.na(tt))) return(r)
  message("No usable time axis in netCDF; building dates from file names (",
          basename(files[1]), " ...)")
  dts <- lapply(files, function(f) {
    d <- file_dates(f); n <- terra::nlyr(terra::rast(f))
    sq <- seq(d[1], d[2], by = "day")
    if (length(sq) != n) sq <- sq[format(sq, "%m-%d") != "02-29"]   # noleap calendar
    if (length(sq) != n)
      stop("Cannot match ", n, " layers to dates for ", basename(f),
           " (expected ", length(seq(d[1], d[2], by = "day")), " daily layers)")
    as.numeric(sq)
  })
  terra::time(r) <- as.Date(unlist(dts), origin = "1970-01-01")
  r
}

yr_of <- function(r) {
  tt <- terra::time(r); stopifnot(!is.null(tt), !all(is.na(tt)))
  as.integer(format(tt, "%Y"))
}

fix_lon <- function(r) {
  e <- cfg$west
  if (terra::xmin(r) >= 0 && terra::xmax(r) > 180) {
    r <- terra::crop(r, terra::ext(e["xmin"] + 360, e["xmax"] + 360,
                                   e["ymin"], e["ymax"]), snap = "out")
    r <- terra::shift(r, dx = -360)
  } else {
    r <- terra::crop(r, terra::ext(e["xmin"], e["xmax"], e["ymin"], e["ymax"]),
                     snap = "out")
  }
  r
}
# thresholds are in degC; add 273.15 if the data are Kelvin (LOCA2)
is_kelvin <- function(r) isTRUE(terra::global(r[[1]], "min", na.rm = TRUE)[1, 1] > 150)

# The sap-day sum is a vectorised terra expression: sum over the year of
# (tmax > upper & tmin < lower). 
.fast <- new.env()
.fast$ok <- if (toupper(Sys.getenv("AGU_FASTSAP", "TRUE")) == "TRUE") NA else FALSE
sap_year <- function(tx, tn, up, lo) {
  if (isTRUE(.fast$ok)) return(sum((tx > up) & (tn < lo)))
  t0 <- Sys.time()
  ref <- suppressMessages(mapler::sap_day(tx, tn, t_upper = up, t_lower = lo))$sum
  t_ref <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.na(.fast$ok)) {                      # first call: verify the fast path
    t1 <- Sys.time()
    fast <- sum((tx > up) & (tn < lo))
    t_fast <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
    d  <- terra::global(abs(fast - ref), "max", na.rm = TRUE)[1, 1]
    nm <- terra::global(is.na(fast) != is.na(ref), "sum", na.rm = TRUE)[1, 1]
    .fast$ok <- isTRUE(d == 0) && isTRUE(nm == 0)
    message(sprintf("sap-day check: mapler %.1fs, vectorised %.1fs, max abs diff %s, NA mismatches %s -> %s",
                    t_ref, t_fast, d, nm, if (.fast$ok) "USING VECTORISED" else "USING MAPLER"))
  }
  ref
}

process_product <- function(tmax, tmin, years) {
  yr <- yr_of(tmax); stopifnot(all(yr == yr_of(tmin)))
  mo <- as.integer(format(terra::time(tmax), "%m"))
  res <- list()
  secs <- function(a, b) as.numeric(difftime(b, a, units = "secs"))
  for (y in years) {
    idx <- which(yr == y); if (!length(idx)) { warning("no data for ", y); next }
    t0 <- Sys.time()
    tx <- fix_lon(tmax[[idx]]); tn <- fix_lon(tmin[[idx]])      # read + crop one year
    t1 <- Sys.time()
    off <- if (is_kelvin(tx)) 273.15 else 0
    for (nm in names(cfg$thresholds)) {
      th <- cfg$thresholds[[nm]] + off
      res[[nm]][[as.character(y)]] <- sap_year(tx, tn, th[["upper"]], th[["lower"]])
    }
    t2 <- Sys.time()
    ms <- which(mo[idx] %in% 1:4)
    res$tmax_ms[[as.character(y)]] <- terra::mean(tx[[ms]]) - off
    res$tmin_ms[[as.character(y)]] <- terra::mean(tn[[ms]]) - off
    t3 <- Sys.time()
    message(sprintf("done year %s | read %.1fs  sap %.1fs  temp %.1fs  total %.1fs  [%s]",
                    y, secs(t0, t1), secs(t1, t2), secs(t2, t3), secs(t0, t3), format(t3, "%d %H:%M:%S")))
    gc(verbose = FALSE)
  }
  lapply(res, function(l) { r <- terra::rast(l); names(r) <- names(l); r })
}


process_product_tiled <- function(tmax, tmin, years, budget = cfg$tile_budget) {
  yr <- yr_of(tmax); stopifnot(all(yr == yr_of(tmin)))
  mo <- as.integer(format(terra::time(tmax), "%m"))
  keep <- which(yr %in% years)
  if (!length(keep)) stop("no data for the requested years")
  tmax <- tmax[[keep]]; tmin <- tmin[[keep]]; yr <- yr[keep]; mo <- mo[keep]
  ys <- sort(unique(yr))
  nr <- terra::nrow(tmax); nc <- terra::ncol(tmax)
  ev <- as.vector(terra::ext(tmax)); ry <- terra::yres(tmax)
  rows_per <- max(1L, floor(budget / (nc * length(keep))))
  starts <- seq(1L, nr, by = rows_per)
  message(sprintf("tiled read: %d rows x %d cols, %d days, %d strips of %d rows",
                  nr, nc, length(keep), length(starts), rows_per))
  tiles <- list(); t_start <- Sys.time()
  for (k in seq_along(starts)) {
    r0 <- starts[k]; n_k <- min(rows_per, nr - r0 + 1L)
    e <- terra::ext(ev[1], ev[2], ev[4] - (r0 - 1 + n_k) * ry, ev[4] - (r0 - 1) * ry)
    tx <- terra::crop(tmax, e, snap = "out")                  # ALL days, one strip
    tn <- terra::crop(tmin, e, snap = "out")
    off <- if (is_kelvin(tx)) 273.15 else 0
    tl <- list()
    for (y in ys) {
      idx <- which(yr == y)
      txy <- tx[[idx]]; tny <- tn[[idx]]
      for (nm in names(cfg$thresholds)) {
        th <- cfg$thresholds[[nm]] + off
        tl[[nm]][[as.character(y)]] <- sap_year(txy, tny, th[["upper"]], th[["lower"]])
      }
      ms <- which(mo[idx] %in% 1:4)
      tl$tmax_ms[[as.character(y)]] <- terra::mean(txy[[ms]]) - off
      tl$tmin_ms[[as.character(y)]] <- terra::mean(tny[[ms]]) - off
    }
    tiles[[k]] <- lapply(tl, function(l) { r <- terra::rast(l); names(r) <- names(l); r })
    el <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    message(sprintf("strip %d/%d done | %.0fs elapsed | ETA %.0f min  [%s]", k, length(starts), el,
                    el / k * (length(starts) - k) / 60, format(Sys.time(), "%d %H:%M:%S")))
    rm(tx, tn, txy, tny); gc(verbose = FALSE)
  }
  nms <- names(tiles[[1]])
  stats::setNames(lapply(nms, function(n)
    if (length(tiles) == 1) tiles[[1]][[n]] else do.call(terra::merge, lapply(tiles, `[[`, n))), nms)
}

# ---- fast ClimAVA reader: ncdf4 hyperslab reads (one call per year) -------------------
nc_info <- function(f, varname) {
  nc <- ncdf4::nc_open(f)
  vn <- if (varname %in% names(nc$var)) varname else
    names(nc$var)[sapply(nc$var, function(v) v$ndims) >= 3][1]
  v <- nc$var[[vn]]
  dn <- tolower(sapply(v$dim, function(d) d$name))
  ix <- grep("^(lon|longitude|x)$", dn); iy <- grep("^(lat|latitude|y)$", dn); it <- grep("time|day", dn)
  if (length(ix) != 1 || length(iy) != 1 || length(it) != 1)
    stop("cannot identify lon/lat/time dimensions in ", basename(f), ": ", paste(dn, collapse = ", "))
  lon <- as.numeric(v$dim[[ix]]$vals); lat <- as.numeric(v$dim[[iy]]$vals)
  if (max(lon) > 180) lon <- lon - 360
  list(nc = nc, vn = vn, v = v, ix = ix, iy = iy, it = it, lon = lon, lat = lat, nt = v$dim[[it]]$len)
}
nc_read_days <- function(info, i0, n) {                   # array [lon, lat, day]
  st <- rep(1, info$v$ndims); ct <- rep(-1, info$v$ndims)
  st[info$it] <- i0; ct[info$it] <- n
  a <- ncdf4::ncvar_get(info$nc, info$vn, start = st, count = ct, collapse_degen = FALSE)
  aperm(a, c(info$ix, info$iy, info$it))
}
mat_to_rast <- function(m, lon, lat) {                    # m = [lon, lat] -> SpatRaster
  nx <- length(lon); ny <- length(lat)
  dx <- diff(range(lon)) / (nx - 1); dy <- diff(range(lat)) / (ny - 1)
  r <- terra::rast(nrows = ny, ncols = nx, xmin = min(lon) - dx / 2, xmax = max(lon) + dx / 2,
                   ymin = min(lat) - dy / 2, ymax = max(lat) + dy / 2, crs = "EPSG:4326")
  mm <- t(m)                                               # [lat, lon]
  if (lat[1] < lat[ny]) mm <- mm[ny:1, , drop = FALSE]     # south->north: put north in row 1
  if (lon[1] > lon[nx]) mm <- mm[, nx:1, drop = FALSE]
  terra::values(r) <- as.vector(t(mm))                     # terra fills row by row
  r
}
nc_file_dates <- function(f, nt) {
  d <- file_dates(f); sq <- seq(d[1], d[2], by = "day")
  if (length(sq) != nt) sq <- sq[format(sq, "%m-%d") != "02-29"]        # noleap calendar
  if (length(sq) != nt) stop("cannot match ", nt, " layers to dates for ", basename(f))
  sq
}

climava_nc_region <- function(scen, years, reg) {
  fx <- climava_files("tasmax", scen, reg); fn <- climava_files("tasmin", scen, reg)
  stopifnot(length(fx) == length(fn), length(fx) > 0)
  res <- list(); checked <- FALSE
  secs <- function(a, b) as.numeric(difftime(b, a, units = "secs"))
  for (k in seq_along(fx)) {
    ax <- nc_info(fx[k], "tasmax"); an <- nc_info(fn[k], "tasmin")
    dts <- nc_file_dates(fx[k], ax$nt); yrs_all <- as.integer(format(dts, "%Y"))
    for (y in intersect(unique(yrs_all), years)) {
      t0 <- Sys.time()
      idx <- which(yrs_all == y); i0 <- idx[1]; n <- length(idx)
      tx <- nc_read_days(ax, i0, n); tn <- nc_read_days(an, i0, n)
      t1 <- Sys.time()
      if (!checked) {                 
        ref  <- terra::rast(fx[k])[[i0]]
        mine <- mat_to_rast(tx[, , 1], ax$lon, ax$lat)
        same <- terra::compareGeom(ref, mine, stopOnError = FALSE)
        d <- if (isTRUE(same)) max(abs(terra::values(ref)[, 1] - terra::values(mine)[, 1]), na.rm = TRUE) else Inf
        message(sprintf("ncdf4 reader check vs terra: geometry %s, max abs diff %s",
                        if (isTRUE(same)) "OK" else "MISMATCH", format(d)))
        if (!isTRUE(same) || !is.finite(d) || d > 1e-3) stop("ncdf4 reader does not match terra")
        checked <- TRUE
      }
      off <- if (isTRUE(suppressWarnings(min(tx, na.rm = TRUE)) > 150)) 273.15 else 0
      for (nm in names(cfg$thresholds)) {
        th <- cfg$thresholds[[nm]] + off
        res[[nm]][[as.character(y)]] <-
          mat_to_rast(rowSums((tx > th[["upper"]]) & (tn < th[["lower"]]), dims = 2), ax$lon, ax$lat)
      }
      ms <- which(as.integer(format(dts[idx], "%m")) %in% 1:4)
      res$tmax_ms[[as.character(y)]] <- mat_to_rast(rowMeans(tx[, , ms, drop = FALSE], dims = 2) - off, ax$lon, ax$lat)
      res$tmin_ms[[as.character(y)]] <- mat_to_rast(rowMeans(tn[, , ms, drop = FALSE], dims = 2) - off, ax$lon, ax$lat)
      t2 <- Sys.time()
      message(sprintf("done year %s (%s) | read %.1fs  compute %.1fs  [%s]", y, reg,
                      secs(t0, t1), secs(t1, t2), format(t2, "%d %H:%M:%S")))
      rm(tx, tn); gc(verbose = FALSE)
    }
    ncdf4::nc_close(ax$nc); ncdf4::nc_close(an$nc)
  }
  lapply(res, function(l) { r <- terra::rast(l); names(r) <- names(l); fix_lon(r) })
}


bench_read <- function() {
  f <- climava_files("tasmax", cfg$scen[1], "s")[1]
  message("file: ", f, "   size: ", round(file.size(f) / 1e9, 2), " GB")
  info <- nc_info(f, "tasmax")
  message("variable ", info$vn, "; dims: ",
          paste(sapply(info$v$dim, function(d) paste0(d$name, "=", d$len)), collapse = " x "))
  cs <- info$v$chunksizes
  message("chunk sizes: ", if (is.null(cs)) "none (contiguous)" else paste(cs, collapse = " x "),
          " | compression: ", info$v$compression, " | shuffle: ", info$v$shuffle)
  t <- system.time(a <- nc_read_days(info, 1, 365))[["elapsed"]]
  message(sprintf("ncdf4: 365 days read in %.1f s (array %s)", t, paste(dim(a), collapse = " x ")))
  t <- system.time(b <- terra::values(terra::rast(f)[[1:20]]))[["elapsed"]]
  message(sprintf("terra : 20 days read in %.1f s  (= %.0f s per 365 days)", t, t * 365 / 20))
}

# Merge two regional products. In the overlap, use the mean of the two.
merge_products <- function(a, b) {
  stats::setNames(lapply(names(a), function(n)
    terra::mosaic(a[[n]], b[[n]], fun = "mean")), names(a))
}
# Sanity check on the SW/NW overlap (are the two regional runs consistent?)
overlap_check <- function(a, b, label) {
  ma <- terra::mean(a); mb <- terra::mean(b)
  e <- terra::intersect(terra::ext(ma), terra::ext(mb))
  if (is.null(e)) return(NULL)
  a2 <- terra::crop(ma, e); b2 <- terra::crop(mb, e)
  if (!terra::compareGeom(a2, b2, stopOnError = FALSE)) b2 <- terra::resample(b2, a2)
  both <- !is.na(a2) & !is.na(b2)
  d <- terra::mask(a2 - b2, both, maskvalues = FALSE)
  data.frame(what = label,
             overlap_cells = terra::global(both, "sum", na.rm = TRUE)[1, 1],
             mean_diff_SW_minus_NW = terra::global(d, "mean", na.rm = TRUE)[1, 1],
             mean_abs_diff = terra::global(abs(d), "mean", na.rm = TRUE)[1, 1])
}

# ------------------------------ PRODUCTS -------------------------------------
loca_product <- function(scen, years)
  process_product(load_stack(loca_files("tasmax", scen)),
                  load_stack(loca_files("tasmin", scen)), years)

climava_region <- function(scen, years, reg) {          # reg: "s" (SW) or "n" (NW)
  if (cfg$reader == "NCDF4") {
    if (!requireNamespace("ncdf4", quietly = TRUE)) {
      message("package ncdf4 not installed -> slow terra reader.  Fix: install.packages('ncdf4')")
    } else {
      out <- tryCatch(climava_nc_region(scen, years, reg), error = function(e) {
        message("ncdf4 reader failed: ", conditionMessage(e), "\n -> falling back to the slow terra reader")
        NULL })
      if (!is.null(out)) return(out)
    }
  }
  tx <- load_stack(climava_files("tasmax", scen, reg))
  tn <- load_stack(climava_files("tasmin", scen, reg))
  if (cfg$tiled) process_product_tiled(tx, tn, years) else process_product(tx, tn, years)
}

# Merged ClimAVA = SW + NW, each cached on its own (so they can run as parallel tasks)
climava_product <- function(scen, years) {
  per <- lapply(c(s = "s", n = "n"), function(reg)
    cached(paste0("climava_", reg), scen, years, function() climava_region(scen, years, reg)))
  ov <- overlap_check(per$s[[1]], per$n[[1]], paste("ClimAVA", scen, names(cfg$thresholds)[1]))
  if (!is.null(ov)) utils::write.csv(ov, file.path(cfg$out, sprintf("climava_overlap_check_%s.csv", scen)),
                                     row.names = FALSE)
  merge_products(per$s, per$n)
}

prism_product <- function(years) {
  tx <- prism_files("tasmax"); tn <- prism_files("tasmin")
  stopifnot(length(tx) > 0, identical(sort(names(tx)), sort(names(tn))))
  per <- lapply(names(tx), function(reg)
    process_product(load_stack(tx[[reg]]), load_stack(tn[[reg]]), years))
  Reduce(merge_products, per)
}

# Cache annual products to disk so plotting can be re-run without recomputing
cached <- function(prod, scen, years, fn) {
  nms <- c(names(cfg$thresholds), "tmax_ms", "tmin_ms")
  f <- stats::setNames(file.path(cfg$out, "cache",
                                 sprintf("%s_%s_%s.tif", prod, scen, nms)), nms)
  if (all(file.exists(f))) {
    return(lapply(f, function(x) { r <- terra::rast(x); names(r) <- years; r }))
  }
  if (cfg$mode == "plot" && prod != "climava") stop("cache missing for ", prod, " ", scen, " - run the processing tasks first")
  res <- fn()
  for (n in nms) terra::writeRaster(res[[n]], f[[n]], overwrite = TRUE)
  res
}

# ------------------------------ PLOTTING -------------------------------------
FIGFMT <- strsplit(Sys.getenv("AGU_FORMATS", "png,pdf"), ",")[[1]]   # png = 700 dpi, pdf = vector
open_dev <- function(base, fmt, w, h) {
  if (fmt == "png") {
    grDevices::png(paste0(base, ".png"), width = w, height = h, units = "in", res = 700,
                   pointsize = 24, family = "sans",
                   type = if (isTRUE(capabilities("cairo"))) "cairo" else "Xlib")
  } else {
    grDevices::pdf(paste0(base, ".pdf"), width = w, height = h, pointsize = 24, family = "Helvetica")
  }
}
col_seq  <- grDevices::hcl.colors(100, "YlGnBu", rev = TRUE)
col_div  <- grDevices::hcl.colors(100, "RdBu")            # low = red, high = blue
col_temp <- rev(grDevices::hcl.colors(100, "RdBu"))       # high = red
col_elev <- grDevices::hcl.colors(100, "Terrain 2")
MAR      <- c(0.3, 0.3, 3.5, 5.0)   # bottom, left, top (2-line title), right (legend): tight
CEX_MAIN <- 1.25                    # panel title = 30 pt (bold)
TITLE_SM <- 1.05                   
TITLE_XS <- 0.85                    
LEG_CEX  <- 0.85                    
SCRIPT_VERSION <- "figs-v6 (DEM_WEST elevation analysis + Fig11 bands, compact Fig7 legend, 700 dpi)"

fmt <- function(x, d = 1) formatC(x, format = "f", digits = d)
sym_lim <- function(r, q = 0.98) {
  v <- abs(terra::values(r, na.rm = TRUE)); max(1e-6, stats::quantile(v, q, na.rm = TRUE))
}
sym_lim_all <- function(rs, q = 0.98) max(sapply(rs, sym_lim, q = q))

pan <- function(r, title, range = NULL, col = col_seq, unit = "", cex = NULL)
  list(r = r, title = title, range = range, col = col, unit = unit, cex = cex)
dv <- function(r, title, lim = NULL, unit = "days/yr", col = col_div, cex = NULL) {
  if (is.null(lim)) lim <- sym_lim(r)
  pan(r, title, c(-lim, lim), col, unit, cex)
}


SHP_DIR <- "/uufs/chpc.utah.edu/common/home/u6055107/Documents/shp"
BORDERS <- local({
  f <- c(sw = file.path(SHP_DIR, "sw_map.shp"), nw = file.path(SHP_DIR, "nw_map.shp"))
  f <- f[file.exists(f)]
  if (!length(f)) message("No SW/NW shapefiles found in ", SHP_DIR, "; outlines skipped.")
  lapply(f, function(x) {
    v <- terra::vect(x)
    if (nzchar(terra::crs(v))) v <- terra::project(v, "EPSG:4326")
    v
  })
})


draw_map <- function(p) {
  styled <- tryCatch({
    terra::plot(p$r, main = "", range = p$range, col = p$col, axes = FALSE, mar = MAR,
                plg = list(cex = 1, title = p$unit, title.cex = 1))
    TRUE
  }, error = function(e) FALSE)
  if (!styled) {
    terra::plot(p$r, main = p$title, range = p$range, col = p$col)
    return(invisible())
  }
  graphics::par(mar = MAR)
  graphics::title(main = p$title, cex.main = if (is.null(p$cex)) CEX_MAIN else p$cex, font.main = 2, line = 0.6)
  if (requireNamespace("maps", quietly = TRUE))
    maps::map("state", add = TRUE, col = "grey60", lwd = 0.7)      # light state lines
  for (v in BORDERS) terra::lines(v, col = "grey10", lwd = 1.3)    # thin SW / NW outlines
  invisible()
}
plot_panels <- function(file, panels, nr, nc) {
  base <- sub("\\.png$", "", file)
  for (fmt in FIGFMT) {
    open_dev(base, fmt, nc * cfg$panel_w, nr * cfg$panel_h)
    tryCatch({
      graphics::par(mfrow = c(nr, nc), mar = MAR, oma = c(0, 0, 0, 0))
      for (p in panels) draw_map(p)
    }, finally = grDevices::dev.off())
  }
}



col_p <- "#000000"; col_l <- "#0072B2"; col_c <- "#D55E00"      # PRISM, LOCA2, ClimAVA
cellvals <- function(x) { v <- terra::values(x)[, 1]; v[!is.na(v)] }

ax_titles <- function(xlab = NULL, ylab = NULL, xlabs = NULL, ylabs = NULL, gap = 1.0) {
  op <- graphics::par(c("mai", "mar", "mgp", "cex.axis"))
  li <- op$mai[1] / op$mar[1]                                   # inches per margin line
  if (!is.null(ylab)) {
    yl <- if (is.null(ylabs)) format(graphics::axTicks(2)) else ylabs
    w <- max(graphics::strwidth(yl, units = "inches", cex = op$cex.axis))
    graphics::title(ylab = ylab, line = op$mgp[2] + w / li + gap)
  }
  if (!is.null(xlab)) {
    xl <- if (is.null(xlabs)) format(graphics::axTicks(1)) else xlabs
    h <- max(graphics::strheight(xl, units = "inches", cex = op$cex.axis))
    graphics::title(xlab = xlab, line = op$mgp[2] + h / li + gap)
  }
  invisible()
}
chart_png <- function(file, nc, fn, width = max(nc, 3) * cfg$panel_w) {   # single panel still 22.5 in wide
  base <- sub("\\.png$", "", file)
  for (fmt in FIGFMT) {
    open_dev(base, fmt, width, cfg$chart_h)
    tryCatch({
      graphics::par(mfrow = c(1, nc), mar = c(4.5, 4.0, 3, 0.4), mgp = c(4.2, 0.7, 0),
                    cex.axis = 1, cex.lab = 1.1, cex.main = 1.25, las = 1)
      fn()
    }, finally = grDevices::dev.off())
  }
}

# ------------------------------- MAIN ----------------------------------------
main <- function() {
  message("SCRIPT VERSION: ", SCRIPT_VERSION)
  H <- cfg$hist; Fy <- cfg$fut
  periods <- list(mid = cfg$mid, late = cfg$late)
  FIG <- file.path(cfg$out, "figs")
  
  if (cfg$task == "bench") { bench_read(); return(invisible()) }
  if (nzchar(cfg$task)) {                              # single processing task, then exit
    pr <- strsplit(cfg$task, ":")[[1]]; sc <- pr[2]; yrs <- if (sc == "historical") H else Fy
    cached(pr[1], sc, yrs, function() switch(pr[1],
                                             prism   = prism_product(yrs),
                                             loca    = loca_product(sc, yrs),
                                             climava = climava_product(sc, yrs),
                                             climava_s = climava_region(sc, yrs, "s"),
                                             climava_n = climava_region(sc, yrs, "n"),
                                             stop("unknown product ", pr[1])))
    message("TASK DONE: ", cfg$task)
    return(invisible())
  }
  
  message("== historical ==")
  prism_h <- cached("prism",  "historical", H, function() prism_product(H))
  loca_h  <- cached("loca",   "historical", H, function() loca_product("historical", H))
  clim_h  <- cached("climava","historical", H, function() climava_product("historical", H))
  
  template <- loca_h$sugar[[1]]                     # common grid = LOCA2 (coarsest)
  to_grid  <- function(r) terra::resample(r, template, method = "average")
  on_grid  <- function(l) lapply(l, to_grid)
  prism_h <- on_grid(prism_h); clim_h <- on_grid(clim_h)
  
  fut <- list()
  for (s in cfg$scen) {
    message("== ", s, " ==")
    fut[[s]] <- list(
      loca    = cached("loca",    s, Fy, function() loca_product(s, Fy)),
      climava = on_grid(cached("climava", s, Fy, function() climava_product(s, Fy))))
  }
  
  # ---- helpers ---------------------------------------------------------------
  mean_p  <- function(r, yrs) terra::mean(r[[as.character(yrs)]])
  g1      <- function(x) terra::global(x, "mean", na.rm = TRUE)[1, 1]
  valid   <- function(...) Reduce(`&`, lapply(list(...), function(x) !is.na(x)))
  mask_to <- function(r, m) terra::mask(r, m, maskvalues = FALSE)
  cellstat <- function(a, ref) {                    # MBE, RMSE, spatial correlation
    m <- valid(a, ref); a <- mask_to(a, m); ref <- mask_to(ref, m); d <- a - ref
    c(mbe = g1(d), rmse = sqrt(g1(d^2)),
      r = stats::cor(terra::values(a)[, 1], terra::values(ref)[, 1], use = "complete.obs"))
  }
  failed <- character()
  safe <- function(label, expr)
    tryCatch(expr, error = function(e) {
      failed <<- c(failed, label)
      message("!! ", label, " FAILED: ", conditionMessage(e)) })
  
  # ---- optional DEM (objective 5) -------------------------------------------
  cls_lab <- c("<1500 m", "1500-2500 m", ">2500 m")
  cls_lab_plot <- c("<1500", "1500-\n2500", ">2500")   # short labels for the bar charts
  el <- NULL; cls <- NULL
  if (nzchar(cfg$elev) && file.exists(cfg$elev)) {
    dem <- terra::rast(cfg$elev)[[1]]
    el  <- if (isTRUE(terra::is.lonlat(dem))) terra::resample(fix_lon(dem), template, method = "average")
    else terra::project(dem, template, method = "average")          # projected DEM -> model grid
    el[el < -500] <- NA                                                    # nodata / ocean fill
    mn <- terra::global(el, "min", na.rm = TRUE)[1, 1]; mx <- terra::global(el, "max", na.rm = TRUE)[1, 1]
    message(sprintf("DEM on the model grid: %.0f to %.0f m  (file: %s)", mn, mx, basename(cfg$elev)))
    if (is.finite(mx) && mx > 5000) warning("DEM maximum > 5000 m: is the DEM in feet? The western U.S. peaks near 4400 m.")
    cls <- terra::classify(el, cbind(c(-Inf, 1500, 2500), c(1500, 2500, Inf), 1:3),
                           include.lowest = TRUE, right = FALSE)
  } else message("No DEM found (set AGU_DEM=/path/dem.tif): elevation objective skipped.")
  by_class <- function(lst, cls) {
    d <- data.frame(cls = terra::values(cls)[, 1],
                    do.call(cbind, lapply(lst, function(x) terra::values(x)[, 1])))
    d <- d[!is.na(d$cls), , drop = FALSE]
    ag <- stats::aggregate(d[, -1, drop = FALSE], by = list(cls = d$cls),
                           FUN = mean, na.rm = TRUE)
    ag$n_cells <- as.integer(table(factor(d$cls[!is.na(d[[2]])], levels = ag$cls)))   # cells with data
    ag$class <- cls_lab[ag$cls]
    ag
  }
  
  stats_hist <- list(); stats_fut <- list(); stats_trend <- list(); stats_ts <- list()
  stats_elev_hist <- list(); stats_elev_fut <- list(); stats_elev_bands <- list()
  
  for (thr in names(cfg$thresholds)) {
    message("== figures and statistics: ", thr, " ==")
    P <- prism_h[[thr]]; L <- loca_h[[thr]]; C <- clim_h[[thr]]
    
    # ---------------- Objectives 1 and 2: historical evaluation vs PRISM -----
    dom <- valid(P[[1]], L[[1]], C[[1]])       
    message("PRISM coverage of the LOCA2 domain: ",
            fmt(100 * terra::global(dom, "sum", na.rm = TRUE)[1, 1] /
                  terra::global(!is.na(L[[1]]), "sum", na.rm = TRUE)[1, 1], 0), "%")
    Pm <- mask_to(mean_p(P, H), dom); Lm <- mask_to(mean_p(L, H), dom); Cm <- mask_to(mean_p(C, H), dom)
    Psd <- terra::stdev(mask_to(P[[as.character(H)]], dom))
    Lsd <- terra::stdev(mask_to(L[[as.character(H)]], dom))
    Csd <- terra::stdev(mask_to(C[[as.character(H)]], dom))
    sL <- cellstat(Lm, Pm); sC <- cellstat(Cm, Pm)
    stats_hist[[length(stats_hist) + 1]] <- data.frame(
      threshold = thr, product = c("PRISM", "LOCA2", "ClimAVA"),
      mean_sap_days = c(g1(Pm), g1(Lm), g1(Cm)),
      interannual_sd = c(g1(Psd), g1(Lsd), g1(Csd)),
      mbe = c(NA, sL[["mbe"]], sC[["mbe"]]), rmse = c(NA, sL[["rmse"]], sC[["rmse"]]),
      spatial_r = c(NA, sL[["r"]], sC[["r"]]))
    
    safe("Fig2", {
      rng <- c(0, max(terra::global(c(Pm, Lm, Cm), "max", na.rm = TRUE)[, 1]))
      plot_panels(file.path(FIG, sprintf("Fig2_historical_sapdays_%s.png", thr)),
                  list(pan(Pm, "PRISM", rng, col_seq, "days/yr"),
                       pan(Lm, "LOCA2", rng, col_seq, "days/yr"),
                       pan(Cm, "ClimAVA", rng, col_seq, "days/yr")), 1, 3)
    })
    safe("Fig3", {
      bL <- Lm - Pm; bC <- Cm - Pm; lim <- sym_lim_all(list(bL, bC))
      plot_panels(file.path(FIG, sprintf("Fig3_historical_bias_%s.png", thr)),
                  list(dv(bL, sprintf("LOCA2 - PRISM\nMBE %s | RMSE %s | r %s",
                                      fmt(sL[["mbe"]]), fmt(sL[["rmse"]]), fmt(sL[["r"]], 2)), lim, cex = TITLE_XS),
                       dv(bC, sprintf("ClimAVA - PRISM\nMBE %s | RMSE %s | r %s",
                                      fmt(sC[["mbe"]]), fmt(sC[["rmse"]]), fmt(sC[["r"]], 2)), lim, cex = TITLE_XS)), 1, 2)
    })
    safe("FigS_variability", {
      rng <- c(0, max(terra::global(c(Psd, Lsd, Csd), "max", na.rm = TRUE)[, 1]))
      plot_panels(file.path(FIG, sprintf("FigS_historical_interannual_sd_%s.png", thr)),
                  list(pan(Psd, "PRISM", rng, col_seq, "SD (d)"),
                       pan(Lsd, "LOCA2", rng, col_seq, "SD (d)"),
                       pan(Csd, "ClimAVA", rng, col_seq, "SD (d)")), 1, 3)
    })
    
  
    if (!is.null(cls)) {
      eh <- by_class(list(prism = Pm, loca2 = Lm, climava = Cm,
                          bias_loca2 = Lm - Pm, bias_climava = Cm - Pm), cls)
      stats_elev_hist[[length(stats_elev_hist) + 1]] <-
        data.frame(threshold = thr, eh, check.names = FALSE)
    }
    
    # ---------------- Objectives 3 and 4: future change, method difference ---
    R <- list(); TR <- list()
    TS <- list()
    PS <- data.frame(year = H, prism = terra::global(mask_to(P[[as.character(H)]], dom),
                                                     "mean", na.rm = TRUE)[, 1])
    for (s in cfg$scen) {
      allL <- c(L, fut[[s]]$loca[[thr]]); allC <- c(C, fut[[s]]$climava[[thr]])
      dom2 <- valid(allL[[1]], allC[[1]])         # cells present in LOCA2 and ClimAVA
      Lh <- mask_to(mean_p(allL, H), dom2); Ch <- mask_to(mean_p(allC, H), dom2)
      R[[s]] <- list()
      TS[[s]] <- data.frame(
        year = as.integer(names(allL)),
        loca2 = terra::global(mask_to(allL, dom2), "mean", na.rm = TRUE)[, 1],
        climava = terra::global(mask_to(allC, dom2), "mean", na.rm = TRUE)[, 1])
      for (pn in names(periods)) {
        yrs <- periods[[pn]]
        fL <- mask_to(mean_p(allL, yrs), dom2); fC <- mask_to(mean_p(allC, yrs), dom2)
        chL <- fL - Lh; chC <- fC - Ch
        dF <- fL - fC                             # LOCA2 - ClimAVA, future sap days
        dCh <- chL - chC                          # LOCA2 - ClimAVA, projected change
        R[[s]][[pn]] <- list(fL = fL, fC = fC, chL = chL, chC = chC, dF = dF, dCh = dCh)
        st <- cellstat(fL, fC)
        stats_fut[[length(stats_fut) + 1]] <- data.frame(
          threshold = thr, scenario = s, period = pn, years = paste(range(yrs), collapse = "-"),
          mean_sap_loca2 = g1(fL), mean_sap_climava = g1(fC),
          mean_change_loca2 = g1(chL), mean_change_climava = g1(chC),
          mean_diff_loca2_minus_climava = g1(dF), rmse_diff = st[["rmse"]],
          spatial_r_future_sapdays = st[["r"]],
          pct_cells_absdiff_gt10 = 100 * g1(abs(dF) > 10),
          mean_change_diff = g1(dCh))
        if (!is.null(cls)) {
          bc <- by_class(list(future_loca2 = fL, future_climava = fC, change_loca2 = chL,
                              change_climava = chC, diff_loca2_minus_climava = dF,
                              abs_diff = abs(dF)), cls)
          stats_elev_fut[[length(stats_elev_fut) + 1]] <-
            data.frame(threshold = thr, scenario = s, period = pn, bc, check.names = FALSE)
        }
      }
      
      aL <- mask_to(allL[[as.character(cfg$trend)]], dom2)
      aC <- mask_to(allC[[as.character(cfg$trend)]], dom2)
      tL <- mapler::sens_slope_rast(aL, cores = cfg$cores)
      tC <- mapler::sens_slope_rast(aC, cores = cfg$cores)
      slL <- tL$estimates * 10; slC <- tC$estimates * 10         # days per decade
      sigL <- tL$p.value < 0.05; sigC <- tC$p.value < 0.05
      TR[[s]] <- list(slL = slL, slC = slC)
      stats_trend[[length(stats_trend) + 1]] <- data.frame(
        threshold = thr, scenario = s,
        mean_slope_loca2 = g1(slL), mean_slope_climava = g1(slC),
        mean_slope_diff = g1(slL - slC),
        pct_both_significant = 100 * g1(sigL & sigC),
        pct_significant_in_one_only = 100 * g1(sigL != sigC))
    }
    
    safe("Fig4", {                                # SSP585 late-century change
      r <- R[["ssp585"]]$late; lim <- sym_lim_all(list(r$chL, r$chC))
      plot_panels(file.path(FIG, sprintf("Fig4_future_change_ssp585_%s.png", thr)),
                  list(dv(r$chL, sprintf("LOCA2\nmean change %s", fmt(g1(r$chL))), lim, cex = TITLE_XS),
                       dv(r$chC, sprintf("ClimAVA\nmean change %s", fmt(g1(r$chC))), lim, cex = TITLE_XS)), 1, 2)
    })
    safe("FigS4", {                               # all SSPs and both periods, per product
      allch <- list()
      for (s_ in names(R)) for (pn_ in names(R[[s_]]))
        allch <- c(allch, list(R[[s_]][[pn_]]$chL, R[[s_]][[pn_]]$chC))
      lim <- sym_lim_all(allch)
      for (prod in c("chL", "chC")) {
        pl <- list()
        for (pn in names(periods)) for (s in cfg$scen)
          pl[[length(pl) + 1]] <- dv(R[[s]][[pn]][[prod]],
                                     sprintf("%s %s\n%s-%s", ifelse(prod == "chL", "LOCA2", "ClimAVA"),
                                             toupper(s), min(periods[[pn]]), max(periods[[pn]])), lim, cex = TITLE_SM)
        plot_panels(file.path(FIG, sprintf("FigS4_change_all_%s_%s.png",
                                           ifelse(prod == "chL", "loca2", "climava"), thr)),
                    pl, 2, length(cfg$scen))
      }
    })
    safe("Fig5", {                                # MAIN FIGURE
      r <- R[["ssp585"]]$late
      rng <- c(0, max(terra::global(c(r$fL, r$fC), "max", na.rm = TRUE)[, 1]))
      st <- cellstat(r$fL, r$fC)
      plot_panels(file.path(FIG, sprintf("Fig5_MAIN_method_difference_ssp585_%s.png", thr)),
                  list(pan(r$fL, sprintf("LOCA2 (%s-%s)", min(cfg$late), max(cfg$late)), rng, col_seq, "days/yr"),
                       pan(r$fC, sprintf("ClimAVA (%s-%s)", min(cfg$late), max(cfg$late)), rng, col_seq, "days/yr"),
                       dv(r$dF, sprintf("LOCA2 - ClimAVA\nMean %s | RMSE %s", fmt(g1(r$dF)), fmt(st[["rmse"]])))), 1, 3)
    })
    safe("Fig5S", {                               # method difference, all SSPs and periods
      lim <- sym_lim_all(unlist(lapply(R, function(x) lapply(x, function(y) y$dF)), recursive = FALSE))
      pl <- list()
      for (pn in names(periods)) for (s in cfg$scen)
        pl[[length(pl) + 1]] <- dv(R[[s]][[pn]]$dF, sprintf("LOCA2 - ClimAVA\n%s %s-%s",
                                                            toupper(s), min(periods[[pn]]), max(periods[[pn]])), lim, cex = TITLE_XS)
      plot_panels(file.path(FIG, sprintf("Fig5S_method_difference_all_%s.png", thr)),
                  pl, 2, length(cfg$scen))
      lim2 <- sym_lim_all(unlist(lapply(R, function(x) lapply(x, function(y) y$dCh)), recursive = FALSE))
      pl <- list()
      for (pn in names(periods)) for (s in cfg$scen)
        pl[[length(pl) + 1]] <- dv(R[[s]][[pn]]$dCh, sprintf("Change: LOCA2 - ClimAVA\n%s %s-%s",
                                                             toupper(s), min(periods[[pn]]), max(periods[[pn]])), lim2, cex = TITLE_XS)
      plot_panels(file.path(FIG, sprintf("Fig5S_change_difference_all_%s.png", thr)),
                  pl, 2, length(cfg$scen))
    })
    safe("FigS_trend", {
      lim <- sym_lim_all(unlist(lapply(TR, function(x) list(x$slL, x$slC)), recursive = FALSE))
      pl <- list()
      for (s in cfg$scen)
        pl <- c(pl, list(dv(TR[[s]]$slL, paste0("LOCA2 ", toupper(s), "\ntrend"), lim, "days/dec"),
                         dv(TR[[s]]$slC, paste0("ClimAVA ", toupper(s), "\ntrend"), lim, "days/dec"),
                         dv(TR[[s]]$slL - TR[[s]]$slC, paste0("LOCA2 - ClimAVA\n", toupper(s)),
                            NULL, "days/dec")))
      plot_panels(file.path(FIG, sprintf("FigS_trend_%s.png", thr)), pl, length(cfg$scen), 3)
    })
    
    
    # ---------------- extra chart types for the poster ------------------------
    stats_ts[[length(stats_ts) + 1]] <- rbind(
      data.frame(threshold = thr, scenario = "historical_PRISM", year = PS$year,
                 prism = PS$prism, loca2 = NA_real_, climava = NA_real_),
      do.call(rbind, lapply(names(TS), function(s_)
        data.frame(threshold = thr, scenario = s_, year = TS[[s_]]$year,
                   prism = NA_real_, loca2 = TS[[s_]]$loca2, climava = TS[[s_]]$climava))))
    per_lab <- sapply(periods, function(y) sprintf("%s-%s", min(y), max(y)))
    
    
    safe("Fig8_distributions", chart_png(
      file.path(FIG, sprintf("Fig8_distributions_boxplots_%s.png", thr)), 3, function() {
        dens <- list(PRISM = stats::density(cellvals(Pm), from = 0),
                     LOCA2 = stats::density(cellvals(Lm), from = 0),
                     ClimAVA = stats::density(cellvals(Cm), from = 0))
        plot(NA, xlim = c(0, max(sapply(dens, function(d) max(d$x)))),
             ylim = c(0, max(sapply(dens, function(d) max(d$y)))),
             xlab = "", ylab = "", main = "(a) Historical")
        ax_titles("Mean annual sap days", "Density")
        for (i in 1:3) graphics::lines(dens[[i]], col = c(col_p, col_l, col_c)[i], lwd = 7,
                                       lty = c(1, 1, 2)[i])
        graphics::legend("topright", legend = names(dens), col = c(col_p, col_l, col_c),
                         lwd = 7, lty = c(1, 1, 2), bty = "n", cex = 1)
        graphics::boxplot(list(LOCA2 = cellvals(Lm - Pm), ClimAVA = cellvals(Cm - Pm)),
                          outline = FALSE, col = c(col_l, col_c), lwd = 3,
                          xlab = "", ylab = "", main = "(b) Historical bias")
        ax_titles("Product (bias vs PRISM)", "Bias (days/yr)", xlabs = c("LOCA2", "ClimAVA"))
        graphics::abline(h = 0, lty = 2, lwd = 4)
        multi <- length(cfg$scen) > 1
        dl <- list(); cl <- c()
        for (s_ in cfg$scen) for (pn_ in names(periods)) {
          lab <- if (multi) paste0(sub("ssp", "", s_), "\n", pn_) else per_lab[[pn_]]   # years if one SSP
          dl[[lab]] <- cellvals(R[[s_]][[pn_]]$dF)
          cl <- c(cl, ifelse(pn_ == "mid", "#9ecae1", "#2171b5"))
        }
        graphics::boxplot(dl, outline = FALSE, col = cl, lwd = 3,
                          xlab = "", ylab = "", main = "(c) Method difference")
        ax_titles(if (multi) "SSP / period" else paste0("Period (", toupper(cfg$scen), ")"),
                  "LOCA2 - ClimAVA (days/yr)", xlabs = names(dl))
        graphics::abline(h = 0, lty = 2, lwd = 4)
        if (multi) graphics::legend("topright", legend = per_lab, fill = c("#9ecae1", "#2171b5"),
                                    bty = "n", cex = 1)
      }))
    
    safe("Fig9_scatter", chart_png(
      file.path(FIG, sprintf("Fig9_scatter_%s.png", thr)), 3, function() {
        sc <- function(x, y, xlab, ylab, main) {
          v <- stats::na.omit(cbind(terra::values(x)[, 1], terra::values(y)[, 1]))
          set.seed(1); if (nrow(v) > 30000) v <- v[sample(nrow(v), 30000), ]
          lim <- range(v)
          ok <- tryCatch({
            graphics::smoothScatter(v[, 1], v[, 2], nbin = 250, nrpoints = 0, xlim = lim, ylim = lim,
                                    xlab = "", ylab = "", main = main,
                                    colramp = grDevices::colorRampPalette(c("white", "#c6dbef", "#2171b5", "#08306b")))
            TRUE }, error = function(e) FALSE)
          if (!ok) plot(v[, 1], v[, 2], pch = 16, cex = 0.4, col = grDevices::adjustcolor("#2171b5", 0.2),
                        xlim = lim, ylim = lim, xlab = "", ylab = "", main = main)
          ax_titles(xlab, ylab)
          graphics::abline(0, 1, lwd = 5, lty = 2)
          graphics::legend("topleft", bty = "n", cex = 1,
                           legend = c(sprintf("r = %s", fmt(stats::cor(v[, 1], v[, 2]), 2)),
                                      sprintf("RMSE = %s", fmt(sqrt(mean((v[, 2] - v[, 1])^2))))))
        }
        sc(Pm, Lm, "PRISM (days/yr)", "LOCA2 (days/yr)", "(a) Historical")
        sc(Pm, Cm, "PRISM (days/yr)", "ClimAVA (days/yr)", "(b) Historical")
        r5 <- R[["ssp585"]]$late
        sc(r5$fL, r5$fC, "LOCA2 (days/yr)", "ClimAVA (days/yr)",
           sprintf("(c) SSP585 %s", per_lab[["late"]]))
      }))
    
    safe("Fig10_summary_bars", chart_png(
      file.path(FIG, sprintf("Fig10_change_summary_%s.png", thr)), 1, function() {
        m <- NULL
        for (s_ in cfg$scen) for (pn_ in names(periods)) {
          col_ <- c(g1(R[[s_]][[pn_]]$chL), g1(R[[s_]][[pn_]]$chC))
          m <- cbind(m, col_); colnames(m)[ncol(m)] <- paste0(toupper(s_), "\n", per_lab[[pn_]])
        }
        rownames(m) <- c("LOCA2", "ClimAVA")
        rr <- range(c(0, m)); pad <- max(abs(rr)) * 0.3
        graphics::barplot(m, beside = TRUE, col = c(col_l, col_c), border = c(col_l, col_c),
                          density = c(NA, 30), angle = c(0, 45), lwd = 3,   # ClimAVA = hatched
                          ylim = c(rr[1] - pad * 0.2, rr[2] + pad), ylab = "",
                          main = "Domain-mean projected change vs historical")
        ax_titles(ylab = "Mean change in sap days (days/yr)")
        graphics::abline(h = 0, lwd = 3)
        graphics::legend("top", legend = rownames(m), fill = c(col_l, col_c), density = c(NA, 30),
                         angle = c(0, 45), border = c(col_l, col_c), horiz = TRUE, bty = "n", cex = 1)
      }, width = 16))
    
    # ---------------- Objective 5: elevation sensitivity ---------------------
    if (!is.null(cls)) safe("Fig6_elevation", {
      eh_df <- stats_elev_hist[[length(stats_elev_hist)]]
      ef <- Filter(function(x) x$threshold[1] == thr && x$period[1] == "late", stats_elev_fut)
      names(ef) <- sapply(ef, function(x) x$scenario[1])
      chart_png(file.path(FIG, sprintf("Fig6_elevation_%s.png", thr)), 3, function() {
        m1 <- rbind(LOCA2 = eh_df$bias_loca2, ClimAVA = eh_df$bias_climava)
        colnames(m1) <- cls_lab_plot[eh_df$cls]
        graphics::barplot(m1, beside = TRUE, col = c(col_l, col_c), border = c(col_l, col_c),
                          density = c(NA, 30), angle = c(0, 45), lwd = 3, xlab = "Elevation (m)",
                          ylab = "Bias vs PRISM (days/yr)", main = "(a) Historical bias")
        graphics::abline(h = 0, lwd = 3)
        graphics::legend("topleft", legend = c("LOCA2", "ClimAVA"), fill = c(col_l, col_c),
                         density = c(NA, 30), angle = c(0, 45), border = c(col_l, col_c), bty = "n", cex = 1)
        e5 <- ef[["ssp585"]]
        m2 <- rbind(LOCA2 = e5$change_loca2, ClimAVA = e5$change_climava); colnames(m2) <- cls_lab_plot[e5$cls]
        graphics::barplot(m2, beside = TRUE, col = c(col_l, col_c), border = c(col_l, col_c),
                          density = c(NA, 30), angle = c(0, 45), lwd = 3, xlab = "Elevation (m)",
                          ylab = "Change in sap days (days/yr)",
                          main = sprintf("(b) SSP585 change %s", per_lab[["late"]]))
        graphics::abline(h = 0, lwd = 3)
        m3 <- do.call(rbind, lapply(cfg$scen, function(s_) ef[[s_]]$diff_loca2_minus_climava))
        rownames(m3) <- toupper(cfg$scen); colnames(m3) <- cls_lab_plot[ef[[1]]$cls]
        k <- nrow(m3); cc3 <- c("#08306b", "#2171b5", "#6baed6")[seq_len(k)]
        graphics::barplot(m3, beside = TRUE, col = cc3, border = cc3,
                          density = c(NA, 30, 30)[seq_len(k)], angle = c(0, 45, 135)[seq_len(k)], lwd = 3,
                          xlab = "Elevation (m)", ylab = "LOCA2 - ClimAVA (days/yr)",
                          main = "(c) Method difference")
        graphics::abline(h = 0, lwd = 3)
        graphics::legend("topleft", legend = rownames(m3), fill = cc3, density = c(NA, 30, 30)[seq_len(k)],
                         angle = c(0, 45, 135)[seq_len(k)], border = cc3, bty = "n", cex = 1)
      }, width = 3 * cfg$panel_w)
    })
    
    # ---------------- Fig11: method difference by 500 m elevation band --------
    
    # ---------------- Combined Fig7 + Fig11(a) -------------------------------
    
    safe("Fig7_timeseries_elevation_difference", {
      
      # ---- Prepare elevation-band data (Fig11a) -------------------------------
      has_elev <- !is.null(el)
      
      if (has_elev) {
        
        r5 <- R[["ssp585"]]$late
        
        brk <- c(0, 500, 1000, 1500, 2000, 2500,
                 3000, 3500, Inf)
        
        blab <- c("<500", "500-\n1000", "1000-\n1500",
                  "1500-\n2000", "2000-\n2500",
                  "2500-\n3000", "3000-\n3500", ">3500")
        
        dd <- data.frame(
          band = cut(terra::values(el)[, 1],
                     brk, labels = FALSE, right = FALSE),
          dF  = terra::values(r5$dF)[, 1],
          fL  = terra::values(r5$fL)[, 1],
          fC  = terra::values(r5$fC)[, 1],
          chL = terra::values(r5$chL)[, 1],
          chC = terra::values(r5$chC)[, 1]
        )
        
        dd <- dd[!is.na(dd$band) & !is.na(dd$dF), , drop = FALSE]
        
        keepb <- as.integer(
          names(which(table(dd$band) >= 30))
        )
        
        dd <- dd[dd$band %in% keepb, , drop = FALSE]
        
        bl <- blab[keepb]
        
        if (length(keepb) == 0) {
          stop("No elevation bands have at least 30 valid cells.")
        }
        
        # Save elevation-band statistics
        tab <- do.call(rbind, lapply(keepb, function(b) {
          
          x <- dd[dd$band == b, ]
          
          data.frame(
            threshold = thr,
            scenario = "ssp585",
            period = "late",
            band_m = gsub("\n", "", blab[b]),
            n_cells = nrow(x),
            mean_future_loca2 = mean(x$fL),
            mean_future_climava = mean(x$fC),
            mean_change_loca2 = mean(x$chL),
            mean_change_climava = mean(x$chC),
            mean_diff_loca2_minus_climava = mean(x$dF),
            rmse_diff = sqrt(mean(x$dF^2))
          )
        }))
        
        stats_elev_bands[[length(stats_elev_bands) + 1]] <- tab
        
        fb <- factor(dd$band, levels = keepb)
      }
      
      # ---- Number of panels ----------------------------------------------------
      n_scen <- length(cfg$scen)
      n_panels <- n_scen + as.integer(has_elev)
      
      # ---- Common time-series settings ----------------------------------------
      ylim <- range(
        c(PS$prism,
          unlist(lapply(TS, function(d) c(d$loca2, d$climava)))),
        na.rm = TRUE
      )
      
      smooth <- function(v) {
        w <- min(11, length(v))
        if (w < 3) {
          rep(NA_real_, length(v))
        } else {
          as.numeric(stats::filter(v, rep(1 / w, w), sides = 2))
        }
      }
      
      # ---- Draw combined figure -----------------------------------------------
      chart_png(
        file.path(FIG, sprintf(
          "Fig7_combined_timeseries_elevation_%s.png", thr
        )),
        n_panels,
        function() {
          
          # Panel 1 ... n: Fig7 time series for each SSP
          for (i in seq_along(cfg$scen)) {
            
            s_ <- cfg$scen[i]
            d <- TS[[s_]]
            
            plot(
              NA,
              xlim = range(c(d$year, PS$year)),
              ylim = ylim,
              xlab = "",
              ylab = "",
              main = ""
            )
            
            graphics::title(
              main = sprintf("(%s) Domain-mean sap days", letters[i], toupper(s_)),
              cex.main = TITLE_XS
            )
            
            graphics::title(
              xlab = "Year",
              cex.lab = 0.70,
              line = 2.2
            )
            
            graphics::title(
              ylab = "Mean sap days (days/yr)",
              cex.lab = 0.70,
              line = 2.2
            )
            
            # Annual values
            graphics::lines(
              d$year, d$loca2,
              col = grDevices::adjustcolor(col_l, 0.35),
              lwd = 2
            )
            
            graphics::lines(
              d$year, d$climava,
              col = grDevices::adjustcolor(col_c, 0.35),
              lwd = 2
            )
            
            # 11-year running means
            sl <- smooth(d$loca2)
            sc_ <- smooth(d$climava)
            
            graphics::lines(
              d$year, sl,
              col = col_l, lwd = 5, lty = 1
            )
            
            graphics::lines(
              d$year, sc_,
              col = col_c, lwd = 5, lty = 2
            )
            
            ix <- which(!is.na(sl) & d$year %% 10 == 0)
            
            graphics::points(
              d$year[ix], sl[ix],
              pch = 16, cex = 1.4, col = col_l
            )
            
            graphics::points(
              d$year[ix], sc_[ix],
              pch = 17, cex = 1.4, col = col_c
            )
            
            # Historical PRISM
            graphics::lines(
              PS$year, PS$prism,
              col = col_p, lwd = 4
            )
            
            ip <- which(PS$year %% 5 == 0)
            
            graphics::points(
              PS$year[ip], PS$prism[ip],
              pch = 15, cex = 1.4, col = col_p
            )
            
            # Legend only in the first time-series panel
            if (i == 1) {
              
              graphics::legend(
                "topright",
                legend = c(
                  "PRISM",
                  "LOCA2 (11-yr mean)",
                  "ClimAVA (11-yr mean)",
                  "LOCA2 (annual)",
                  "ClimAVA (annual)"
                ),
                col = c(
                  col_p,
                  col_l,
                  col_c,
                  grDevices::adjustcolor(col_l, 0.35),
                  grDevices::adjustcolor(col_c, 0.35)
                ),
                lwd = c(4, 4, 4, 2, 2),
                lty = c(1, 1, 2, 1, 1),
                pch = c(15, 16, 17, NA, NA),
                pt.cex = 0.8,
                bty = "n",
                cex = 0.65,
                ncol = 2,
                seg.len = 1.6,
                y.intersp = 0.85,
                x.intersp = 0.6,
                inset = c(0.01, 0.02)
              )
            }
          }
          
          # Last panel: Fig11(a), elevation-band method difference
          if (has_elev) {
            
            graphics::boxplot(
              split(dd$dF, fb),
              names = FALSE,
              outline = FALSE,
              col = "#9ecae1",
              lwd = 3,
              xlab = "",
              ylab = "",
              main = ""
            )
            
            graphics::title(
              main = sprintf( 
                "(%s) LOCA2-ClimAVA difference by elevation band",
                letters[n_panels]
              ),
              cex.main = TITLE_XS
            )
            
            
            graphics::text(
              x = seq_along(bl),
              y = par("usr")[3] - 0.07 * diff(par("usr")[3:4]),
              labels = bl,
              srt = 65,
              adj = 1,
              xpd = TRUE,
              cex = 0.8
            )
            
            graphics::title(
              xlab = "Elevation (m)",
              cex.lab = 0.70,
              line= 2.2
            )
            
            graphics::title(
              ylab = "LOCA2 - ClimAVA (days/yr)",
              cex.lab = 0.70,
              line= 2.2
            )
            
            graphics::abline(
              h = 0,
              lty = 2,
              lwd = 4
            )
          }
        },
        width = max(n_panels, 3) * cfg$panel_w
      )
      
      # ----  Fig11(b) as a separate figure -------------------------------
      if (has_elev) {
        
        mL <- as.numeric(tapply(dd$chL, fb, mean))
        mC <- as.numeric(tapply(dd$chC, fb, mean))
        
        xs <- seq_along(keepb)
        
        chart_png(
          file.path(
            FIG,
            sprintf("Fig11_elevation_projected_change_%s.png", thr)
          ),
          1,
          function() {
            
            plot(
              NA,
              xlim = range(xs),
              ylim = range(c(mL, mC)),
              xaxt = "n",
              xlab = "",
              ylab = "",
              main = "Projected change by elevation band"
            )
            
            graphics::axis(
              1,
              at = xs,
              labels = bl
            )
            
            ax_titles(
              "Elevation band (m)",
              "Change in sap days (days/yr)",
              xlabs = bl
            )
            
            graphics::abline(
              h = 0,
              lty = 3,
              lwd = 3
            )
            
            graphics::lines(
              xs, mL,
              type = "b",
              col = col_l,
              lwd = 7,
              lty = 1,
              pch = 16,
              cex = 2.2
            )
            
            graphics::lines(
              xs, mC,
              type = "b",
              col = col_c,
              lwd = 7,
              lty = 2,
              pch = 17,
              cex = 2.2
            )
            
            graphics::legend(
              "bottomleft",
              legend = c("LOCA2", "ClimAVA"),
              col = c(col_l, col_c),
              lwd = 7,
              lty = c(1, 2),
              pch = c(16, 17),
              pt.cex = 1.6,
              bty = "n",
              cex = 1
            )
          }
        )
      }
    })}
  
  
  # ---- Fig1: study area / elevation classes ----------------------------------
  if (!is.null(el)) safe("Fig1", {
    dom_all <- !is.na(loca_h$sugar[[1]]) & !is.na(clim_h$sugar[[1]])
    plot_panels(file.path(FIG, "Fig1_study_area.png"),
                list(pan(mask_to(el, dom_all), "Study area elevation", NULL, col_elev, "m")), 1, 1)
  })
  
  # ---- tables -------------------------------------------------------------------
  wr <- function(l, f) if (length(l))
    utils::write.csv(do.call(rbind, l), file.path(cfg$out, f), row.names = FALSE)
  wr(stats_hist, "stats_historical.csv"); wr(stats_fut, "stats_future.csv")
  wr(stats_trend, "stats_trend.csv")
  wr(stats_ts, "timeseries_domain_mean.csv")
  wr(stats_elev_hist, "stats_elevation_historical.csv"); wr(stats_elev_fut, "stats_elevation_future.csv")
  wr(stats_elev_bands, "stats_elevation_bands.csv")
  message(if (length(failed)) paste("FIGURES THAT FAILED:", paste(failed, collapse = ", "))
          else "All figures were drawn without errors.")
  ff <- list.files(FIG, pattern = "^(Fig3_historical_bias|Fig4_future_change|Fig5S_).*[.](png|pdf)$", full.names = TRUE)
  if (length(ff)) message("Files written (time): ", paste(basename(ff), format(file.mtime(ff), "%H:%M:%S"), collapse = "; "))
  message("SCRIPT VERSION: ", SCRIPT_VERSION)
  message("Finished. Figures: ", FIG)
}

main()