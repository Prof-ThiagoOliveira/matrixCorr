# Tirado, Hirsch and Springer (2020), https://doi.org/10.13020/j01t-wq81 (CC0).
prepare_maize <- function(directory, year) {
  read <- function(stem) {
    read.csv(file.path(directory, sprintf("%s_%s.csv", stem, year)),
             check.names = FALSE, fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"))
  }
  check_key <- function(z, fields) stopifnot(!anyNA(z[fields]), !anyDuplicated(z[fields]))
  hand <- read("HandHeight")
  uav <- read("UAVHeight")
  plots <- read("PlotInfo")
  blank <- is.na(plots$PLOT)
  stopifnot(all(is.na(plots[blank, ])))
  plots <- plots[!blank, ]
  for (z in list(hand, uav, plots)) check_key(z, "PLOT")
  check_key(plots, c("PLANTINGDATE", "REPLICATE", "DENSITY", "GENOTYPE"))
  fields <- c("GENOTYPE", "PLANTINGDATE", "REPLICATE", "SEEDSPERROW")
  stopifnot(nrow(plots) == 144L, setequal(plots$PLOT, uav$PLOT), all(plots$PLOT %in% hand$PLOT),
            identical(unname(as.matrix(plots[fields])),
                      unname(as.matrix(uav[match(plots$PLOT, uav$PLOT), fields]))))
  gather <- function(z, pattern, prefix, method) {
    cols <- grep(pattern, names(z), value = TRUE)
    visit <- as.Date(sprintf("%08d", as.integer(sub(prefix, "", cols))), "%m%d%Y")
    out <- data.frame(PLOT = rep(z$PLOT, length(cols)), visit = rep(visit, each = nrow(z)))
    out[[method]] <- unlist(z[cols], use.names = FALSE)
    out[[paste0("has_", method)]] <- TRUE
    check_key(out, c("PLOT", "visit"))
    out
  }
  pairs <- merge(gather(hand, "^Hand_", "^Hand_", "manual"),
                 gather(uav, "^[0-9]{7,8}$", "^$", "uav"), all = TRUE)
  pairs <- merge(merge(pairs, plots, by = "PLOT"),
                 hand[c("PLOT", "PlantsMeasuredperRow")], by = "PLOT")
  reason <- rep("retained", nrow(pairs))
  reason[pairs$PlantsMeasuredperRow != "2" & !is.na(pairs$PlantsMeasuredperRow)] <- "other hand protocol"
  if (year == 2018L) {
    excluded <- pairs$visit == as.Date("2018-05-23") |
      (pairs$visit == as.Date("2018-06-05") & pairs$PLANTINGDATE == 2L)
    reason[excluded] <- "constant manual stratum in manuscript cohort"
  }
  reason[!is.finite(pairs$manual) | !is.finite(pairs$uav)] <- "nonfinite height"
  reason[is.na(pairs$has_manual)] <- "no hand date column"
  reason[is.na(pairs$has_uav)] <- "no UAV date column"
  audit <- as.data.frame(table(visit = pairs$visit, planting = pairs$PLANTINGDATE,
                               replicate = pairs$REPLICATE, density = pairs$DENSITY, reason))
  z <- pairs[reason == "retained", ]
  data <- data.frame(plot_id = z$PLOT, visit = z$visit, planting = z$PLANTINGDATE,
                     block = interaction(z$PLANTINGDATE, z$REPLICATE, sep = "."),
                     density = z$DENSITY, hybrid = z$GENOTYPE, uav = z$uav, manual = z$manual)
  data <- data[order(data$planting, data$visit, data$plot_id), ]
  rownames(data) <- NULL
  check_key(data, c("plot_id", "visit"))
  list(data = data, audit = audit[audit$Freq > 0L, ])
}

# Keep the exact same public inputs and unit labels in all three routes.
read_maize_snapshot <- function(file) {
  data <- read.csv(file)
  data$visit <- as.Date(data$visit)
  data$visit_id <- as.integer(data$visit)
  data$plot_id <- factor(data$plot_id)
  attr(data$uav, "units") <- attr(data$manual, "units") <- "cm"
  data
}
