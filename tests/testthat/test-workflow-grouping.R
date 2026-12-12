test_that("group labels containing the interaction separator retain exact membership", {
  data <- data.frame(
    g = rep(c("δ", "δ\001東京"), each = 4),
    h = rep(c("東京\001w", "w"), each = 4),
    x = rep(1:4, 2), y = c(1, 3, 2, 4, 4, 2, 3, 1)
  )
  fits <- fit_methods(data, methods = "pearson", group_by = c("g", "h"))
  for (first in c(1L, 5L)) {
    key <- as.list(data[first, c("g", "h")])
    rows <- data$g == key$g & data$h == key$h
    expect_identical(extract_fit(fits, "pearson", group = key),
                     pearson_corr(data[rows, c("x", "y")]))
  }
})

test_that("fractional timestamps sharing display labels retain exact membership", {
  data <- data.frame(
    when = as.POSIXct("2024-01-01 12:00:01", tz = "Europe/London") +
      rep(c(.125, .25), each = 4),
    x = rep(1:4, 2), y = c(1, 3, 2, 4, 4, 2, 3, 1)
  )
  fits <- fit_methods(data, methods = "pearson", group_by = "when")
  for (first in c(1L, 5L)) {
    key <- data$when[first]
    rows <- data$when == key
    expect_identical(extract_fit(fits, "pearson", group = list(when = key)),
                     pearson_corr(data[rows, c("x", "y")]))
  }
})

test_that("automatic measurements stay the same across grouping schemes", {
  dat <- data.frame(
    subject = rep(1:4, each = 3),
    time = rep(1:3, times = 4),
    gender = rep(c("F", "M"), each = 6),
    year = rep(2020, 12),
    uav = c(1, 2, 3, 2, 3, 4, 10, 11, 12, 11, 12, 13),
    manual = c(1.2, 2.1, 2.8, 1.5, 2.4, 3.2, 8, 9, 10, 8.5, 9.2, 10.1)
  )
  fits <- fit_methods(
    dat,
    design = list(subject = "subject"),
    methods = "pearson",
    group_by = list(
      overall = character(0),
      gender = "gender",
      time = "time"
    )
  )
  selected <- lapply(attr(fits, "tasks"), `[[`, "vars")
  expect_true(all(vapply(selected, function(vars) identical(vars, selected[[1L]]), logical(1))))
  expect_false("time" %in% selected[[1L]])
  expect_false("subject" %in% selected[[1L]])
  expect_identical(selected[[1L]], c("year", "uav", "manual"))
  overall <- extract_fit(fits, "pearson", grouping = "overall")
  expect_identical(overall, pearson_corr(dat[, c("year", "uav", "manual")]))
  by_time <- extract_fit(fits, "pearson", group = list(time = 1))
  expect_s3_class(by_time, "pearson_corr")
  slice <- dat[dat$time == 1, c("year", "uav", "manual")]
  expect_identical(by_time, pearson_corr(slice))
})

