# data.frame() deparses, repairs and recycles its arguments, which takes longer
# than many of the estimates it stores. This builds the same object from named
# columns that have one common length and carry no names of their own.
.mc_data_frame <- function(...) {
  out <- list(...)
  attributes(out) <- list(
    names = names(out), class = "data.frame",
    row.names = .set_row_names(length(out[[1L]]))
  )
  out
}

# Whether any combination of the codes occurs twice. The codes are positive
# integers without missing values. A numeric key avoids comparing the rows of a
# data frame one by one.
.mc_any_duplicated_codes <- function(...) {
  key <- 0
  for (code in list(...)) {
    if (!length(code)) return(FALSE)
    key <- key * max(code) + (code - 1)
  }
  # Beyond this size neighbouring keys are no longer distinct.
  if (max(key) >= 2^53) return(anyDuplicated(list2DF(list(...))) > 0L)
  anyDuplicated(key) > 0L
}
