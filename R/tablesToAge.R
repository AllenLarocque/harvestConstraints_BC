#' Cut yield tables at an age
#'
#' Keeps the rows with `age <= age`, so the THLB and green-up rules read the tables only up to
#' `thlbAge` however far Biomass_yieldTables extends them.
#'
#' @param yieldTablesCumulative data.table with an `age` column.
#' @param age integer. The age to cut at; the tables must reach it.
#' @return A copy of the rows with `age <= age`; other columns untouched.
#' @noRd
tablesToAge <- function(yieldTablesCumulative, age) {
  top <- max(yieldTablesCumulative$age)
  if (top < age)
    stop("The yield tables stop at age ", top, ", before thlbAge (", age, "). ",
         "Make them reach thlbAge (Biomass_yieldTables' maxAge) or lower thlbAge.", call. = FALSE)
  keep <- yieldTablesCumulative$age <= age # not `[age <= age, ]`: data.table would read both as the column
  data.table::copy(yieldTablesCumulative[keep, ])
}
