# performance.R - DESC
# msemodules/msemodules/R/performance.R

# Copyright (c) WMR, 2026.
# Author: Iago MOSQUEIRA <iago.mosqueira@wur.nl>
#
# Distributed under the terms of the EUPL-1.2


globalVariables(c("unit"))

# performanceFLQuants {{{

#' Convert a performance statistics table to FLQuant objects
#'
#' Transforms a performance statistics `data.table`, or an `FLmse`/`FLmses`
#' object, into one or more [FLCore::FLQuant-class] objects organized by
#' management procedure, with statistics in the first (`quant`) dimension and
#' iterations preserved in the `iter` dimension.
#'
#' `performanceFLQuants()` always returns a named list (one `FLQuant` per MP).
#' `performanceFLQuant()` is a convenience wrapper that unwraps the list when
#' only one MP is present.
#'
#' @param x An object of class [mse::FLmse-class], [mse::FLmses-class], or a
#'   `data.table`. When `x` is an `FLmse` or `FLmses`, the performance slot is
#'   extracted automatically via [mse::performance()]. When `x` is a
#'   `data.table`, it must contain at least the columns `statistic`, `year`,
#'   `iter`, `data`, and `mp`. An optional `biol` column, present in outputs
#'   from [mse::mp()] on `FLombf` operating models, is mapped to the `unit`
#'   dimension of the resulting [FLCore::FLQuant-class].
#'
#' @return
#' \describe{
#'   \item{`performanceFLQuants()`}{A named list of [FLCore::FLQuant-class]
#'     objects, one per unique `mp` value. The first (`quant`) dimension is
#'     named by `statistic`; `year` and `iter` dimensions correspond to
#'     simulation years and iterations. When a `biol` column is present its
#'     values populate the `unit` dimension.}
#'   \item{`performanceFLQuant()`}{If the list contains exactly one element,
#'     that [FLCore::FLQuant-class] is returned directly; otherwise the full
#'     named list is returned.}
#' }
#'
#' @details
#' Conversion from `data.table` to `FLQuant` is delegated to
#' [FLCore::as.FLQuant()], which expects the columns to map unambiguously onto
#' the standard FLQuant dimensions. The `statistic` column populates the
#' `quant` dimension and must therefore contain values meaningful as dimension
#' names.
#'
#' When a `biol` column is present, [data.table::setnames()] renames it to
#' `unit` before passing to [FLCore::as.FLQuant()], leaving the original table
#' unmodified.
#'
#' An informative error is raised if `x` is a `data.table` that does not
#' contain all required columns (`statistic`, `year`, `iter`, `data`, `mp`).
#'
#' @seealso [mse::performance()], [mse::FLmse-class], [mse::FLmses-class],
#'   [FLCore::FLQuant-class], [FLCore::as.FLQuant()], [readPerformance()],
#'   [writePerformance()]
#'
#' @examples
#' \dontrun{
#' # From an FLmse object
#' flqs <- performanceFLQuants(mse_run)
#'
#' # From a pre-read data.table (multiple MPs)
#' dat <- readPerformance()
#' flqs <- performanceFLQuants(dat)
#' flqs[["MP1"]]["SSB", , , , ,]
#'
#' # Convenience wrapper, returns FLQuant directly for a single MP
#' flq <- performanceFLQuant(dat)
#' }
#'
#' @author Iago MOSQUEIRA <iago.mosqueira@wur.nl>
#' @name performanceFLQuants
#' @keywords manip

performanceFLQuant <- function(x) {
  
  res <- performanceFLQuants(x)

  if(is.list(res) && length(res) == 1) {
    return(res[[1]])
  } else {
    return(res)
  }
}

#' @describeIn performanceFLQuants Convenience wrapper returning a single
#'   [FLCore::FLQuant-class] directly when only one management procedure is
#'   present, or the full named list otherwise.

performanceFLQuants <- function(x) {

  # USE poor mans' dispatch
  if(is(x, "FLmse") | is(x, "FLmses")) {
    x <- performance(x)
  }

  # CHECK x is data.table with correct columns
  if(!is(x, "data.table") | !all(c("statistic", "year", "iter", "data", "mp") %in%
    colnames(x)))
    stop("x must be a data.table with columns: statistic, year, iter, data, mp")
  
  # CHECK no. of biols
  if("biol" %in% colnames(x)) {
    setnames(x, "biol", "unit")
   
    # BUILD FLQuant per mp, biol as unit
    res <- lapply(split(x[, .(statistic, year, unit, iter, data, mp)], by="mp"),
      function(x) {
        as.FLQuant(x[, .(statistic, year, unit, iter, data)])
      }
    )
  } else {
    # BUILD FLQuant per mp
    res <- lapply(split(x[, .(statistic, year, iter, data, mp)], by="mp"),
      function(x) {
        as.FLQuant(x[, .(statistic, year, iter, data)])
      }
    )
  }

  return(res)
}
# }}}
