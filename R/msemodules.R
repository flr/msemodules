# msemodules.R - DESC
# ~/Projects/FLR/mse/msemodules/R/msemodules.R

# Copyright (c) WMR, 2026.
# Author: Iago MOSQUEIRA <iago.mosqueira@wur.nl>
#
# Distributed under the terms of the EUPL-1.2


#' Modules and Functions for the mse Package
#'
#' Additional modules and auxiliary functions for management strategy
#' evaluation workflows using the `mse` package.
#'
#' The package provides assessment, harvest control rule and implementation
#' system modules for management procedures. It also includes utilities for
#' inspecting and converting tracking data, and for working with performance
#' results.
#'
#' @section Modules:
#' * Assessment: [shortcut.sa()] and [shortcut_devs()].
#' * Harvest control rules: [buffer.hcr()], [depletion.hcr()] and [pid.hcr()].
#' * Implementation: [effort.is()] and [bank_borrow.is()].
#'
#' @section Results:
#' Functions including [inspect()], [trackingFLQuant()] and
#' [performanceFLQuant()] support inspection and conversion of results.
#' Performance-table utilities include [readPerformance()],
#' [writePerformance()] and [summaryPerformance()].
#'
#' @seealso [mse::mp()]
#' @keywords internal
"_PACKAGE"
