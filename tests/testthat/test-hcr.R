# test-hcr.R - DESC
# ~/Projects/FLR/mse/msemodules/tests/testthat/test-hcr.R

# Copyright (c) WMR, 2026.
# Author: Iago MOSQUEIRA <iago.mosqueira@wur.nl>
#
# Distributed under the terms of the EUPL-1.2

# --- buffer.hcr {{{

# SETUP
data(pleom)

# TEST:
test_that("buffer.hcr runs", {

  # RUN
  # result <- mp(om, oem=oem, ctrl=control, args=list(iy=2021, fy=2024))
  
  # EXPECT
  #expect_s4_class(om, "FLom")
  expect_true(exists('om'))
})

# }}}
