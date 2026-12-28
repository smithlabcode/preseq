# SPDX-License-Identifier: GPL-3.0; Copyright 2026 Andrew D Smith

# Add test scripts and data

include(CTest)

## Ensure test data is available in the build dir
file(CREATE_LINK
  ${PROJECT_SOURCE_DIR}/data
  ${PROJECT_BINARY_DIR}/data
  SYMBOLIC
)

## Ensure test scripts are available in the build dir
file(CREATE_LINK
  ${PROJECT_SOURCE_DIR}/tests
  ${PROJECT_BINARY_DIR}/tests
  SYMBOLIC
)

find_program(BASH_PROGRAM bash)

## Add each test
add_test(NAME "lc_extrap histogram input" COMMAND bash tests/lc_extrap_hist.sh)
add_test(NAME "lc_extrap values input" COMMAND bash tests/lc_extrap_vals.sh)
add_test(NAME "c_curve bed input" COMMAND bash tests/c_curve_bed.sh)
add_test(NAME "gc_extrap bed input" COMMAND bash tests/gc_extrap_bed.sh)
add_test(NAME "bound_pop hist input" COMMAND bash tests/bound_pop_hist.sh)
