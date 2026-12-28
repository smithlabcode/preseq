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

include(FetchContent)
FetchContent_Declare(
  googletest
  GIT_TAG main
  GIT_REPOSITORY https://github.com/google/googletest.git
  FIND_PACKAGE_ARGS NAMES GTest
  SYSTEM
)
FetchContent_MakeAvailable(googletest)
enable_testing()
include(GoogleTest)
file(GLOB cpp_files "tests/*.cpp")
foreach(cpp_file ${cpp_files})
  get_filename_component(BASE_NAME ${cpp_file} NAME_WE)
  # ADS: convention is that tests are named like object_test and we get the
  # object to link by removing the "_test" suffix.
  string(REGEX REPLACE "_tests$" "" OBJECT_NAME ${BASE_NAME})
  add_executable(${BASE_NAME} ${cpp_file})
  target_link_directories(${BASE_NAME} PRIVATE ${PROJECT_BINARY_DIR})
  target_include_directories(${BASE_NAME} PRIVATE ${PROJECT_SOURCE_DIR}/src)
  target_link_libraries(${BASE_NAME} PRIVATE
    ${OBJECT_NAME}
    GTest::gtest
    GTest::gtest_main
    libpreseq::libpreseq_static
  )
  gtest_discover_tests(${BASE_NAME} DISCOVERY_MODE POST_BUILD)
endforeach()
