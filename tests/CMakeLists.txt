# tests/CMakeLists.txt
#
# GoogleTest is added in cmake/Dependencies.cmake.

include(GoogleTest)

file(GLOB_RECURSE TEST_SOURCES CONFIGURE_DEPENDS "*.cc")
add_executable(run_nekrt_tests ${TEST_SOURCES})
target_compile_definitions(run_nekrt_tests PRIVATE TEST_DIR="${TEST_DIR}")
# The end-to-end tests run the nekrt executable.
target_compile_definitions(run_nekrt_tests PRIVATE NEKRT_EXECUTABLE="$<TARGET_FILE:nekrt>")
add_dependencies(run_nekrt_tests nekrt)
target_link_libraries(run_nekrt_tests PRIVATE GTest::gtest_main nekrt_lib)

# NOTE(parallel): gtest_discover_tests runs each test as a single process.
# Tests that need several MPI ranks have to be registered by hand instead:
#   add_test(NAME <name>
#            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4
#                    $<TARGET_FILE:run_nekrt_tests> --gtest_filter=<Suite>.*)
gtest_discover_tests(run_nekrt_tests)
