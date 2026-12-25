# Performance benchmarks.  These are built with the tests so that they keep
# compiling, but a benchmark is not a test: run it by hand from the build
# tree, e.g. "perf/bench_transform --markdown".  See perf/README.md.

set(PERF_INCLUDES
    "${CMAKE_CURRENT_SOURCE_DIR}/.."
    "${CMAKE_CURRENT_SOURCE_DIR}/../src"
    "${CMAKE_BINARY_DIR}"
    "${CMAKE_BINARY_DIR}/src"
)

set(PERF_LIBS
    ast
    $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_err-static>
    $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf_2.0-static>
    $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf_3.2-static>
    $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf_5.6-static>
    $<LINK_LIBRARY:WHOLE_ARCHIVE,ast_grf3d-static>
    m
)

add_executable(bench_lock bench_lock.c)
target_include_directories(bench_lock PRIVATE ${PERF_INCLUDES})
target_link_libraries(bench_lock PRIVATE ${PERF_LIBS})
target_compile_definitions(bench_lock PRIVATE HAVE_CONFIG_H)
# Match the warning/sanitizer/coverage flags applied to the rest of the build
# so the benchmark links correctly against a sanitizer-instrumented libast.
ast_apply_dev_options(bench_lock)

add_executable(bench_transform bench_transform.c)
target_include_directories(bench_transform PRIVATE ${PERF_INCLUDES})
target_link_libraries(bench_transform PRIVATE ${PERF_LIBS})
target_compile_definitions(bench_transform PRIVATE HAVE_CONFIG_H)
# Match the warning/sanitizer/coverage flags applied to the rest of the build
# so the benchmark links correctly against a sanitizer-instrumented libast.
ast_apply_dev_options(bench_transform)

# A smoke test that the benchmark still runs: the smallest point counts, one
# rep, every transform.  It says nothing about speed.
add_test(NAME bench_transform_smoke
         COMMAND bench_transform -N 16 -r 1
                 -o "${CMAKE_CURRENT_BINARY_DIR}/bench_smoke.csv")
if(AST_ENABLE_SANITIZERS)
    # AST's memory system caches freed blocks, which LeakSanitizer reports.
    set_tests_properties(bench_transform_smoke PROPERTIES
        ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0")
endif()
