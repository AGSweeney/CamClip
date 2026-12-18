# CamClip v1. SPDX-License-Identifier: MIT
#
# The A/B run of the benchmark workload (CTest bench_workload_ab): the reference build A
# (bench_workload_ref) and this build B (bench_workload) in turn, A B A B, on the same host in
# the same run, so that a drift of the host falls on both. Every run prints its BENCHCSV lines;
# tools/bench_compare.py reads them from the log. Fails if a run fails (a wrong result).
#
#   cmake -DA=<bench_workload_ref> -DB=<bench_workload> -DSRC=<source tree> -P BenchAB.cmake
#
# The arguments of the runs: CAMCLIP_BENCH_ARGS in the environment, else the first line of
# SRC/abref/bench_args.txt, else --k 3.

if(DEFINED ENV{CAMCLIP_BENCH_ARGS} AND NOT "$ENV{CAMCLIP_BENCH_ARGS}" STREQUAL "")
    set(args "$ENV{CAMCLIP_BENCH_ARGS}")
elseif(EXISTS "${SRC}/abref/bench_args.txt")
    file(STRINGS "${SRC}/abref/bench_args.txt" args LIMIT_COUNT 1)
else()
    set(args "--k 3")
endif()
separate_arguments(args UNIX_COMMAND "${args}")
message("bench_workload_ab: arguments ${args}")

set(failed 0)
foreach(round 1 2)
    foreach(exe "${A}" "${B}")
        message("bench_workload_ab: round ${round}, ${exe}")
        execute_process(COMMAND "${exe}" ${args} RESULT_VARIABLE rc)
        if(NOT rc EQUAL 0)
            message("bench_workload_ab: ${exe} returned ${rc}")
            set(failed 1)
        endif()
    endforeach()
endforeach()
if(failed)
    message(FATAL_ERROR "bench_workload_ab: a run gave a wrong result")
endif()
