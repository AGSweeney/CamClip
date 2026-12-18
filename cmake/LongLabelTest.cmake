# CamClip v1. SPDX-License-Identifier: MIT
#
# config_long_label: the long gate is found by its label with and without
# a configuration, and runs only in the configuration Long.
#
#   cmake -DCTEST=<ctest> -DDIR=<build directory> -DSUITE_TIMEOUT=<the suite's timeout> -P LongLabelTest.cmake
#
#   L1  ctest -N -L long lists t_noding_long (it listed no test while the test was declared
#       with CONFIGURATIONS Long)
#   L2  ctest -N -C Long -L long and ctest -N -C Long list it
#   L3  ctest -L long without -C does not run it and says so: "Not Run (Disabled)" (the
#       default suite stays short)
#   L4  t_cells, t_noding and t_moves, the default tests of the noding gates, have the standard
#       timeout of the suite (SUITE_TIMEOUT, 900 s), not a raised one: their heavy cases run in the long
#       tests, so the default suite stays well under its timeout under load.
#   L5  the tests t_noding_long_f8_<seed>_<k> of gate G4 cover the F8 cases 0 to 39,999 of
#       each of the seeds 5, 2027, 31337, 77 and 123 exactly once, in chunks of at most 500

if(NOT CTEST OR NOT DIR OR NOT SUITE_TIMEOUT)
    message(FATAL_ERROR "LongLabelTest.cmake: CTEST, DIR and SUITE_TIMEOUT are required")
endif()

set(failures 0)

# ctest writes Testing/Temporary/LastTest.log where it runs. The ctest that runs this test is
# writing that file in DIR, so the inner runs are made on a copy of the test list (its paths
# are absolute) in a directory of their own.
set(WORK "${DIR}/long_label_test")
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}")
file(COPY "${DIR}/CTestTestfile.cmake" DESTINATION "${WORK}")
set(DIR "${WORK}")

function(list_tests out)
    execute_process(COMMAND "${CTEST}" -N ${ARGN} WORKING_DIRECTORY "${DIR}"
                    OUTPUT_VARIABLE text ERROR_VARIABLE err RESULT_VARIABLE rc)
    set(${out} "${text}${err}" PARENT_SCOPE)
endfunction()

foreach(args IN ITEMS "-L;long" "-C;Long;-L;long" "-C;Long")
    list_tests(text ${args})
    if(text MATCHES "t_noding_long")
        message(STATUS "L1/L2 ctest -N ${args}: t_noding_long listed")
    else()
        message(STATUS "FAIL L1/L2 ctest -N ${args}: t_noding_long not listed\n${text}")
        math(EXPR failures "${failures} + 1")
    endif()
endforeach()

# L3: a real run of the label without a configuration; the test is disabled, so nothing runs.
execute_process(COMMAND "${CTEST}" -L long WORKING_DIRECTORY "${DIR}"
                OUTPUT_VARIABLE text ERROR_VARIABLE err RESULT_VARIABLE rc)
if("${text}${err}" MATCHES "t_noding_long[ .]*\\*\\*\\*Not Run \\(Disabled\\)")
    message(STATUS "L3 ctest -L long: t_noding_long reported as Not Run (Disabled)")
else()
    message(STATUS "FAIL L3 ctest -L long did not report t_noding_long as disabled\n${text}${err}")
    math(EXPR failures "${failures} + 1")
endif()

# L4 and L5 read the test list with its properties.
execute_process(COMMAND "${CTEST}" --show-only=json-v1 -C Long WORKING_DIRECTORY "${DIR}"
                OUTPUT_VARIABLE json ERROR_VARIABLE err RESULT_VARIABLE rc)
string(JSON ntests ERROR_VARIABLE jerr LENGTH "${json}" tests)
if(jerr)
    message(STATUS "FAIL L4/L5 ctest --show-only=json-v1 gave no test list: ${jerr}
${err}")
    math(EXPR failures "${failures} + 1")
    set(ntests 0)
endif()
set(timeoutOf_t_cells "")
set(timeoutOf_t_noding "")
set(timeoutOf_t_moves "")
foreach(seed 5 2027 31337 77 123)
    set(f8_${seed} "")
endforeach()
set(f8Bad 0)
if(ntests GREATER 0)
    math(EXPR last "${ntests} - 1")
    foreach(i RANGE ${last})
        string(JSON name GET "${json}" tests ${i} name)
        if(name STREQUAL "t_cells" OR name STREQUAL "t_noding" OR name STREQUAL "t_moves")
            string(JSON nprops LENGTH "${json}" tests ${i} properties)
            math(EXPR plast "${nprops} - 1")
            foreach(j RANGE ${plast})
                string(JSON pname GET "${json}" tests ${i} properties ${j} name)
                if(pname STREQUAL "TIMEOUT")
                    string(JSON tvalue GET "${json}" tests ${i} properties ${j} value)
                    set(timeoutOf_${name} "${tvalue}")
                endif()
            endforeach()
        elseif(name MATCHES "^t_noding_long_f8_")
            # command: <exe> <seed> <count> f8 <first>
            string(JSON cseed GET "${json}" tests ${i} command 1)
            string(JSON ccount GET "${json}" tests ${i} command 2)
            string(JSON cmode GET "${json}" tests ${i} command 3)
            string(JSON cfirst GET "${json}" tests ${i} command 4)
            if(NOT cmode STREQUAL "f8" OR ccount GREATER 500 OR NOT DEFINED f8_${cseed})
                message(STATUS "FAIL L5 ${name}: unexpected command ${cseed} ${ccount} ${cmode} ${cfirst}")
                math(EXPR f8Bad "${f8Bad} + 1")
            else()
                list(APPEND f8_${cseed} "${cfirst}:${ccount}")
            endif()
        endif()
    endforeach()
endif()
foreach(name t_cells t_noding t_moves)
    if(timeoutOf_${name} STREQUAL "" OR NOT timeoutOf_${name} EQUAL SUITE_TIMEOUT)
        message(STATUS "FAIL L4 ${name}: timeout '${timeoutOf_${name}}', not the suite's ${SUITE_TIMEOUT} s")
        math(EXPR failures "${failures} + 1")
    else()
        message(STATUS "L4 ${name}: timeout ${timeoutOf_${name}} s, the suite's")
    endif()
endforeach()
# L5: sort each seed's chunks by their first case and require them to tile 0 .. 39,999.
foreach(seed 5 2027 31337 77 123)
    set(keyed "")
    foreach(item IN LISTS f8_${seed})
        string(REPLACE ":" ";" pair "${item}")
        list(GET pair 0 first)
        list(GET pair 1 count)
        math(EXPR key "100000000 + ${first}")
        list(APPEND keyed "${key}:${count}")
    endforeach()
    list(SORT keyed)
    set(next 0)
    foreach(item IN LISTS keyed)
        string(REPLACE ":" ";" pair "${item}")
        list(GET pair 0 key)
        list(GET pair 1 count)
        math(EXPR first "${key} - 100000000")
        if(NOT first EQUAL next)
            message(STATUS "FAIL L5 seed ${seed}: a chunk starts at ${first}, expected ${next}")
            math(EXPR f8Bad "${f8Bad} + 1")
        endif()
        math(EXPR next "${first} + ${count}")
    endforeach()
    if(NOT next EQUAL 40000)
        message(STATUS "FAIL L5 seed ${seed}: the chunks end at ${next}, expected 40000")
        math(EXPR f8Bad "${f8Bad} + 1")
    else()
        list(LENGTH keyed nchunks)
        message(STATUS "L5 seed ${seed}: F8 cases 0 to 39999 in ${nchunks} chunks")
    endif()
endforeach()
if(f8Bad GREATER 0)
    math(EXPR failures "${failures} + ${f8Bad}")
endif()

if(failures GREATER 0)
    message(FATAL_ERROR "config_long_label: ${failures} failures")
endif()
message(STATUS "config_long_label: 0 failures")
