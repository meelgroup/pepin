add_test(NAME api COMMAND pepin-test-bin)

find_package(Python3 COMPONENTS Interpreter)
if (Python3_FOUND)
    add_test(NAME cli COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/cli_test.py $<TARGET_FILE:pepin-bin>)
    add_test(NAME fuzz
        COMMAND ${Python3_EXECUTABLE} ${PROJECT_SOURCE_DIR}/scripts/fuzz_test.py
            --pepin $<TARGET_FILE:pepin-bin> --api $<TARGET_FILE:pepin-api-fuzz>
            --ganak none --dnfklm none --num 300 --seed 1 -j 2
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
else()
    message(STATUS "Python 3 not found, skipping the cli and fuzz tests")
endif()

find_program(LIT_TOOL NAMES lit llvm-lit)
if (LIT_TOOL AND Python3_FOUND AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/OutputCheck/bin/OutputCheck)
    add_test(NAME lit COMMAND ${Python3_EXECUTABLE} ${LIT_TOOL} -q -Dpepin=$<TARGET_FILE:pepin-bin>
        ${CMAKE_CURRENT_SOURCE_DIR}/lit)
else()
    message(STATUS "lit or tests/OutputCheck not found (pip install lit; git submodule update --init), skipping the lit tests")
endif()
