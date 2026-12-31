add_test(NAME api COMMAND pepin-test-bin)

find_package(Python3 COMPONENTS Interpreter)
if (Python3_FOUND)
    add_test(NAME readme_cpp COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/readme_cpp_test.py
        ${PROJECT_SOURCE_DIR}/README.md ${CMAKE_CXX_COMPILER} "${PROJECT_BINARY_DIR}/include;${GMP_INCLUDE_DIRS};${GMPXX_INCLUDE_DIR}"
        $<TARGET_FILE:pepin> ${GMPXX_LIBRARY} ${GMP_LIBRARY})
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
    add_test(NAME lit COMMAND ${LIT_TOOL} -q -Dpepin=$<TARGET_FILE:pepin-bin>
        ${CMAKE_CURRENT_SOURCE_DIR}/lit)
else()
    message(STATUS "lit or tests/OutputCheck not found (pip install lit; git submodule update --init), skipping the lit tests")
endif()

if (BUILD_PYTHON_EXTENSION)
    add_test(NAME python COMMAND ${Python_EXECUTABLE} -m pytest -q -p no:cacheprovider ${PROJECT_SOURCE_DIR}/python/tests)
    set_tests_properties(python PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:pypepin>")
    add_test(NAME python_vs_cli
        COMMAND ${Python_EXECUTABLE} ${PROJECT_SOURCE_DIR}/python/tests/fuzz_vs_cli.py
            --pepin $<TARGET_FILE:pepin-bin> --seed 1 -n 300)
    set_tests_properties(python_vs_cli PROPERTIES ENVIRONMENT "PYTHONPATH=$<TARGET_FILE_DIR:pypepin>")
endif()
