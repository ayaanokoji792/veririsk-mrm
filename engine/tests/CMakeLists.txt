set(VERIRISK_CONTRACT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../.. CACHE PATH "Folder holding data/v1 and docs/contract")
get_filename_component(contract_dir ${VERIRISK_CONTRACT_DIR} ABSOLUTE)

function(veririsk_test_program name)
  add_executable(${name} ${ARGN})
  target_link_libraries(${name} PRIVATE veririsk_core veririsk_flags)
  target_compile_definitions(${name} PRIVATE VERIRISK_CONTRACT_DIR="${contract_dir}")
endfunction()

foreach(t vectors pricers greeks quantile credit threads contract)
  veririsk_test_program(${t}_test ${t}_test.cpp main.cpp)
  add_test(NAME ${t} COMMAND ${t}_test)
endforeach()

# One entry per command, so that ctest can run them side by side and names the one that fails.
veririsk_test_program(golden_test golden_test.cpp)
foreach(c price market backtest explain stress credit bench converge)
  add_test(NAME golden_${c} COMMAND golden_test ${c})
endforeach()
set_tests_properties(golden_credit golden_converge PROPERTIES COST 100)
