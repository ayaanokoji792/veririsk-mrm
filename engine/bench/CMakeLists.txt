add_executable(veririsk_microbench microbench.cpp)
target_include_directories(veririsk_microbench PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../tests)
target_link_libraries(veririsk_microbench PRIVATE veririsk_core veririsk_flags)
target_compile_definitions(veririsk_microbench PRIVATE
  VERIRISK_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}")
