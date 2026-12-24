cmake_minimum_required(VERSION 3.28)
project(veririsk VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(VERIRISK_WERROR "Treat warnings as errors" ON)
option(VERIRISK_BUILD_TESTS "Build the tests and the microbenchmark" ON)
set(VERIRISK_SANITIZE "" CACHE STRING "Sanitizers to build with, e.g. address,undefined or thread")

find_package(Threads REQUIRED)

add_library(veririsk_flags INTERFACE)
target_compile_options(veririsk_flags INTERFACE
  -Wall -Wextra -Wshadow -Wconversion -Wpedantic
  $<$<BOOL:${VERIRISK_WERROR}>:-Werror>
  $<$<CONFIG:Release>:-O3>
  # Fusing a*b+c changes last digits between machines; the reference results forbid it.
  -ffp-contract=off -fno-fast-math)
if(VERIRISK_SANITIZE)
  target_compile_options(veririsk_flags INTERFACE -fsanitize=${VERIRISK_SANITIZE} -fno-omit-frame-pointer -g)
  target_link_options(veririsk_flags INTERFACE -fsanitize=${VERIRISK_SANITIZE})
endif()

add_library(veririsk_core STATIC
  src/batch.cpp src/cli.cpp src/commands.cpp src/contract.cpp src/credit.cpp src/csv.cpp src/curves.cpp
  src/dates.cpp src/greeks.cpp src/importance.cpp src/json.cpp src/kernels.cpp src/moments.cpp src/normal.cpp
  src/parallel.cpp src/philox.cpp src/pricers.cpp src/quantile.cpp src/scenario.cpp src/selftest.cpp src/study.cpp
  src/kernel_baseline.cpp src/kernel_avx2.cpp src/kernel_avx512.cpp)
target_include_directories(veririsk_core PUBLIC include PRIVATE src)
target_link_libraries(veririsk_core PUBLIC Threads::Threads PRIVATE veririsk_flags)

# One kernel source, three instruction sets, chosen at run time. -Wno-psabi: the 64-byte vectors never
# cross a function boundary, so the ABI note about passing them does not apply. -fno-math-errno lets
# sqrt be one instruction and changes no value.
set(kernel_flags -Wno-psabi -fno-math-errno)
set_source_files_properties(src/kernel_baseline.cpp PROPERTIES COMPILE_OPTIONS "${kernel_flags}")
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
  set_source_files_properties(src/kernel_avx2.cpp PROPERTIES COMPILE_OPTIONS "${kernel_flags};-mavx2")
  set_source_files_properties(src/kernel_avx512.cpp PROPERTIES
    COMPILE_OPTIONS "${kernel_flags};-mavx512f;-mavx512dq;-mavx512vl;-mavx512bw;-mprefer-vector-width=512")
endif()
set_property(SOURCE src/kernel_baseline.cpp src/kernel_avx2.cpp src/kernel_avx512.cpp
  APPEND PROPERTY OBJECT_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/kernel_body.inc)

add_executable(veririsk src/main.cpp)
target_link_libraries(veririsk PRIVATE veririsk_core veririsk_flags)

if(VERIRISK_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
  add_subdirectory(bench)
endif()
