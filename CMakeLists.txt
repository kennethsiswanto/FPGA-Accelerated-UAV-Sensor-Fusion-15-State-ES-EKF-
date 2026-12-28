cmake_minimum_required(VERSION 3.10)
project(ES_EKF_UAV_Unified C)

set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

include_directories(
  include
  include/icd
  include/core
  include/model
  include/analysis
  include/predict
  include/algebra
  include/update
)

# Role 4: Fixed-point core, models, compatibility, and analysis
file(GLOB S4_SRC src/core/*.c src/model/*.c src/analysis/*.c)
add_library(s4core STATIC ${S4_SRC})
target_link_libraries(s4core m)

# Role 1: Time update (prediction)
add_library(ekf_predict STATIC src/predict/ekf_predict.c)

# Role 3: Matrix algebra (Thornton MWGS & Bierman UD) + ICD bridge
add_library(ekf_algebra STATIC
  src/algebra/ekf_algebra_v2.c
  src/algebra/ekf_algebra_v2_adapter.c
  src/algebra/ekf_algebra_bridge.c
)
target_link_libraries(ekf_algebra s4core)

# Role 2: Scalar measurement update & error injection/reset
add_library(ekf_update STATIC src/update/meas_update.c)
target_link_libraries(ekf_update ekf_predict ekf_algebra s4core m)

# Integrated End-to-End Pipeline (Role 1 -> Role 3 -> Role 2)
add_executable(main_pipeline src/main_pipeline.c)
target_link_libraries(main_pipeline ekf_predict ekf_algebra ekf_update s4core m)

# Sub-module Computation Profiler (for Bab 6.5.5 & 7.1)
add_executable(profile_pipeline tools/profile_pipeline.c)
target_link_libraries(profile_pipeline ekf_predict ekf_algebra ekf_update s4core m)

# System 4 analysis tool & proof harness
add_executable(run_analysis tools/run_analysis.c)
target_link_libraries(run_analysis s4core)

add_executable(system4_proof tests/proof/system4_proof.c)
target_link_libraries(system4_proof s4core)

# Unit Tests
enable_testing()

foreach(t test_fixed_math test_divider test_cordic test_adapter test_quant_stress test_models test_team_compat)
  add_executable(${t} tests/unit/${t}.c)
  target_include_directories(${t} PRIVATE tests/unit)
  target_link_libraries(${t} s4core)
  add_test(NAME ${t} COMMAND ${t})
endforeach()

add_executable(test_predict_main tests/unit/test_predict_main.c)
target_link_libraries(test_predict_main ekf_predict)
add_test(NAME test_predict_main COMMAND test_predict_main static)

add_executable(test_meas_update tests/unit/test_meas_update.c)
target_link_libraries(test_meas_update ekf_update m)
add_test(
  NAME test_meas_update
  COMMAND test_meas_update ${CMAKE_SOURCE_DIR}/datasets/flight_input.csv ${CMAKE_BINARY_DIR}/test_meas_output.csv
  WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)

add_test(NAME system4_proof COMMAND system4_proof ${CMAKE_SOURCE_DIR}/results)
