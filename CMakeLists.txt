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
  include/team
  include/predict
  include/algebra
  include/update
)

# Role 4: Fixed-point core, models, compatibility, analysis, and ap_fixed team emulator
file(GLOB S4_SRC src/core/*.c src/model/*.c src/analysis/*.c src/team/*.c)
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
target_link_libraries(ekf_algebra s4core m)

# Role 2: 15-State scalar measurement update, lever-arm, delayed GNSS & error injection/reset
add_library(ekf_update STATIC src/update/meas_update.c)
target_link_libraries(ekf_update ekf_predict ekf_algebra s4core m)

# Integrated End-to-End Pipeline (Role 1 -> Role 3 -> Role 2 -> Role 5)
add_executable(main_pipeline src/main_pipeline.c)
target_link_libraries(main_pipeline ekf_predict ekf_algebra ekf_update s4core m)

# Sub-module Computation & Worst-Case Latency Profiler
add_executable(profile_pipeline tools/profile_pipeline.c)
target_link_libraries(profile_pipeline ekf_predict ekf_algebra ekf_update s4core m)

# System 4 analysis, proof harness, and Pre-RTL ap_fixed team audit
add_executable(run_analysis tools/run_analysis.c)
target_link_libraries(run_analysis s4core)

add_executable(system4_proof tests/proof/system4_proof.c)
target_link_libraries(system4_proof s4core)

add_executable(s4_team_audit tools/s4_team_audit.c)
target_link_libraries(s4_team_audit ekf_predict ekf_algebra ekf_update s4core m)

# Unit Tests
enable_testing()

foreach(t test_fixed_math test_divider test_cordic test_adapter test_quant_stress test_models test_team_compat test_apfx)
  add_executable(${t} tests/unit/${t}.c)
  target_include_directories(${t} PRIVATE tests/unit)
  target_link_libraries(${t} s4core)
  add_test(NAME ${t} COMMAND ${t})
endforeach()

add_executable(test_s3emu tests/unit/test_s3emu.c)
target_include_directories(test_s3emu PRIVATE tests/unit)
target_link_libraries(test_s3emu ekf_algebra s4core m)
add_test(NAME test_s3emu COMMAND test_s3emu)

add_executable(test_predict_main tests/unit/test_predict_main.c)
target_link_libraries(test_predict_main ekf_predict)
add_test(NAME test_predict_main COMMAND test_predict_main static)
add_test(NAME test_predict_selftest COMMAND test_predict_main selftest)

add_executable(test_role1_handoff tests/unit/test_role1_handoff.c)
target_link_libraries(test_role1_handoff ekf_algebra ekf_predict s4core m)
add_test(NAME test_role1_handoff COMMAND test_role1_handoff)

add_executable(test_meas_update tests/unit/test_meas_update.c)
target_link_libraries(test_meas_update ekf_update ekf_algebra ekf_predict s4core m)
add_test(
  NAME test_meas_update
  COMMAND test_meas_update ${CMAKE_SOURCE_DIR}/datasets/flight_input.csv ${CMAKE_BINARY_DIR}/test_meas_output.csv
  WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
)

add_test(NAME system4_proof COMMAND system4_proof ${CMAKE_SOURCE_DIR}/results)
