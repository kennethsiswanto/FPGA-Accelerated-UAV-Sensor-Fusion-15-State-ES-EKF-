# ES-EKF UAV Unified v2 -- Multi-Role Build System
CC      ?= gcc
CSTD    ?= -std=c99
WARN    := -Wall -Wextra -Wpedantic
OPT     ?= -O2
INC     := -Iinclude -Iinclude/icd -Iinclude/core -Iinclude/model -Iinclude/analysis \
           -Iinclude/team -Iinclude/predict -Iinclude/algebra -Iinclude/update
CFLAGS  := $(CSTD) $(WARN) $(OPT) $(INC)
LDLIBS  := -lm
BUILD   := build
OBJ     := $(BUILD)/obj
BIN     := $(BUILD)/bin

S4_SRC      := $(wildcard src/core/*.c) $(wildcard src/model/*.c) $(wildcard src/analysis/*.c) $(wildcard src/team/*.c)
PRED_SRC    := src/predict/ekf_predict.c
ALG_SRC     := src/algebra/ekf_algebra_v2.c src/algebra/ekf_algebra_v2_adapter.c src/algebra/ekf_algebra_bridge.c
UPD_SRC     := src/update/meas_update.c

S4_OBJ      := $(patsubst src/%.c,$(OBJ)/%.o,$(S4_SRC))
PRED_OBJ    := $(patsubst src/%.c,$(OBJ)/%.o,$(PRED_SRC))
ALG_OBJ     := $(patsubst src/%.c,$(OBJ)/%.o,$(ALG_SRC))
UPD_OBJ     := $(patsubst src/%.c,$(OBJ)/%.o,$(UPD_SRC))
ALL_LIB_OBJ := $(S4_OBJ) $(PRED_OBJ) $(ALG_OBJ) $(UPD_OBJ)
HDRS        := $(wildcard include/*.h include/*/*.h)

S4_UNIT     := test_fixed_math test_divider test_cordic test_adapter test_quant_stress \
               test_models test_team_compat test_apfx
S4_UNIT_BIN := $(addprefix $(BIN)/,$(S4_UNIT))
PROOF       := $(BIN)/system4_proof
PIPELINE    := $(BIN)/main_pipeline
PROFILER    := $(BIN)/profile_pipeline
AUDIT       := $(BIN)/s4_team_audit

.PHONY: all lib tests test proof analysis audit pipeline profile clean
all: lib tests $(PROOF) $(BIN)/run_analysis $(PIPELINE) $(PROFILER) $(AUDIT)

lib: $(ALL_LIB_OBJ)

$(OBJ)/%.o: src/%.c $(HDRS)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -c $< -o $@

$(BIN)/test_predict_main: tests/unit/test_predict_main.c $(PRED_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(PRED_OBJ) -o $@ $(LDLIBS)

$(BIN)/test_role1_handoff: tests/unit/test_role1_handoff.c $(ALL_LIB_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

$(BIN)/test_meas_update: tests/unit/test_meas_update.c $(ALL_LIB_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

$(BIN)/test_s3emu: tests/unit/test_s3emu.c $(ALL_LIB_OBJ) tests/unit/test_util.h $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) -Itests/unit $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

$(BIN)/test_%: tests/unit/test_%.c $(S4_OBJ) tests/unit/test_util.h
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) -Itests/unit $< $(S4_OBJ) -o $@ $(LDLIBS)

$(PROOF): tests/proof/system4_proof.c $(S4_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(S4_OBJ) -o $@ $(LDLIBS)

$(BIN)/run_analysis: tools/run_analysis.c $(S4_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(S4_OBJ) -o $@ $(LDLIBS)

$(PIPELINE): src/main_pipeline.c $(ALL_LIB_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

$(PROFILER): tools/profile_pipeline.c $(ALL_LIB_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

$(AUDIT): tools/s4_team_audit.c $(ALL_LIB_OBJ) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $< $(ALL_LIB_OBJ) -o $@ $(LDLIBS)

tests: $(S4_UNIT_BIN) $(BIN)/test_s3emu $(BIN)/test_predict_main $(BIN)/test_role1_handoff $(BIN)/test_meas_update

test: all
	./scripts/run_all_tests.sh

proof: $(PROOF)
	@mkdir -p results/proof
	$(PROOF) results

audit: $(AUDIT)
	@mkdir -p results/team_audit
	$(AUDIT) datasets/flight_input.csv results/team_audit

pipeline: $(PIPELINE)
	$(PIPELINE) datasets/flight_input.csv datasets/integrated_output.csv

profile: $(PROFILER)
	$(PROFILER) datasets/flight_input.csv 100

analysis: $(BIN)/run_analysis
	$(BIN)/run_analysis results 60
	python3 scripts/plot_results.py results

clean:
	rm -rf $(BUILD)
