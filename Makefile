FC = gfortran
FFLAGS ?= -std=f2008 -O2 -Wall -Wextra -fcheck=all

PYTHON ?= python3
BUILD_DIR = build
RESULTS_DIR = results
TARGET = $(BUILD_DIR)/mesh_demo
TEST_TARGET = $(BUILD_DIR)/test_mesh_decomposition
AUTO_TARGET = $(BUILD_DIR)/automatic_decomposition
EMBEDDED_TARGET = $(BUILD_DIR)/embedded_coarse_patch
ID_PLOT = examples/2d_local_refinement/plot_global_ids.py
AUTO_PLOT = examples/automatic_decomposition/plot_mesh_diagnostics.py

.PHONY: all run test auto plot plot-auto embedded plot-embedded clean

all: $(TARGET)

$(TARGET): src/mesh_types.f90 src/cell_neighbors.f90 examples/2d_local_refinement/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(TEST_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 tests/test_mesh_decomposition.f90
	mkdir -p $(BUILD_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(AUTO_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/automatic_decomposition/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(EMBEDDED_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/embedded_coarse_patch/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

run: $(TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(TARGET)

test: $(TEST_TARGET) $(EMBEDDED_TARGET)
	./$(TEST_TARGET)
	./$(EMBEDDED_TARGET)

auto: $(AUTO_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(AUTO_TARGET)

plot: run
	$(PYTHON) $(ID_PLOT) results/visualization_mesh.plt results/compact_mesh_global_cell_ids.png

plot-auto: auto
	$(PYTHON) $(AUTO_PLOT) results/automatic_mesh.plt results/automatic_mesh_refinement.png

embedded: $(EMBEDDED_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(EMBEDDED_TARGET)

plot-embedded: embedded
	$(PYTHON) $(AUTO_PLOT) results/embedded_coarse_patch.plt results/embedded_coarse_patch_refinement.png --report results/embedded_coarse_patch_diagnostics.txt --show-embedded-buffer-reference

clean:
	rm -rf $(BUILD_DIR) $(RESULTS_DIR)/*.vtk $(RESULTS_DIR)/*.plt $(RESULTS_DIR)/*.png $(RESULTS_DIR)/*_connectivity.txt $(RESULTS_DIR)/*_cell_neighbors.txt $(RESULTS_DIR)/automatic_mesh_diagnostics.txt *.mod
