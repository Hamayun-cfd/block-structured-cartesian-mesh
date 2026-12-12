FC = gfortran
FFLAGS ?= -std=f2008 -O2 -Wall -Wextra -fcheck=all

PYTHON ?= python3
BUILD_DIR = build
RESULTS_DIR = results
TARGET = $(BUILD_DIR)/mesh_demo
TEST_TARGET = $(BUILD_DIR)/test_mesh_decomposition
AUTO_TARGET = $(BUILD_DIR)/automatic_decomposition
EMBEDDED_TARGET = $(BUILD_DIR)/embedded_coarse_patch
MULTI_TARGET = $(BUILD_DIR)/multiple_separate_regions
ORIENTED_TARGET = $(BUILD_DIR)/oriented_refinement_regions
STAGGERED_TARGET = $(BUILD_DIR)/staggered_refinement_regions
OVERLAP_TARGET = $(BUILD_DIR)/overlapping_refinement_regions
ID_PLOT = examples/2d_local_refinement/plot_global_ids.py
AUTO_PLOT = examples/automatic_decomposition/plot_mesh_diagnostics.py

.PHONY: all run test auto plot plot-auto embedded plot-embedded multiple-regions plot-multiple-regions oriented-regions plot-oriented-regions staggered-regions plot-staggered-regions overlapping-regions plot-overlapping-regions clean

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

$(MULTI_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/multiple_separate_regions/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(ORIENTED_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/oriented_refinement_regions/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(STAGGERED_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/staggered_refinement_regions/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

$(OVERLAP_TARGET): src/mesh_types.f90 src/cell_neighbors.f90 src/mesh_decomposition.f90 examples/overlapping_refinement_regions/main.f90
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

multiple-regions: $(MULTI_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(MULTI_TARGET)

plot-multiple-regions: multiple-regions
	$(PYTHON) $(AUTO_PLOT) results/multiple_regions.plt results/multiple_regions_refinement.png --report results/multiple_regions_diagnostics.txt

oriented-regions: $(ORIENTED_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(ORIENTED_TARGET)

plot-oriented-regions: oriented-regions
	$(PYTHON) $(AUTO_PLOT) results/oriented_regions.plt results/oriented_regions_refinement.png --report results/oriented_regions_diagnostics.txt

staggered-regions: $(STAGGERED_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(STAGGERED_TARGET)

plot-staggered-regions: staggered-regions
	$(PYTHON) $(AUTO_PLOT) results/staggered_regions.plt results/staggered_regions_refinement.png --report results/staggered_regions_diagnostics.txt

overlapping-regions: $(OVERLAP_TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(OVERLAP_TARGET)

plot-overlapping-regions: overlapping-regions
	$(PYTHON) $(AUTO_PLOT) results/overlapping_regions.plt results/overlapping_regions_refinement.png --report results/overlapping_regions_diagnostics.txt

clean:
	rm -rf $(BUILD_DIR) $(RESULTS_DIR)/*.vtk $(RESULTS_DIR)/*.plt $(RESULTS_DIR)/*.png $(RESULTS_DIR)/*_connectivity.txt $(RESULTS_DIR)/*_cell_neighbors.txt $(RESULTS_DIR)/automatic_mesh_diagnostics.txt *.mod
