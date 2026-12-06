FC = gfortran
FFLAGS ?= -std=f2008 -O2 -Wall -Wextra -fcheck=all

BUILD_DIR = build
RESULTS_DIR = results
TARGET = $(BUILD_DIR)/mesh_demo

.PHONY: all run clean

all: $(TARGET)

$(TARGET): src/mesh_types.f90 examples/2d_local_refinement/main.f90
	mkdir -p $(BUILD_DIR) $(RESULTS_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) $^ -o $@

run: $(TARGET)
	mkdir -p $(RESULTS_DIR)
	./$(TARGET)

clean:
	rm -rf $(BUILD_DIR) $(RESULTS_DIR)/*.vtk $(RESULTS_DIR)/*.plt *.mod
