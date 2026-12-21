FC := gfortran
FFLAGS := -O3 -fopenmp -ffp-contract=off -cpp

SRC_DIR := src
SRCS := \
	$(SRC_DIR)/precision.f95 \
	$(SRC_DIR)/system_types.f95 \
	$(SRC_DIR)/common_variables.f95 \
	$(SRC_DIR)/random.f95 \
	$(SRC_DIR)/correcion_velocidades.f95 \
	$(SRC_DIR)/inicializacion_red.f95 \
	$(SRC_DIR)/LJ_potential_openmp.f95 \
	$(SRC_DIR)/verlet_NVE.f95 \
	$(SRC_DIR)/equilibration.f95 \
	$(SRC_DIR)/productor.f95 \
	$(SRC_DIR)/simulacion.f95

TARGET := nve_md

# For Intel Fortran (ifx) on Windows:
#   ifx /O3 /QxHost /heap-arrays0 /Qopenmp /Qfma- /fpp /extfor:f95 /free $(SRCS) /Fe:nve_md.exe

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SRCS)
	$(FC) $(FFLAGS) $(SRCS) -o $(TARGET)

clean:
	rm -f $(TARGET) $(TARGET).exe *.o *.mod *.MOD64
