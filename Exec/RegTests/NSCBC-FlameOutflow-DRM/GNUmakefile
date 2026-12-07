# AMReX
DIM = 2
COMP = gnu
PRECISION = DOUBLE

# Profiling
PROFILE = FALSE
TINY_PROFILE = FALSE
COMM_PROFILE = FALSE
TRACE_PROFILE = FALSE
MEM_PROFILE = FALSE
USE_GPROF = FALSE

# Performance
USE_MPI = FALSE
USE_OMP = FALSE
USE_CUDA = FALSE
USE_HIP = FALSE
USE_SYCL = FALSE

# Debugging
DEBUG = FALSE
FSANITIZER = FALSE
THREAD_SANITIZER = FALSE

# PeleC
PELE_CVODE_FORCE_YCORDER = FALSE
PELE_USE_MAGMA = FALSE
PELE_COMPILE_AJACOBIAN = FALSE
USE_MASA = FALSE
Eos_Model := Fuego
Chemistry_Model := drm19
Transport_Model := Simple

# GNU Make
# The problem sources are the parent case's, built from there; only the
# mechanism differs.
Bpack := ../NSCBC-FlameOutflow/Make.package
Blocs := ../NSCBC-FlameOutflow
PELE_HOME := ../../..
include $(PELE_HOME)/Exec/Make.PeleC
