# This is meant to be included by the parent Makefile
# GPU version. It is only built if the configuration file sets IF_GPU, see
# config/make.gpu_kokkos and source/gpu/README.md
ifdef IF_GPU

FPPF += -DENABLE_GPU

ifdef GPU_SINGLE
	KK_OPTS += -DQPAD_GPU_SINGLE
endif

src += gpu_interface.f03
src += simulation_gpu_class.f03

gpu_objs = kkqfield.o kkqplasma.o kkqbeam.o kkqlaser.o

# Add local path to vpath
vpath %.f03 gpu
vpath %.cpp gpu

# these must be recompiled when the module they use changes
$(builddir)/simulation_gpu_class.o : $(builddir)/gpu_interface.o
$(builddir)/main.o : $(builddir)/simulation_gpu_class.o

$(builddir)/%.o : %.cpp gpu/kkqpad.h
	@echo "[KOKKOS] $(<F)"
	@$(KK_CXX) $(KK_OPTS) -c $< -o $@

endif
