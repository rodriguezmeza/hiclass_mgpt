#Some Makefile for CLASS.
#Julien Lesgourgues, 28.11.2011

.DEFAULT_GOAL := all
MDIR := $(shell pwd)
WRKDIR = $(MDIR)/build
CLASS_LIBRARY ?= libclass.a

.base: $(WRKDIR)/.config
	mkdir -p "$(WRKDIR)/lib"
	touch "$(WRKDIR)/.base"

vpath %.c source:tools:main:test
vpath %.o $(WRKDIR)
vpath %.opp $(WRKDIR)
vpath .base $(WRKDIR)

########################################################
###### LINES TO ADAPT TO YOUR PLATEFORM ################
########################################################

# your C compiler:
CC       = gcc
CXX      = $(subst clang,clang++,$(subst gcc,g++,$(CC)))
#CC       = icc
#CC       = pgcc

# your tool for creating static libraries:
AR        = ar rv

# Python interpreter and optional pip flags (e.g. --no-build-isolation).
PYTHON ?= python3
CLASS_PIP_FLAGS ?=

# your optimization flag
OPTFLAG = -O3 # Keep IEEE NaN/Inf checks used by the numerical API.
#OPTFLAG = -Ofast -ffast-math #-march=native
#OPTFLAG = -fast

# your openmp flag (comment for compiling without openmp)
OMPFLAG   = -pthread
#OMPFLAG   = -mp -mp=nonuma -mp=allcores -g
#OMPFLAG   = -openmp

# all other compilation flags
CCFLAG = -g -fPIC -MMD -MP
CXXFLAG = -std=c++11 -fpermissive -Wno-write-strings
LDFLAG = -g -fPIC

# leave blank to compile without HyRec, or put path to HyRec directory
# (with no slash at the end: e.g. hyrec or ../hyrec)
HYREC = external/HyRec2020
RECFAST = external/RecfastCLASS
HEATING = external/heating
HALOFIT = external/Halofit
HMCODE = external/HMcode
HI_CLASS_PATH = gravity_smg
-include Makefile.local
CCFLAG += -D__CLASSDIR__='"$(MDIR)"'
INCLUDES = -I../include
EXTERNAL =
vpath %.c $(RECFAST)
#CCFLAG += -DRECFAST
INCLUDES += -I../$(RECFAST)
EXTERNAL += wrap_recfast.o
HEADERFILES += $(wildcard ./$(RECFAST)/*.h)

vpath %.c $(HEATING)
#CCFLAG += -DHEATING
INCLUDES += -I../$(HEATING)
EXTERNAL += injection.o noninjection.o
HEADERFILES += $(wildcard ./$(HEATING)/*.h)

# update flags for including HyRec
ifneq ($(HYREC),)
vpath %.c $(HYREC)
CCFLAG += -DHYREC
#LDFLAGS += -DHYREC
INCLUDES += -I../$(HYREC)
EXTERNAL += hyrectools.o helium.o hydrogen.o history.o wrap_hyrec.o energy_injection.o
HEADERFILES += $(wildcard ./$(HYREC)/*.h)
endif

# eventually update flags for including gravity_smg
ifneq ($(HI_CLASS_PATH),)
vpath %.c $(HI_CLASS_PATH)
CCFLAG += -DHI_CLASS_PATH
#LDFLAGS += -DHI_CLASS_PATH
INCLUDES += -I../gravity_smg/include
EXTERNAL += input_smg.o background_smg.o perturbations_smg.o gravity_functions_smg.o gravity_models_smg.o hmcode_smg.o
endif

vpath %.c $(HALOFIT)
INCLUDES += -I../$(HALOFIT)
EXTERNAL += halofit.o
HEADERFILES += $(wildcard ./$(HALOFIT)/*.h)

vpath %.c $(HMCODE)
INCLUDES += -I../$(HMCODE)
EXTERNAL += hmcode.opp
HEADERFILES += $(wildcard ./$(HMCODE)/*.h)

include mgpt/Makefile_mgpt

# Rebuild when compiler options change, including OpenMP selection.
shell_quote = '$(subst ','"'"',$(1))'
.PHONY: FORCE
$(WRKDIR)/.config: FORCE
	@mkdir -p "$(WRKDIR)"
	@printf '%s\n' $(call shell_quote,$(CC)|$(CXX)|$(CXXFLAG)|$(OPTFLAG)|$(OMPFLAG)|$(CCFLAG)|$(LDFLAG)|$(INCLUDES)|$(EXTERNAL)) > "$@.tmp"
	@cmp -s "$@.tmp" "$@" || mv "$@.tmp" "$@"
	@$(RM) "$@.tmp"

%.o: %.c .base
	$(CC) -std=gnu99 $(OPTFLAG) $(OMPFLAG) $(CCFLAG) $(patsubst -I../%,-I%,$(INCLUDES)) -MT $@ -c $< -o $(WRKDIR)/$*.o

%.opp: %.c .base
	$(CXX) $(CXXFLAG) $(OPTFLAG) $(OMPFLAG) $(CCFLAG) $(patsubst -I../%,-I%,$(INCLUDES)) -MT $@ -c $< -o $(WRKDIR)/$*.opp

TOOLS = growTable.o dei_rkck.o sparse.o evolver_rkck.o  evolver_ndf15.o arrays.opp parser.o quadrature.o hyperspherical.opp common.o rootfinder.o trigonometric_integrals.o

SOURCE = input.o background.o thermodynamics.o perturbations.opp primordial.opp fourier.o transfer.opp harmonic.opp lensing.opp distortions.o

OUTPUT = output.o
CLASS = class.o
NATIVE_TESTS = test_background test_thermodynamics test_perturbations test_transfer test_fourier test_harmonic test_hyperspherical test_loops test_loops_omp

.PHONY: all classy rebuild-classy check-classy test-classy install-classy wheel-classy python-build-env clean
all: class $(CLASS_LIBRARY) classy

$(CLASS_LIBRARY): $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT)
	$(RM) "$@.tmp"
	$(AR) "$@.tmp" $(addprefix $(WRKDIR)/, $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT))
	mv "$@.tmp" "$@"

# Used by the setuptools backend; do not recurse into the pip targets.
python-build-env: $(CLASS_LIBRARY)
	@printf '%s\n' $(call shell_quote,CLASS_LINK_FLAGS=$(OMPFLAG) $(LDFLAG))

class: $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT) $(CLASS)
	$(CXX) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o $@ $(addprefix $(WRKDIR)/,$(notdir $^)) -lm

$(NATIVE_TESTS): %: %.o $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT)
	$(CXX) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o $@ $(addprefix $(WRKDIR)/,$(notdir $^)) -lm

test_mgpt_regression: $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT) test_mgpt_regression.o
	$(CXX) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o $@ $(addprefix $(WRKDIR)/,$(notdir $^)) -lm

.PHONY: test-mgpt
test-mgpt: class test_mgpt_regression
	$(PYTHON) test/test_mgpt_regression.py
	$(PYTHON) test/test_mgpt_symmetron.py

# CLPT/GSM reference values and CLI validation.
.PHONY: test-clpt test-gsm
test-clpt test-gsm: class
	$(PYTHON) test/test_mgpt_clpt.py

.PHONY: test-mgpt-asan test-mgpt-python
test-mgpt-asan:
	$(PYTHON) test/run_mgpt_asan.py

test-mgpt-python: classy
	PYTHONPATH="$(MDIR)/python:$$PYTHONPATH" $(PYTHON) test/test_mgpt_python.py

.PHONY: test-classy-packaging
test-classy-packaging:
	CC="$(CC)" CXX="$(CXX)" CLASS_OMP_FLAGS="$(OMPFLAG)" $(PYTHON) test/test_classy_packaging.py $(filter --no-build-isolation,$(CLASS_PIP_FLAGS))

# Source archives use the same complete manifest as wheels.
tar:
	$(PYTHON) -c 'from setuptools.build_meta import build_sdist; build_sdist("dist")'

.PHONY: test-hiclass-migration
test-hiclass-migration:
	OMP_NUM_THREADS=1 PYTHONPATH="$(MDIR)/python:$$PYTHONPATH" $(PYTHON) test/test_hiclass_migration.py


classy:
	CC="$(CC)" CXX="$(CXX)" CLASS_OMP_FLAGS="$(OMPFLAG)" $(PYTHON) -m pip install $(CLASS_PIP_FLAGS) --editable .

# Verify the installation with a fresh process and the selected interpreter.
check-classy:
	@$(PYTHON) -c 'from pathlib import Path; import sys, classy; path = Path(classy.__file__).resolve(); expected = Path(sys.argv[1]).resolve() / "python"; print("Python:", sys.executable); print("classy:", path); local = path.parent == expected; print("Local hiclass_mgpt import verified." if local else "ERROR: expected classy in " + str(expected)); sys.exit(0 if local else 1)' $(call shell_quote,$(MDIR))

# Test the installed extension without rebuilding or changing import paths.
test-classy: check-classy
	$(PYTHON) test/test_mgpt_python.py

rebuild-classy: classy
	@$(MAKE) --no-print-directory check-classy
	@printf '%s\n' 'Restart Python or your notebook kernel to load the rebuilt extension.'

install-classy:
	CC="$(CC)" CXX="$(CXX)" CLASS_OMP_FLAGS="$(OMPFLAG)" $(PYTHON) -m pip install $(CLASS_PIP_FLAGS) .

wheel-classy:
	CC="$(CC)" CXX="$(CXX)" CLASS_OMP_FLAGS="$(OMPFLAG)" $(PYTHON) -m pip wheel $(CLASS_PIP_FLAGS) --no-deps --wheel-dir dist .

clean: .base
	rm -rf $(WRKDIR);
	rm -f libclass.a class test_mgpt_regression $(NATIVE_TESTS)
	rm -f $(MDIR)/python/classy.c
	rm -rf $(MDIR)/python/build
	rm -f $(MDIR)/python/classy*.so
	rm -rf $(MDIR)/python/_classy_data/bbn $(MDIR)/python/_classy_data/hyrec $(MDIR)/python/_classy_data/external

# Rebuild objects when included MGPT/CLASS headers change.
-include $(wildcard $(WRKDIR)/*.d)

.PHONY: docs check-docs
docs:
	$(PYTHON) doc/build_manual.py
check-docs:
	$(PYTHON) doc/check_docs.py
