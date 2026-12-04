all help default:
	@echo ""
	@echo "---------------------------------------------------------------"
	@echo "LinReTraCe Configuration, Validation, Compilation and Testsuite"
	@echo "---------------------------------------------------------------"
	@echo ""
	@echo "  Configuration:"
	@echo "    Before compilation please configure your setup by"
	@echo "    creating a custom make_include file in the root folder."
	@echo "    Examples are included in ./make_include_examples"
	@echo ""
	@echo "    FC : Fortran Compiler (ifort, mpiifort, gfortran)"
	@echo "    FCDG : Corresponding Single Core Fortran Compiler (ifort, gfortran)"
	@echo "    FFLAGS : Fortran Flags"
	@echo "    FPPFLAGS: Fortran Preprocessor Flags"
	@echo "    HDF5: library includes and links ( HDF5 > 1.12 )"
	@echo ""
	@echo "  - make validate:       validation of make_include file"
	@echo "  - make validate-clean: clean validation folder from temporary compilation objects"
	@echo ""
	@echo "  - make linretrace:     compilation of LinReTraCe"
	@echo "  - make install:        copy the binary into your ${HOME}/bin folder"
	@echo "  - make clean:          clean linretrace folder from temporary compilation objects"
	@echo ""
	@echo "  Tests (details: testsuite/README.md):"
	@echo "  - make test-list:      list the test groups and how to run them individually"
	@echo "  - make test, test-all: run all test groups, summary at the end"
	@echo "  - make test-validate:  compiler precision and HDF5 library (same as make validate)"
	@echo "  - make test-python:    Python test suite        [PATTERN=\"lwann units\"]"
	@echo "  - make test-kernel:    kernel consistency checks [MPIBIN=... MPIRUN=\"mpirun -np 3\"]"
	@echo "  - make test-kernel-reference, test-kernel-compare: kernel regression [STORE=dir]"
	@echo "  - make test-si:        end-to-end silicon test (needs BoltzTraP2); test-si-plot adds plots"
	@echo "  - make test-openmp:    check OpenMP/BLAS threading setup (warns if suboptimal)"
	@echo "  - make test-clean:     remove test output files"
	@echo ""
	@echo "  - make squeaky-clean:  run all clean commands"
	@echo ""

linretrace: binR compile make_include

binR:
	if [ ! -d bin ] ; then mkdir bin ; fi

compile: make_include
	cd src_linretrace/; make

clean:
	cd src_linretrace/; make clean
	cd src_linretrace/digamma; make clean

pristine:
	cd src_linretrace/; make clean
	cd src_linretrace/digamma; make clean
	rm -rf bin

ctags:
	ctags -R --exclude=src_linretrace/digamma --exclude=src_pp --exclude=src_linretrace/deprecated

validate: make_include
	cd testsuite/validation; make

validate-clean:
	cd testsuite/validation; make clean

# ------------------------------------------------------------------ tests
# overridable on the command line, e.g. make test-kernel MPIBIN=... MPIRUN="mpirun -np 3"
PYTHON  ?= python3
BIN     ?= bin/linretrace
STORE   ?= /tmp/lrtc_kernel_reference
WORK    ?= /tmp/lrtc_kernel_consistency
PATTERN ?=
MPIBIN  ?=
MPIRUN  ?=
TESTENV  = PYTHON="$(PYTHON)" BIN="$(BIN)" WORK="$(WORK)" MPIBIN="$(MPIBIN)" MPIRUN="$(MPIRUN)"

.PHONY: test test-all test-list test-validate test-python test-kernel \
        test-kernel-reference test-kernel-compare test-si test-si-plot test-clean

test test-all:
	@$(TESTENV) bash testsuite/run_all_tests.sh

test-list:
	@echo ""
	@echo "Test groups (testsuite/README.md describes each test):"
	@echo ""
	@echo "  validate  compiler precision, HDF5 library      make test-validate"
	@echo "  python    Python units: interfaces, meshes, ...  make test-python [PATTERN=\"lwann units\"]"
	@echo "  kernel    Fortran kernel consistency checks      make test-kernel [MPIBIN=... MPIRUN=...]"
	@echo "  si        end-to-end silicon (BoltzTraP2)        make test-si"
	@echo ""
	@echo "  make test-all runs all four; testsuite/run_all_tests.sh kernel si runs a selection."
	@echo ""
	@echo "Kernel regression against a stored reference (before / after a change):"
	@echo "  make test-kernel-reference [STORE=$(STORE)]    with the old binary"
	@echo "  make test-kernel-compare   [STORE=$(STORE)]    with the new binary"
	@echo ""

test-validate: validate

test-python:
	@PYTHON="$(PYTHON)" bash testsuite/run_python_tests.sh $(PATTERN)

test-kernel:
	@$(TESTENV) bash testsuite/run_all_tests.sh kernel

test-kernel-reference:
	$(PYTHON) testsuite/kernel/kernel_regression.py reference --binary $(BIN) --store $(STORE)

test-kernel-compare:
	$(PYTHON) testsuite/kernel/kernel_regression.py compare --binary $(BIN) --store $(STORE)

test-si:
	@$(TESTENV) bash testsuite/tests/run_si_test.sh

test-si-plot:
	@$(TESTENV) bash testsuite/tests/run_si_test.sh --plot

test-clean:
	rm -f testsuite/tests/Si_input.hdf5 testsuite/tests/Si_output.hdf5 testsuite/tests/Si_output.txt
	rm -rf $(WORK)

test-openmp:
	@echo ""
	@echo "-- Checking OpenMP / BLAS threading setup ..."
	python3 testsuite/tests/test_openmp.py; \
	  if [ $$? -ne 0 ]; then \
	    echo "-- WARNING: threading check failed (see above). Continuing."; \
	  fi
	@echo ""

test-openmp-clean:
	@echo "-- test-openmp produces no output files; nothing to clean."

squeaky-clean: clean validate-clean test-clean test-openmp-clean

install: bin/linretrace
	@echo "Creating bin folder in \$$HOME:"
	mkdir -p ${HOME}/bin
	cp bin/linretrace ${HOME}/bin
	@echo "Installation complete."
	@echo
	@echo "In order to make linretrace available execute the following command:"
	@echo "  echo 'export PATH=\"${HOME}/bin:\$$PATH\"' >> ~/.bashrc"
	@echo
	@echo "and reload the bashrc:"
	@echo "  source \$$HOME/.bashrc"
	@echo
