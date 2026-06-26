# Makefile — mini-classical-thermo
# Classical Thermodynamics in C
#
# Targets:
#   make          — build the library and all examples
#   make test     — build and run all tests
#   make examples — build examples only
#   make clean    — remove build artifacts
#   make all      — library + tests + examples
#
# Reference: MIT 8.044 / Fermi / Callen

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -fPIC
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

# Directories
INCDIR   = include
SRCDIR   = src
TESTDIR  = tests
EXAMDIR  = examples
BUILDDIR = build

# Source files
SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Library
LIBNAME  = libclassicalthermo.a
LIB      = $(BUILDDIR)/$(LIBNAME)

# Test files
TESTSRCS = $(wildcard $(TESTDIR)/*.c)
TESTBINS = $(TESTSRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

# Example files
EXAMSRCS = $(wildcard $(EXAMDIR)/*.c)
EXAMBINS = $(EXAMSRCS:$(EXAMDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all clean test examples

all: $(LIB) $(TESTBINS) $(EXAMBINS)

# --- Build directory ---
$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# --- Compile object files ---
$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# --- Static library ---
$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

# --- Test binaries ---
$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lclassicalthermo $(LDFLAGS) -o $@

# --- Example binaries ---
$(BUILDDIR)/example_%: $(EXAMDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lclassicalthermo $(LDFLAGS) -o $@

# --- Run tests ---
test: $(TESTBINS)
	@echo "=== Running tests ==="
	@passed=0; failed=0; \
	for t in $(TESTBINS); do \
		echo "--- $$(basename $$t) ---"; \
		if LD_LIBRARY_PATH=$(BUILDDIR) $$t; then \
			passed=$$((passed+1)); \
		else \
			failed=$$((failed+1)); \
		fi; \
	done; \
	echo "=== $$passed passed, $$failed failed ==="; \
	[ $$failed -eq 0 ]

# --- Build examples ---
examples: $(EXAMBINS)
	@echo "=== Running examples ==="
	@for e in $(EXAMBINS); do \
		echo "--- $$(basename $$e) ---"; \
		LD_LIBRARY_PATH=$(BUILDDIR) $$e || true; \
	done

# --- Clean ---
clean:
	rm -rf $(BUILDDIR)
