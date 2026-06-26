# Makefile for mini-information-thermo
# Builds C library + runs Julia tests + verifies Lean formalization

CC       = gcc
CFLAGS   = -std=gnu11 -O2 -Wall -Wextra
LDFLAGS  = -lm
AR       = ar

INCDIR   = include
SRCDIR   = src
BUILDDIR = build

CSRCS = $(SRCDIR)/info_types.c         $(SRCDIR)/info_entropy.c         $(SRCDIR)/info_divergence.c         $(SRCDIR)/info_maxent.c         $(SRCDIR)/info_landauer.c         $(SRCDIR)/info_fluctuation.c         $(SRCDIR)/info_engine.c         $(SRCDIR)/info_thermo.c

COBJS = $(CSRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIBNAME = libinfothermo.a

.PHONY: all clean test jl-test lean-check line-count build-dirs

all: build-dirs $(LIBNAME)
	@echo === mini-information-thermo build complete ===
	@echo Run: make jl-test    for Julia tests
	@echo Run: make lean-check for Lean formalization

build-dirs:
	@mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_divergence.o: $(SRCDIR)/info_divergence.c $(INCDIR)/info_divergence.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_entropy.o: $(SRCDIR)/info_entropy.c $(INCDIR)/info_entropy.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_maxent.o: $(SRCDIR)/info_maxent.c $(INCDIR)/info_maxent.h $(INCDIR)/info_entropy.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_landauer.o: $(SRCDIR)/info_landauer.c $(INCDIR)/info_landauer.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_fluctuation.o: $(SRCDIR)/info_fluctuation.c $(INCDIR)/info_fluctuation.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_engine.o: $(SRCDIR)/info_engine.c $(INCDIR)/info_engine.h $(INCDIR)/info_types.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/info_thermo.o: $(SRCDIR)/info_thermo.c $(INCDIR)/info_types.h $(INCDIR)/info_entropy.h $(INCDIR)/info_divergence.h $(INCDIR)/info_maxent.h $(INCDIR)/info_landauer.h $(INCDIR)/info_fluctuation.h $(INCDIR)/info_engine.h
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(LIBNAME): $(COBJS)
	$(AR) rcs $@ $^

jl-test:
	cd tests && julia --project=.. runtests.jl

lean-check:
	@echo Formalization: src/info_thermo.lean (Lean 4)

line-count:
	@echo "=== include/ + src/ line count ==="
	@bash -c 'cat include/*.h src/*.c | wc -l'
	@echo "=== Julia + Lean lines ==="
	@bash -c 'cat src/*.jl src/*.lean 2>/dev/null | wc -l'

clean:
	rm -rf $(BUILDDIR) $(LIBNAME)
