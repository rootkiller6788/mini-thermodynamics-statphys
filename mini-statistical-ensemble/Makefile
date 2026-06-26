# Makefile — mini-statistical-ensemble
# Reference: MIT 8.044 / Pathria Ch.1-4,7-8,15-16
#
# Targets:
#   make          — build library and examples
#   make test     — build and run all tests
#   make examples — build all example programs
#   make clean    — remove build artifacts
#   make all      — build everything (lib, tests, examples)

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g -fPIC
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

INCDIR   = include
SRCDIR   = src
TESTDIR  = tests
EXAMPLEDIR = examples
BENCHDIR = benches
BUILDDIR = build

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB      = $(BUILDDIR)/libstatensemble.a

TESTSRCS = $(wildcard $(TESTDIR)/*.c)
TESTBINS = $(TESTSRCS:$(TESTDIR)/%.c=$(BUILDDIR)/test_%)

EXAMPLESRCS = $(wildcard $(EXAMPLEDIR)/*.c)
EXAMPLEBINS = $(EXAMPLESRCS:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/example_%)

.PHONY: all test examples clean lib help

all: lib test examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

lib: $(BUILDDIR) $(LIB)

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(INCDIR)/*.h | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

test: $(TESTBINS)
	@echo "=== Running Tests ==="
	@failed=0; \
	for t in $(TESTBINS); do \
		echo "Running $$t..."; \
		$$t || failed=1; \
	done; \
	if [ $$failed -eq 0 ]; then echo "All tests passed."; \
	else echo "Some tests FAILED!"; exit 1; fi

$(BUILDDIR)/test_%: $(TESTDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lstatensemble $(LDFLAGS) -o $@

examples: $(EXAMPLEBINS)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lstatensemble $(LDFLAGS) -o $@

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "Targets: lib test examples clean all"
