# Makefile for mini-boltzmann-transport
# Boltzmann Transport Equation Library
#
# Reference: Pathria & Beale, Ziman, Cercignani
#

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -fPIC
LDFLAGS = -lm
AR      = ar rcs

SRCDIR  = src
INCDIR  = include
BUILDDIR = build
TESTDIR = tests

SRCS    = $(wildcard $(SRCDIR)/*.c)
OBJS    = $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRCS))
LIB     = libboltzmann.a
TEST    = $(BUILDDIR)/test_boltzmann

.PHONY: all clean test lib examples

all: lib test

lib: $(BUILDDIR) $(BUILDDIR)/$(LIB)

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

$(BUILDDIR)/$(LIB): $(OBJS)
	$(AR) $@ $^

test: $(BUILDDIR) $(BUILDDIR)/test_boltzmann
	$(BUILDDIR)/test_boltzmann

$(BUILDDIR)/test_boltzmann: $(TESTDIR)/test_boltzmann.c $(BUILDDIR)/$(LIB)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lboltzmann $(LDFLAGS) -o $@

$(BUILDDIR)/example_%: examples/example_%.c $(BUILDDIR)/$(LIB)
	$(CC) $(CFLAGS) -I$(INCDIR) $< -L$(BUILDDIR) -lboltzmann $(LDFLAGS) -o $@

examples: $(BUILDDIR)/example_conductivity $(BUILDDIR)/example_lbm_poiseuille $(BUILDDIR)/example_dsmc

clean:
	rm -rf $(BUILDDIR) $(LIB)

info:
	@echo "=== mini-boltzmann-transport ==="
	@echo "Source files: $(SRCS)"
	@echo "Objects: $(OBJS)"
	@echo "Header lines: $$(find include -name '*.h' -exec cat {} + | wc -l)"
	@echo "Source lines: $$(find src -name '*.c' -exec cat {} + | wc -l)"
	@echo "Total C lines: $$(find include src -name '*.h' -o -name '*.c' | xargs cat | wc -l)"

