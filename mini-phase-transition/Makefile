# Makefile for mini-phase-transition
# Usage: make / make test / make examples / make clean

CC = gcc
CFLAGS = -std=c99 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/landau_theory.c \
      src/ising_1d.c \
      src/ising_2d.c \
      src/mean_field.c \
      src/monte_carlo.c \
      src/correlation.c \
      src/van_der_waals.c \
      src/ginzburg_landau.c \
      src/critical_exponents.c \
      src/finite_size.c \
      src/transfer_matrix.c \
      src/rng_utils.c \
      src/epsilon_expansion.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_landau.c tests/test_ising.c tests/test_monte_carlo.c tests/test_critical.c
TEST_BIN = $(TEST_SRC:.c=.exe)

EXAMPLE_SRC = examples/example_ising_1d.c examples/example_ising_2d_mc.c examples/example_landau.c examples/example_vdw.c
EXAMPLE_BIN = $(EXAMPLE_SRC:.c=.exe)

.PHONY: all test examples clean

all: libphasetransition.a

libphasetransition.a: $(OBJ)
	ar rcs $@ $(OBJ)

%.o: %.c include/phase_transition.h
	$(CC) $(CFLAGS) -c $< -o $@

test: $(TEST_BIN)
	@for t in $(TEST_BIN); do ./$$t || exit 1; done

$(TEST_BIN): %.exe: %.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

examples: $(EXAMPLE_BIN)

$(EXAMPLE_BIN): %.exe: %.c $(OBJ)
	$(CC) $(CFLAGS) $< $(OBJ) $(LDFLAGS) -o $@

clean:
	rm -f $(OBJ) $(TEST_BIN) $(EXAMPLE_BIN) libphasetransition.a
