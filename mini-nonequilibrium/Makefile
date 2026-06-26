# Makefile for mini-nonequilibrium
# Non-equilibrium Thermodynamics & Statistical Physics
#
# Targets:
#   make          — build static library libnoneq.a
#   make test     — build and run all tests
#   make examples — build all examples
#   make clean    — remove built artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
AR       = ar
ARFLAGS  = rcs

INC_DIR  = include
SRC_DIR  = src
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build

INCLUDES = -I$(INC_DIR)

# Source files (.c only)
SRCS     = $(wildcard $(SRC_DIR)/*.c)
OBJS     = $(patsubst $(SRC_DIR)/%.c, $(BLD_DIR)/%.o, $(SRCS))

# Library
LIB      = $(BLD_DIR)/libnoneq.a

# Test files
TESTS    = $(wildcard $(TST_DIR)/test_*.c)
TEST_BIN = $(patsubst $(TST_DIR)/%.c, $(BLD_DIR)/%, $(TESTS))

# Example files
EXAMPLES = $(wildcard $(EXA_DIR)/*.c)
EXA_BIN  = $(patsubst $(EXA_DIR)/%.c, $(BLD_DIR)/%, $(EXAMPLES))

.PHONY: all test examples clean

all: $(LIB)

# Build directory
$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# Compile .c → .o
$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Archive → static library
$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

# Test binaries: link against library
$(BLD_DIR)/test_%: $(TST_DIR)/test_%.c $(LIB)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lnoneq -lm -o $@

# Example binaries: link against library
$(BLD_DIR)/%: $(EXA_DIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLD_DIR) -lnoneq -lm -o $@

# Build and run all tests
test: $(TEST_BIN)
	@echo "=== Running Tests ==="
	@for t in $(TEST_BIN); do \
		echo "--- $$(basename $$t) ---"; \
		LD_LIBRARY_PATH=$(BLD_DIR) ./$$t || exit 1; \
	done
	@echo "=== All tests passed ==="

# Build all examples
examples: $(EXA_BIN)

# Clean
clean:
	rm -rf $(BLD_DIR)
