# Makefile for mini-quantum-statistics
# Builds C library and runs tests
#
# Usage: make        - build library and tests
#        make test   - build and run tests
#        make clean  - remove build artifacts

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -O2 -g
LDFLAGS := -lm
AR      := ar

SRC_DIR := src
INC_DIR := include
TST_DIR := tests
EXA_DIR := examples
BLD_DIR := build

SRCS    := $(wildcard $(SRC_DIR)/*.c)
OBJS    := $(patsubst $(SRC_DIR)/%.c,$(BLD_DIR)/%.o,$(SRCS))
HDRS    := $(wildcard $(INC_DIR)/*.h)

LIB     := $(BLD_DIR)/libquantumstats.a
TEST_SRC:= $(wildcard $(TST_DIR)/*.c)
TEST_BIN:= $(patsubst $(TST_DIR)/%.c,$(BLD_DIR)/%,$(TEST_SRC))
EXA_SRC := $(wildcard $(EXA_DIR)/*.c)
EXA_BIN := $(patsubst $(EXA_DIR)/%.c,$(BLD_DIR)/%,$(EXA_SRC))

.PHONY: all clean test examples

all: $(LIB) $(TEST_BIN)

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c $(HDRS) | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) -c $< -o $@

$(LIB): $(OBJS)
	$(AR) rcs $@ $^

$(BLD_DIR)/%: $(TST_DIR)/%.c $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $< -L$(BLD_DIR) -lquantumstats $(LDFLAGS) -o $@

test: $(TEST_BIN)
	@for t in $(TEST_BIN); do echo "Running $$t..."; ./$$t || exit 1; done
	@echo "All tests passed."

examples: $(EXA_BIN)

$(BLD_DIR)/%_example: $(EXA_DIR)/%.c $(LIB) | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $< -L$(BLD_DIR) -lquantumstats $(LDFLAGS) -o $@

clean:
	rm -rf $(BLD_DIR)
