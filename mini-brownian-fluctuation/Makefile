CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -Wno-unused-parameter -Wno-unused-variable -Wno-unused-function -O2 -g -Iinclude
LDFLAGS  = -lm

SRCDIR   = src
INCDIR   = include
TESTDIR  = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS     = $(wildcard $(SRCDIR)/*.c)
OBJS     = $(patsubst $(SRCDIR)/%.c,$(BUILDDIR)/%.o,$(SRCS))
TEST     = $(TESTDIR)/test_brownian.c
TESTBIN  = $(BUILDDIR)/test_brownian

.PHONY: all lib test examples clean

all: lib test

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(TESTBIN): $(OBJS) $(TEST) | $(BUILDDIR)
	$(CC) $(CFLAGS) $(TEST) $(OBJS) -o $(TESTBIN) $(LDFLAGS)

lib: $(OBJS)

test: $(TESTBIN)
	./$(TESTBIN)

examples: $(OBJS)
	@for ex in $(EXAMPLEDIR)/*.c; do \
		name=$$(basename $$ex .c); \
		echo "Building example: $$name"; \
		$(CC) $(CFLAGS) $$ex $(OBJS) -o $(BUILDDIR)/$$name $(LDFLAGS); \
	done

clean:
	rm -rf $(BUILDDIR)
