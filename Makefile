# tiny-dft -- minimal DFT in C (project rules: ../CLAUDE.md, R6)
#
#   make          build the library and the apps
#   make test     build and run every test program in tests/
#   make clean

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -Wpedantic -O2 -Isrc $(shell pkg-config --cflags lapacke fftw3)
LDLIBS  := $(shell pkg-config --libs lapacke fftw3) -lm

BUILD   := build
SRC     := $(wildcard src/*/*.c)
OBJ     := $(SRC:%.c=$(BUILD)/%.o)
LIB     := $(BUILD)/libtinydft.a
APPS    := $(patsubst apps/%.c,$(BUILD)/apps/%,$(wildcard apps/*.c))
TESTS   := $(patsubst tests/%.c,$(BUILD)/tests/%,$(wildcard tests/test_*.c))

.PHONY: all test clean
all: $(LIB) $(APPS)

$(BUILD)/%.o: %.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -MMD -MP -c $< -o $@

$(LIB): $(OBJ)
	@mkdir -p $(dir $@)
	ar rcs $@ $^

$(BUILD)/apps/%: apps/%.c $(LIB)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(LIB) $(LDLIBS) -o $@

$(BUILD)/tests/%: tests/%.c tests/test_util.h $(LIB)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -Itests $< $(LIB) $(LDLIBS) -o $@

test: $(TESTS)
	@set -e; for t in $(TESTS); do ./$$t; done

clean:
	rm -rf $(BUILD)

-include $(OBJ:.o=.d)
