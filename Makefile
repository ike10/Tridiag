# Makefile for libspline
#
# Targets:
#   all          - build shared library and test binary (default)
#   test         - build and run the test suite
#   valgrind     - run test suite under Valgrind (Linux/macOS only)
#   clean        - remove all build artifacts
#
# Platform detection: Linux -> .so, macOS -> .dylib, Windows -> .dll
# Compiler: gcc (override with CC=clang if preferred)

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -Wpedantic -O2 -fPIC
LDFLAGS := -lm

# ------------------------------------------------------------------ #
# Platform-specific shared library settings                            #
# ------------------------------------------------------------------ #
UNAME_S := $(shell uname -s 2>/dev/null || echo Windows)

ifeq ($(UNAME_S),Linux)
    LIB      := libspline.so
    SOFLAGS  := -shared -Wl,-soname,libspline.so
else ifeq ($(UNAME_S),Darwin)
    LIB      := libspline.dylib
    SOFLAGS  := -dynamiclib -install_name @rpath/libspline.dylib
else
    # Windows (MinGW / MSYS2)
    LIB      := libspline.dll
    SOFLAGS  := -shared
endif

# ------------------------------------------------------------------ #
# Source files                                                         #
# ------------------------------------------------------------------ #
LIB_SRC  := spline.c
LIB_OBJ  := spline.o
TEST_SRC := test_spline.c
TEST_BIN := test_spline

# ------------------------------------------------------------------ #
# Targets                                                              #
# ------------------------------------------------------------------ #
.PHONY: all test valgrind clean

all: $(LIB) $(TEST_BIN)

# Compile the shared library object (position-independent)
$(LIB_OBJ): $(LIB_SRC) spline.h
	$(CC) $(CFLAGS) -c $< -o $@

# Link the shared library
$(LIB): $(LIB_OBJ)
	$(CC) $(SOFLAGS) -o $@ $^ $(LDFLAGS)

# Build the test binary (links spline.c directly to avoid LD_LIBRARY_PATH issues)
$(TEST_BIN): $(TEST_SRC) $(LIB_SRC) spline.h
	$(CC) $(CFLAGS) -o $@ $(TEST_SRC) $(LIB_SRC) $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

valgrind: $(TEST_BIN)
	valgrind --leak-check=full --show-leak-kinds=all \
	         --track-origins=yes --error-exitcode=1 \
	         ./$(TEST_BIN)

clean:
	rm -f $(LIB_OBJ) $(LIB) $(TEST_BIN)
