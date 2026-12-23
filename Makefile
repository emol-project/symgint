CC = gcc
AR = ar
FC = gfortran

# Optional LAPACK backend for gint_sym_linalg.c (default: 0 = self-contained C11 Jacobi)
# Usage: make USE_LAPACK=1
USE_LAPACK ?= 0

CFLAGS = -std=c11 -O3 -fPIC -Wall -Wextra -Wpedantic -Iinclude
FFLAGS ?= -O2
LIBS   = -lm

ifeq ($(USE_LAPACK),1)
  CFLAGS += -DGINT_USE_LAPACK
  LIBS   := -llapack -lblas $(LIBS)
endif

LDFLAGS = -shared

SRCS = \
	src/gint_tables.c \
	src/gint_boys.c \
	src/gint_poly.c \
	src/gint_basis.c \
	src/gint_basis_db.c \
	src/gint_pair.c \
	src/gint_1e.c \
	src/gint_2e.c \
	src/gint_jengine.c \
	src/gint_c2s.c \
	src/gint_mcp.c \
	src/gint_mcp_table.c \
	src/gint_rel_1e.c \
	src/gint_rel_2e.c \
	src/gint_rpair.c \
	src/gint_rkernel.c \
	src/gint_rint.c \
	src/gint_sym_linalg.c \
	src/gint_sym_rot.c \
	src/gint_sym_backend.c \
	src/gint_sym_group.c \
	src/gint_sym_orb.c \
	src/gint_sym_int.c \
	src/gint_sym_jk.c \
	src/gint_sym_rjk.c \
	src/gint_ffi.c \
	src/gint_f77.c

OBJS = $(SRCS:.c=.o)
HDRS = include/gint.h include/gint_mcp.h include/gint_rel.h include/gint_r4c.h include/gint_basis.h include/gint_sym.h include/gint_ffi.h

AR_TARGET = libsymgint.a
SO_TARGET = libsymgint.so
PREFIX   ?= /usr/local

.PHONY: all clean install test test-sym test-ffi fetch-sapporo

all: $(AR_TARGET) $(SO_TARGET)

src/%.o: src/%.c $(HDRS)
	$(CC) $(CFLAGS) -c $< -o $@

$(AR_TARGET): $(OBJS)
	$(AR) rcs $@ $^

$(SO_TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^ $(LIBS)

tests/test_gint_c: tests/test_gint_c.c $(AR_TARGET)
	$(CC) $(CFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_sym: tests/test_sym.c $(AR_TARGET)
	$(CC) $(CFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_basis_db: tests/test_basis_db.c $(AR_TARGET)
	$(CC) $(CFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_jengine: tests/test_jengine.c $(AR_TARGET)
	$(CC) $(CFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_rel: tests/test_rel.c $(AR_TARGET)
	$(CC) $(CFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_f77: tests/test_f77.f $(AR_TARGET)
	$(FC) $(FFLAGS) $< $(AR_TARGET) $(LIBS) -o $@

tests/test_f90: bindings/fortran/gint_mod.f90 tests/test_f90.f90 $(AR_TARGET)
	$(FC) $(FFLAGS) bindings/fortran/gint_mod.f90 tests/test_f90.f90 $(AR_TARGET) $(LIBS) -o $@

test-ffi: $(SO_TARGET) tests/test_f77 tests/test_f90
	./tests/test_f77
	./tests/test_f90
	python3 tests/test_python.py
	ruby tests/test_ruby.rb
	@JULIA_BIN=$$(command -v julia 2>/dev/null || ([ -x "$(HOME)/.juliaup/bin/julia" ] && echo "$(HOME)/.juliaup/bin/julia")); \
	if [ -n "$$JULIA_BIN" ]; then "$$JULIA_BIN" tests/test_julia.jl; else echo "  [SKIP] julia not installed"; fi

test: tests/test_gint_c tests/test_sym tests/test_basis_db tests/test_jengine tests/test_rel test-ffi
	./tests/test_gint_c
	./tests/test_sym tables
	./tests/test_basis_db tables
	./tests/test_jengine
	./tests/test_rel tables

test-sym: tests/test_sym
	./tests/test_sym tables

# Download official Sapporo-(DKH3)-nZP-2012 basis sets directly from Basis Set Exchange (CC0 1.0)
fetch-sapporo:
	python3 tools/fetch_bse_sapporo.py

install: all
	install -d $(DESTDIR)$(PREFIX)/lib $(DESTDIR)$(PREFIX)/include/symgint
	install -m 644 $(AR_TARGET) $(DESTDIR)$(PREFIX)/lib/
	install -m 755 $(SO_TARGET) $(DESTDIR)$(PREFIX)/lib/
	install -m 644 $(HDRS) $(DESTDIR)$(PREFIX)/include/symgint/

clean:
	rm -f $(OBJS) $(AR_TARGET) $(SO_TARGET) gint_c.mod \
	      tests/test_gint_c tests/test_sym tests/test_basis_db tests/test_jengine tests/test_rel \
	      tests/test_f77 tests/test_f90
