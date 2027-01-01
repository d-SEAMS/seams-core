// Copyright (c) d-SEAMS developers
/* Per-function contract of the stable C API, compiled as C11.
 *
 * Every function in seams.h is called with bad input here: NULL pointers,
 * zero and short lengths, a frame with a wrong box, a frame with NaN
 * coordinates, and non-finite parameters. Each call must return the
 * documented status and, on failure, a non-empty error message.
 *
 * Usage: capi_contract <symbols-list> <source-root>
 * Every name in the symbols list must be exercised, or the test fails.
 */
#define _POSIX_C_SOURCE 200809L

#include "seams.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__linux__)
#include <sys/resource.h>
#endif

#define N_MAX 1024
#define N_COVER 256

static int g_fails = 0;
static int g_checks = 0;
static const char *g_covered[N_COVER];
static int g_ncovered = 0;

static void cover(const char *name) {
  for (int i = 0; i < g_ncovered; ++i) {
    if (strcmp(g_covered[i], name) == 0) {
      return;
    }
  }
  if (g_ncovered < N_COVER) {
    g_covered[g_ncovered++] = name;
  }
}

static void fault(const char *fn, const char *what, const char *detail) {
  fprintf(stderr, "FAIL %s: %s (%s)\n", fn, what, detail);
  g_fails += 1;
}

static void truth(int ok, const char *fn, const char *what) {
  g_checks += 1;
  cover(fn);
  if (!ok) {
    fault(fn, what, seams_last_error_message());
  }
}

/* The status must match, and the thread-local message must be empty on
 * success and non-empty on failure. */
static void expect(seams_status got, seams_status want, const char *fn, const char *what) {
  g_checks += 1;
  cover(fn);
  const char *msg = seams_last_error_message();
  if (got != want) {
    char detail[512];
    snprintf(detail, sizeof detail, "got %s, want %s: %s", seams_status_string(got),
             seams_status_string(want), msg);
    fault(fn, what, detail);
    return;
  }
  if (want != SEAMS_OK && (msg == NULL || msg[0] == '\0')) {
    fault(fn, what, "no error message");
  }
  if (want == SEAMS_OK && msg != NULL && msg[0] != '\0') {
    fault(fn, what, "stale error message after success");
  }
}

/* ------------------------------------------------------------------ */
/* Frames                                                              */

static int g_n = 0;
static double g_xyz[3 * N_MAX];
static double g_box[9];
static int g_types[N_MAX];

static void ice_ic(void) {
  const int nrep = 2;
  const double a = 4.0 * 2.75 / sqrt(3.0);
  const double basis[8][3] = {{0, 0, 0},          {0.5, 0.5, 0},      {0.5, 0, 0.5},
                              {0, 0.5, 0.5},      {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25},
                              {0.75, 0.25, 0.75}, {0.25, 0.75, 0.75}};
  int at = 0;
  for (int i = 0; i < nrep; ++i) {
    for (int j = 0; j < nrep; ++j) {
      for (int k = 0; k < nrep; ++k) {
        for (int b = 0; b < 8; ++b) {
          g_xyz[3 * at] = (i + basis[b][0]) * a;
          g_xyz[3 * at + 1] = (j + basis[b][1]) * a;
          g_xyz[3 * at + 2] = (k + basis[b][2]) * a;
          g_types[at] = 1;
          at += 1;
        }
      }
    }
  }
  g_n = at;
  memset(g_box, 0, sizeof g_box);
  g_box[3] = g_box[4] = g_box[5] = nrep * a;
}

static seams_system *g_good = NULL;   /* holds the ice frame */
static seams_system *g_empty = NULL;  /* never filled */
static seams_system *g_nan = NULL;    /* only a NaN-coordinate load was tried */
static seams_system *g_badbox = NULL; /* only a wrong-box load was tried */

static void frames(void) {
  ice_ic();
  g_good = seams_system_create();
  g_empty = seams_system_create();
  g_nan = seams_system_create();
  g_badbox = seams_system_create();
  truth(g_good != NULL && g_empty != NULL && g_nan != NULL && g_badbox != NULL,
        "seams_system_create", "create returns handles");
  expect(seams_system_set_atoms(g_good, g_xyz, (size_t)g_n, g_box, 9, g_types, NULL), SEAMS_OK,
         "seams_system_set_atoms", "ice frame");

  double xyz[3 * N_MAX];
  memcpy(xyz, g_xyz, sizeof(double) * 3 * (size_t)g_n);
  xyz[7] = NAN;
  expect(seams_system_set_atoms(g_nan, xyz, (size_t)g_n, g_box, 9, NULL, NULL), SEAMS_ERR_ARG,
         "seams_system_set_atoms", "NaN coordinate");

  double box[9];
  memcpy(box, g_box, sizeof box);
  box[4] = -box[4];
  expect(seams_system_set_atoms(g_badbox, g_xyz, (size_t)g_n, box, 9, NULL, NULL),
         SEAMS_ERR_BOX, "seams_system_set_atoms", "negative edge");
}

static void frame_contract(void) {
  const char *fn = "seams_system_set_atoms";
  seams_system *sys = seams_system_create();
  double xyz[3 * N_MAX];
  double box[9];
  memcpy(xyz, g_xyz, sizeof(double) * 3 * (size_t)g_n);
  memcpy(box, g_box, sizeof box);
  const size_t n = (size_t)g_n;

  expect(seams_system_set_atoms(NULL, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_set_atoms(sys, NULL, n, box, 9, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL xyz");
  expect(seams_system_set_atoms(sys, xyz, n, NULL, 9, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL box");
  expect(seams_system_set_atoms(sys, xyz, 0, box, 9, NULL, NULL), SEAMS_ERR_RANGE, fn, "zero atoms");
  expect(seams_system_set_atoms(sys, xyz, n, box, 0, NULL, NULL), SEAMS_ERR_RANGE, fn, "zero box length");
  expect(seams_system_set_atoms(sys, xyz, n, box, 6, NULL, NULL), SEAMS_ERR_RANGE, fn, "short box length");
  expect(seams_system_set_atoms(sys, xyz, (size_t)INT32_MAX + 1u, box, 9, NULL, NULL),
         SEAMS_ERR_RANGE, fn, "count past int");
  box[3] = 0.0;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_BOX, fn, "zero edge");
  box[3] = NAN;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_BOX, fn, "NaN edge");
  box[3] = g_box[3];
  box[7] = INFINITY;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_BOX, fn, "infinite tilt");
  box[7] = 0.0;
  xyz[0] = INFINITY;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_ARG, fn, "infinite coordinate");
  xyz[0] = g_xyz[0];
  int ids[N_MAX];
  for (int i = 0; i < g_n; ++i) {
    ids[i] = i + 1;
  }
  ids[1] = 1;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, ids), SEAMS_ERR_ARG, fn, "repeated ids");
  truth(seams_system_count(sys) == 0, "seams_system_count", "failed loads leave no frame");
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, g_types, NULL), SEAMS_OK, fn, "valid frame");
  xyz[5] = NAN;
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_ERR_ARG, fn, "NaN after a frame");
  truth(seams_system_count(sys) == g_n, "seams_system_count", "failed load keeps the earlier frame");
  xyz[5] = g_xyz[5];

  fn = "seams_system_set_frame";
  expect(seams_system_set_frame(NULL, xyz, g_n, box, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_set_frame(sys, NULL, g_n, box, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL xyz");
  expect(seams_system_set_frame(sys, xyz, g_n, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL box");
  expect(seams_system_set_frame(sys, xyz, 0, box, NULL, NULL), SEAMS_ERR_RANGE, fn, "zero atoms");
  expect(seams_system_set_frame(sys, xyz, -3, box, NULL, NULL), SEAMS_ERR_RANGE, fn, "negative atoms");
  box[5] = -1.0;
  expect(seams_system_set_frame(sys, xyz, g_n, box, NULL, NULL), SEAMS_ERR_BOX, fn, "negative edge");
  box[5] = g_box[5];
  xyz[2] = NAN;
  expect(seams_system_set_frame(sys, xyz, g_n, box, NULL, NULL), SEAMS_ERR_ARG, fn, "NaN coordinate");
  xyz[2] = g_xyz[2];
  expect(seams_system_set_frame(sys, xyz, g_n, box, NULL, NULL), SEAMS_OK, fn, "valid frame");

  fn = "seams_system_set_ortho";
  const double l = g_box[3];
  expect(seams_system_set_ortho(NULL, xyz, g_n, 0, 0, 0, l, l, l, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_set_ortho(sys, NULL, g_n, 0, 0, 0, l, l, l, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL xyz");
  expect(seams_system_set_ortho(sys, xyz, 0, 0, 0, 0, l, l, l, NULL, NULL), SEAMS_ERR_RANGE, fn, "zero atoms");
  expect(seams_system_set_ortho(sys, xyz, g_n, 0, 0, 0, 0, l, l, NULL, NULL), SEAMS_ERR_BOX, fn, "zero edge");
  expect(seams_system_set_ortho(sys, xyz, g_n, NAN, 0, 0, l, l, l, NULL, NULL), SEAMS_ERR_BOX, fn, "NaN origin");
  expect(seams_system_set_ortho(sys, xyz, g_n, 0, 0, 0, l, NAN, l, NULL, NULL), SEAMS_ERR_BOX, fn, "NaN edge");
  xyz[4] = NAN;
  expect(seams_system_set_ortho(sys, xyz, g_n, 0, 0, 0, l, l, l, NULL, NULL), SEAMS_ERR_ARG, fn, "NaN coordinate");
  xyz[4] = g_xyz[4];
  expect(seams_system_set_ortho(sys, xyz, g_n, 0, 0, 0, l, l, l, NULL, NULL), SEAMS_OK, fn, "valid frame");

  fn = "seams_system_count";
  truth(seams_system_count(NULL) == 0, fn, "NULL is zero");
  truth(seams_system_count(g_empty) == 0, fn, "no frame is zero");
  truth(seams_system_count(sys) == g_n, fn, "frame count");

  fn = "seams_system_natoms";
  size_t count = 12345;
  expect(seams_system_natoms(NULL, &count), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_natoms(sys, NULL), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_system_natoms(g_empty, &count), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_system_natoms(g_nan, &count), SEAMS_ERR_STATE, fn, "NaN load left no frame");
  expect(seams_system_natoms(g_badbox, &count), SEAMS_ERR_STATE, fn, "wrong box left no frame");
  truth(count == 12345, fn, "failure leaves the output alone");
  expect(seams_system_natoms(sys, &count), SEAMS_OK, fn, "frame");
  truth(count == n, fn, "count matches");

  fn = "seams_system_destroy";
  seams_system_destroy(NULL);
  cover(fn);
  seams_system_destroy(sys);
  seams_system_destroy(sys);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void frame_io_contract(void) {
  const size_t n = (size_t)g_n;
  seams_system *sys = seams_system_create();
  double xyz[3 * N_MAX];
  double out[3 * N_MAX];
  double box[9];
  double cell[9];
  int ids[N_MAX];
  int got[N_MAX];
  memcpy(xyz, g_xyz, sizeof(double) * 3 * n);
  memcpy(box, g_box, sizeof box);

  const char *fn = "seams_system_set_positions";
  expect(seams_system_set_positions(NULL, xyz, n, NULL, 0), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_set_positions(sys, NULL, n, NULL, 0), SEAMS_ERR_NULL, fn, "NULL xyz");
  expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_ERR_STATE, fn, "no frame");
  for (int i = 0; i < g_n; ++i) {
    ids[i] = 100 + 3 * (g_n - i);
  }
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, g_types, ids), SEAMS_OK,
         "seams_system_set_atoms", "explicit ids");
  expect(seams_system_set_positions(sys, xyz, n - 1, NULL, 0), SEAMS_ERR_RANGE, fn, "count changed");
  expect(seams_system_set_positions(sys, xyz, n, box, 6), SEAMS_ERR_RANGE, fn, "short box length");
  box[4] = -1.0;
  expect(seams_system_set_positions(sys, xyz, n, box, 9), SEAMS_ERR_BOX, fn, "negative edge");
  box[4] = g_box[4];
  for (size_t k = 0; k < 3 * n; ++k) {
    xyz[k] = g_xyz[k] + 0.125;
  }
  xyz[3 * n - 1] = NAN;
  expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_ERR_ARG, fn, "NaN coordinate");
  expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
  truth(memcmp(out, g_xyz, sizeof(double) * 3 * n) == 0, fn, "failed reload keeps the frame");
  xyz[3 * n - 1] = g_xyz[3 * n - 1] + 0.125;
  box[3] += 1.0;
  expect(seams_system_set_positions(sys, xyz, n, box, 9), SEAMS_OK, fn, "new positions and cell");
  expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_OK, fn, "positions only");

  fn = "seams_system_positions";
  expect(seams_system_positions(NULL, out, 3 * n), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_positions(sys, NULL, 3 * n), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_system_positions(g_empty, out, 3 * n), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_system_positions(sys, out, 3 * n - 1), SEAMS_ERR_RANGE, fn, "short buffer");
  truth(seams_handle_error(sys)[0] != '\0', fn, "const failure reaches the handle");
  expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, fn, "frame");
  truth(memcmp(out, xyz, sizeof(double) * 3 * n) == 0, fn, "round trip");

  fn = "seams_system_box";
  expect(seams_system_box(NULL, cell, 9), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_box(sys, NULL, 9), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_system_box(sys, cell, 6), SEAMS_ERR_RANGE, fn, "short buffer");
  expect(seams_system_box(g_empty, cell, 9), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_system_box(sys, cell, 9), SEAMS_OK, fn, "frame");
  truth(memcmp(cell, box, sizeof cell) == 0, fn, "cell round trip");
  /* The sum of an edge and its tilts, less the tilts, is another double than
   * the edge in every one of these. */
  const double tilted[4][9] = {{0.0, 0.0, 0.0, 12.0, 12.0, 12.0, 5.1, 0.0, 0.0},
                               {-1.0, 0.5, 2.0, 12.0, 12.0, 12.0, -4.9, 0.0, 4.9},
                               {0.1, -0.3, 0.7, 13.7, 9.1, 7.3, 3.3, -2.9, 1.7},
                               {1.0e3, 1.0 / 3.0, 0.0, 12.0, 12.0, 12.0, 0.0, 0.1, -5.1}};
  for (int k = 0; k < 4; ++k) {
    expect(seams_system_set_positions(sys, xyz, n, tilted[k], 9), SEAMS_OK,
           "seams_system_set_positions", "triclinic cell");
    expect(seams_system_box(sys, cell, 9), SEAMS_OK, fn, "triclinic frame, new positions");
    truth(memcmp(cell, tilted[k], sizeof cell) == 0, fn, "triclinic round trip, new positions");
    expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_OK,
           "seams_system_set_positions", "triclinic cell kept");
    expect(seams_system_box(sys, cell, 9), SEAMS_OK, fn, "triclinic frame, cell kept");
    truth(memcmp(cell, tilted[k], sizeof cell) == 0, fn, "triclinic round trip, cell kept");
    expect(seams_system_set_atoms(sys, xyz, n, box, 9, g_types, ids), SEAMS_OK,
           "seams_system_set_atoms", "orthorhombic cell after a triclinic one");
    expect(seams_system_box(sys, cell, 9), SEAMS_OK, fn, "orthorhombic frame");
    truth(memcmp(cell, box, sizeof cell) == 0, fn, "round trip after a triclinic cell");
    expect(seams_system_set_atoms(sys, xyz, n, tilted[k], 9, g_types, ids), SEAMS_OK,
           "seams_system_set_atoms", "triclinic cell");
    expect(seams_system_box(sys, cell, 9), SEAMS_OK, fn, "triclinic frame, new atoms");
    truth(memcmp(cell, tilted[k], sizeof cell) == 0, fn, "triclinic round trip, new atoms");
  }

  fn = "seams_system_types";
  expect(seams_system_types(NULL, got, n), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_types(sys, NULL, n), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_system_types(g_empty, got, n), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_system_types(sys, got, n - 1), SEAMS_ERR_RANGE, fn, "short buffer");
  expect(seams_system_types(sys, got, n), SEAMS_OK, fn, "frame");
  truth(memcmp(got, g_types, sizeof(int) * n) == 0, fn, "round trip");

  fn = "seams_system_ids";
  expect(seams_system_ids(NULL, got, n), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_ids(sys, NULL, n), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_system_ids(g_empty, got, n), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_system_ids(sys, got, n - 1), SEAMS_ERR_RANGE, fn, "short buffer");
  expect(seams_system_ids(sys, got, n), SEAMS_OK, fn, "explicit ids");
  truth(memcmp(got, ids, sizeof(int) * n) == 0, fn, "explicit ids round trip");
  expect(seams_system_set_atoms(sys, g_xyz, n, g_box, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "default ids after explicit ids");
  expect(seams_system_ids(sys, got, n), SEAMS_OK, fn, "default ids");
  int sequential = 1;
  for (int i = 0; i < g_n; ++i) {
    sequential &= got[i] == i + 1;
  }
  truth(sequential, fn, "default ids are 1..n");
  int labels[N_MAX];
  expect(seams_chill_plus_n(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED, labels, n,
                            NULL),
         SEAMS_OK, "seams_chill_plus_n", "after a default-id reload");
  int cubic = 0;
  for (int i = 0; i < g_n; ++i) {
    cubic += labels[i] == SEAMS_LABEL_CUBIC;
  }
  truth(cubic == g_n, "seams_chill_plus_n", "reloaded ice is all cubic");
  expect(seams_system_set_positions(sys, g_xyz, n, NULL, 0), SEAMS_OK,
         "seams_system_set_positions", "same positions");
  expect(seams_chill_plus_n(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED, labels, n,
                            NULL),
         SEAMS_OK, "seams_chill_plus_n", "after set_positions");
  cubic = 0;
  for (int i = 0; i < g_n; ++i) {
    cubic += labels[i] == SEAMS_LABEL_CUBIC;
  }
  truth(cubic == g_n, "seams_chill_plus_n", "labels survive a position reload");
  truth(seams_handle_error(sys)[0] == '\0', "seams_handle_error", "non-const call clears the slot");

  expect(seams_system_stage_positions(NULL, 1), SEAMS_ERR_NULL, "seams_system_stage_positions",
         "NULL sys");
  expect(seams_system_stage_positions(g_empty, 1), SEAMS_OK, "seams_system_stage_positions",
         "no frame");
  expect(seams_system_stage_positions(g_empty, 0), SEAMS_OK, "seams_system_stage_positions",
         "off again");
  for (int stage = 0; stage < 2; ++stage) {
    fn = stage ? "seams_system_set_positions staged" : "seams_system_set_positions";
    expect(seams_system_stage_positions(sys, stage), SEAMS_OK, "seams_system_stage_positions",
           stage ? "on" : "off");
    expect(seams_system_set_atoms(sys, g_xyz, n, g_box, 9, g_types, NULL), SEAMS_OK,
           "seams_system_set_atoms", "before reloads");
    expect(seams_system_set_positions(sys, g_xyz, n, NULL, 0), SEAMS_OK, fn, "first reload");
    for (size_t k = 0; k < 3 * n; ++k) {
      xyz[k] = g_xyz[k] + 0.0625;
    }
    xyz[4] = INFINITY;
    expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_ERR_ARG, fn,
           "infinite coordinate after a reload");
    expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
    truth(memcmp(out, g_xyz, sizeof(double) * 3 * n) == 0, fn, "second failed reload keeps the frame");
    xyz[4] = g_xyz[4] + 0.0625;
    for (int r = 0; r < 3; ++r) {
      expect(seams_system_set_positions(sys, r % 2 ? g_xyz : xyz, n, NULL, 0), SEAMS_OK, fn,
             "repeated reloads");
    }
    expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
    truth(memcmp(out, xyz, sizeof(double) * 3 * n) == 0, fn, "last of repeated reloads is stored");
    int retyped[N_MAX];
    for (int i = 0; i < g_n; ++i) {
      retyped[i] = 1 + i % 3;
    }
    expect(seams_system_set_atoms(sys, g_xyz, n, g_box, 9, retyped, ids), SEAMS_OK,
           "seams_system_set_atoms", "new types and ids");
    expect(seams_system_set_positions(sys, xyz, n, NULL, 0), SEAMS_OK, fn, "after new types");
    expect(seams_system_types(sys, got, n), SEAMS_OK, "seams_system_types", "after new types");
    truth(memcmp(got, retyped, sizeof(int) * n) == 0, fn, "reload keeps the latest types");
    expect(seams_system_ids(sys, got, n), SEAMS_OK, "seams_system_ids", "after new ids");
    truth(memcmp(got, ids, sizeof(int) * n) == 0, fn, "reload keeps the latest ids");
    expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
    truth(memcmp(out, xyz, sizeof(double) * 3 * n) == 0, fn, "reload after new types is stored");
  }
  seams_system_destroy(sys);
}

/* The finite check reads the coordinates in vector blocks with a scalar
 * tail, so one bad value is tried at every index of a frame whose length
 * is not a multiple of any block. The largest, smallest and subnormal
 * finite values and negative zero must still pass, bit for bit. */
static void finite_scan_contract(void) {
  const size_t n = 401;
  const double box[9] = {0, 0, 0, 50.0, 50.0, 50.0, 0, 0, 0};
  const double bad[4] = {NAN, -NAN, INFINITY, -INFINITY};
  static double xyz[3 * 401];
  static double out[3 * 401];
  for (size_t k = 0; k < 3 * n; ++k) {
    xyz[k] = 0.1 * (double)(k % 401);
  }
  seams_system *sys = seams_system_create();
  expect(seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "scan frame");
  for (int stage = 0; stage < 2; ++stage) {
    seams_system_stage_positions(sys, stage);
    int rejected = 1;
    for (size_t k = 0; k < 3 * n; ++k) {
      const double keep = xyz[k];
      for (int b = 0; b < 4; ++b) {
        xyz[k] = bad[b];
        rejected &= seams_system_set_positions(sys, xyz, n, NULL, 0) == SEAMS_ERR_ARG;
        rejected &= stage || seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL) == SEAMS_ERR_ARG;
      }
      xyz[k] = keep;
    }
    truth(rejected, "seams_system_set_positions", "a non-finite value at every index");
    expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
    truth(memcmp(out, xyz, sizeof xyz) == 0, "seams_system_set_positions",
          "rejected values leave the frame");
  }
  double edge[3 * 401];
  const double finite[6] = {DBL_MAX, -DBL_MAX, DBL_MIN, 4.9406564584124654e-324, -0.0, 1.0};
  for (size_t k = 0; k < 3 * n; ++k) {
    edge[k] = finite[k % 6];
  }
  for (int stage = 0; stage < 2; ++stage) {
    seams_system_stage_positions(sys, stage);
    expect(seams_system_set_positions(sys, edge, n, NULL, 0), SEAMS_OK,
           "seams_system_set_positions", "extreme finite values");
    expect(seams_system_positions(sys, out, 3 * n), SEAMS_OK, "seams_system_positions", "frame");
    truth(memcmp(out, edge, sizeof edge) == 0, "seams_system_set_positions",
          "extreme finite values round trip");
  }
  seams_system_destroy(sys);
}

static long peak_rss_mb(void) {
#if defined(__linux__)
  struct rusage use;
  if (getrusage(RUSAGE_SELF, &use) == 0) {
    return use.ru_maxrss / 1024;
  }
#endif
  return 0;
}

/* Each file declares 99999999 atoms and holds at most one. The readers
 * used to size their buffers from that count, gigabytes for a few bytes. */
static void past_eof_contract(seams_system *sys, const char *root) {
  static const char *const files[] = {"xyz_count_past_eof.xyz", "dump_count_past_eof.lammpstrj"};
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i) {
    char path[4096];
    snprintf(path, sizeof path, "%s/tests/fixtures/malformed/%s", root, files[i]);
    const long before = peak_rss_mb();
    expect(seams_system_read(sys, path, 1, -1), SEAMS_ERR_ARG, "seams_system_read",
           "atom count past the end of the file");
    expect(seams_system_read(sys, path, 1, 1), SEAMS_ERR_ARG, "seams_system_read",
           "atom count past the end of the file, one type");
    truth(peak_rss_mb() - before < 256, "seams_system_read",
          "atom count past the end of the file allocates for the atoms present");
  }
}

/* The second of three frames has a coordinate that is no number. The message
 * says so, which tells it from a frame past the end, and the frames around it
 * are read. A frame that is not read leaves the last one in place. */
static void broken_frame_contract(seams_system *sys, const char *root) {
  static const char *const files[] = {
#ifdef SEAMS_HAS_READCON
      "con_second_frame.con",
#endif
#ifdef SEAMS_HAS_CHEMFILES
      "xyz_second_frame.xyz",
#endif
      NULL};
  const char *fn = "seams_system_read";
  for (size_t i = 0; files[i] != NULL; ++i) {
    char path[4096];
    char begins[4200];
    snprintf(path, sizeof path, "%s/tests/fixtures/malformed/%s", root, files[i]);
    snprintf(begins, sizeof begins, "cannot read frame 2 of %s: ", path);
    expect(seams_system_read(sys, path, 1, -1), SEAMS_OK, fn, "the frame before a broken one");
    truth(seams_system_count(sys) == 2, fn, "the frame before a broken one has its atoms");
    expect(seams_system_read(sys, path, 2, -1), SEAMS_ERR_ARG, fn, "a broken frame");
    truth(strncmp(seams_last_error_message(), begins, strlen(begins)) == 0, fn,
          "the message names the broken frame");
    truth(seams_system_count(sys) == 2, fn, "a broken frame keeps the last one");
    expect(seams_system_read(sys, path, 3, -1), SEAMS_OK, fn, "the frame behind a broken one");
    truth(seams_system_count(sys) == 3, fn, "the frame behind a broken one has its atoms");
    expect(seams_system_read(sys, path, 4, -1), SEAMS_ERR_RANGE, fn, "past the last frame");
    truth(strcmp(seams_last_error_message(), "frame 4 is past the last frame in this file") == 0,
          fn, "the message names the frame past the end");
    truth(seams_system_count(sys) == 3, fn, "a frame past the end keeps the last one");
    size_t nframes = 0;
    expect(seams_path_nframes(path, &nframes), SEAMS_OK, "seams_path_nframes", "a broken frame");
    truth(nframes == 3, "seams_path_nframes", "a broken frame counts");
  }
}

/* Two formats that only chemfiles reads. Every build counts the frames of these
 * files. A build without chemfiles refuses to read one, names what is missing
 * and keeps the frame it holds. */
static void chemfiles_formats_contract(seams_system *sys, const char *root) {
  static const struct {
    const char *path;
    const char *format;
    size_t frames;
    int atoms;
    double first[3]; /* the first atom of the last frame */
  } files[] = {
      {"input/traj/confined_water_40.gro", "gro", 3, 1364, {3.57, 4.88, 14.12}},
      {"tests/fixtures/two_models.pdb", "pdb", 2, 1, {4.0, 5.0, 6.0}},
  };
  const char *fn = "seams_system_read";
  for (size_t i = 0; i < sizeof files / sizeof files[0]; ++i) {
    char path[4096];
    snprintf(path, sizeof path, "%s/%s", root, files[i].path);
    size_t nframes = 0;
    expect(seams_path_nframes(path, &nframes), SEAMS_OK, "seams_path_nframes", files[i].format);
    truth(nframes == files[i].frames, "seams_path_nframes", "the frames of a GRO or PDB file");
#ifdef SEAMS_HAS_CHEMFILES
    expect(seams_system_read(sys, path, (int)files[i].frames, -1), SEAMS_OK, fn,
           "the last frame of a GRO or PDB file");
    double xyz[3 * 1364] = {0};
    const size_t n = (size_t)files[i].atoms;
    truth(seams_system_count(sys) == files[i].atoms, fn, "the atoms of the last frame");
    expect(seams_system_positions(sys, xyz, 3 * n), SEAMS_OK, "seams_system_positions",
           "the last frame of a GRO or PDB file");
    for (int k = 0; k < 3; ++k) {
      truth(fabs(xyz[k] - files[i].first[k]) < 1e-9, fn, "the last frame is the one asked for");
    }
#else
    char wanted[128];
    snprintf(wanted, sizeof wanted, "chemfiles is not in this build; %s input needs it",
             files[i].format);
    const int held = seams_system_count(sys);
    expect(seams_system_read(sys, path, 1, -1), SEAMS_ERR_ARG, fn, "a format of chemfiles");
    truth(strcmp(seams_last_error_message(), wanted) == 0, fn, "the message names chemfiles");
    truth(seams_system_count(sys) == held, fn, "a refused file keeps the frame");
#endif
  }
}

/* Four frames of a dump that names the elements of its atoms, read without a
 * type. The atoms named oxygen stay, whether the IDs count from 1 (the odd
 * frames) or have gaps. The oxygens of the last two frames have two types, which
 * a guess cannot take as one species, so the read asks for one and keeps the
 * frame it holds. */
static void oxygen_names_contract(seams_system *sys, const char *root) {
  const char *fn = "seams_system_read";
  char path[4096];
  snprintf(path, sizeof path, "%s/tests/fixtures/named_oxygens.lammpstrj", root);
  for (int frame = 1; frame <= 2; ++frame) {
    int types[2] = {0, 0};
    double xyz[6] = {0};
    expect(seams_system_read(sys, path, frame, 0), SEAMS_OK, fn, "a dump with names");
    truth(seams_system_count(sys) == 2, fn, "both atoms named oxygen stay");
    expect(seams_system_types(sys, types, 2), SEAMS_OK, "seams_system_types", "named oxygens");
    truth(types[0] == 1 && types[1] == 1, fn, "a named oxygen keeps its type");
    expect(seams_system_positions(sys, xyz, 6), SEAMS_OK, "seams_system_positions",
           "named oxygens");
    truth(xyz[0] == 1.0 && xyz[3] == 4.0, fn, "the oxygens are the first and the last atom");
  }
  for (int frame = 3; frame <= 4; ++frame) {
    char wanted[4300];
    snprintf(wanted, sizeof wanted,
             "cannot read frame %d of %s: the atoms named oxygen have the types 1, 4; "
             "ask for one type",
             frame, path);
    const int held = seams_system_count(sys);
    expect(seams_system_read(sys, path, frame, 0), SEAMS_ERR_ARG, fn, "oxygens of two types");
    truth(strcmp(seams_last_error_message(), wanted) == 0, fn, "the message names both types");
    truth(seams_system_count(sys) == held, fn, "a refused guess keeps the frame");
    expect(seams_system_read(sys, path, frame, 4), SEAMS_OK, fn, "one of the two types");
    truth(seams_system_count(sys) == 1, fn, "the atom of the type that was asked for");
  }
}

/* Three frames of a compressed dump. The cell of the third is tilted. */
static void packed_dump_contract(seams_system *sys, const char *root) {
#ifdef SEAMS_HAS_CHEMFILES
  const char *fn = "seams_system_read";
  char path[4096];
  char wanted[4300];
  snprintf(path, sizeof path, "%s/tests/fixtures/packed_cells.lammpstrj.gz", root);
  snprintf(wanted, sizeof wanted,
           "cannot read frame 3 of %s: its cell is tilted; decompress the file", path);
  size_t nframes = 0;
  expect(seams_path_nframes(path, &nframes), SEAMS_OK, "seams_path_nframes", "a compressed dump");
  truth(nframes == 3, "seams_path_nframes", "the frames of a compressed dump");
  expect(seams_system_read(sys, path, 2, -1), SEAMS_OK, fn, "a compressed dump");
  truth(seams_system_count(sys) == 2, fn, "the atoms of a compressed dump");
  expect(seams_system_read(sys, path, 3, -1), SEAMS_ERR_ARG, fn, "a tilted compressed dump");
  truth(strcmp(seams_last_error_message(), wanted) == 0, fn, "the message asks for plain text");
  truth(seams_system_count(sys) == 2, fn, "a refused frame keeps the last one");
#else
  (void)sys;
  (void)root;
#endif
}

/* Three frames of an XYZ file. The comment line of the first names columns in
 * front of the place, and a tilted cell away from the origin. The second one has
 * the place first and a straight cell. The third names no place, so no words of
 * its lines are taken for one. */
static void xyz_columns_contract(seams_system *sys, const char *root) {
  static const double cells[2][9] = {{-1.0, 0.5, 0.0, 20.0, 18.0, 16.0, 4.0, -3.0, 2.0},
                                     {0.0, 0.0, 0.0, 12.0, 11.0, 10.0, 0.0, 0.0, 0.0}};
  static const double places[2][6] = {{1.0, 2.0, 3.0, 1.5, 2.5, 3.5},
                                      {4.0, 5.0, 6.0, 4.5, 5.5, 6.5}};
  const char *fn = "seams_system_read";
  int frames = 1; /* that a build without chemfiles reads */
  char path[4096];
  snprintf(path, sizeof path, "%s/tests/fixtures/named_columns.xyz", root);
#ifdef SEAMS_HAS_CHEMFILES
  frames = 2;
#endif
  for (int frame = 1; frame <= frames; ++frame) {
    double box[9] = {0};
    double xyz[6] = {0};
    expect(seams_system_read(sys, path, frame, -1), SEAMS_OK, fn, "named columns");
    truth(seams_system_count(sys) == 2, fn, "the atoms of an XYZ file with named columns");
    expect(seams_system_box(sys, box, 9), SEAMS_OK, "seams_system_box", "named columns");
    truth(memcmp(box, cells[frame - 1], sizeof box) == 0, "seams_system_box",
          "the comment line of an XYZ file names the cell");
    expect(seams_system_positions(sys, xyz, 6), SEAMS_OK, "seams_system_positions",
           "named columns");
    truth(memcmp(xyz, places[frame - 1], sizeof xyz) == 0, "seams_system_positions",
          "the comment line of an XYZ file names the columns of the place");
  }
#ifdef SEAMS_HAS_CHEMFILES
  char wanted[4300];
  snprintf(wanted, sizeof wanted,
           "cannot read frame 3 of %s: XYZ Properties=\"species:S:1:velo:R:3\" names no column "
           "pos:R:3.",
           path);
  expect(seams_system_read(sys, path, 3, -1), SEAMS_ERR_ARG, fn, "columns without a place");
  truth(strcmp(seams_last_error_message(), wanted) == 0, fn, "the message has the list");
  truth(seams_system_count(sys) == 2, fn, "a refused frame keeps the last one");
#endif
}

/* Two waters in two frames, of which the first alone has a cell. The bond of the
 * first frame is no bond in the second, where no atom has a neighbour. Of the
 * waters the first is ice, and the hydrogens stand in for ions. */
static void no_cell_contract(seams_system *sys, const char *root) {
#ifdef SEAMS_HAS_CHEMFILES
  const char *fn = "seams_directed_hbonds";
  const int oxygen = 8;
  const int ice[6] = {1, 1, 1, 0, 0, 0};
  char path[4096];
  snprintf(path, sizeof path, "%s/tests/fixtures/cell_in_first_model.pdb", root);
  for (int frame = 1; frame <= 2; ++frame) {
    size_t n = 77;
    expect(seams_system_read(sys, path, frame, -1), SEAMS_OK, "seams_system_read",
           "two waters of a PDB file");
    truth(seams_system_count(sys) == 6, "seams_system_read", "the atoms of two waters");
    expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, &oxygen, 1, &oxygen, 1, 1, 1, NULL, 0, &n),
           SEAMS_OK, fn, "a frame with a cell and one without");
    truth(n == (frame == 1 ? 1u : 0u), fn, "a frame without a cell has no bond");
    seams_brine *front = NULL;
    int found = 77;
    expect(seams_brine_analyse(sys, ice, 6, oxygen, 1, 0, 0, &front), SEAMS_OK,
           "seams_brine_analyse", "a frame with a cell and one without");
    expect(seams_brine_fronts(front, NULL, NULL, NULL, &found), SEAMS_OK, "seams_brine_fronts",
           "a frame with a cell and one without");
    truth(found == (frame == 1), "seams_brine_analyse", "a frame without a cell has no front");
    seams_brine_destroy(front);
    int labels[6] = {7, 7, 7, 7, 7, 7};
    int bare = 0;
    expect(seams_system_symmetry(sys, 0.0, labels, 6), SEAMS_OK, "seams_system_symmetry",
           "a frame with a cell and one without");
    for (int i = 0; i < 6; ++i) {
      bare += labels[i] == -1;
    }
    truth(bare == 6, "seams_system_symmetry", "two waters have no ice label");
  }
#else
  (void)sys;
  (void)root;
#endif
}

static void read_contract(const char *root) {
  char path[4096];
  snprintf(path, sizeof path, "%s/input/traj/agi_water_tiny.lammpstrj", root);
  const char *fn = "seams_system_read";
  seams_system *sys = seams_system_create();
  expect(seams_system_read(NULL, path, 1, -1), SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_read(sys, NULL, 1, -1), SEAMS_ERR_NULL, fn, "NULL path");
  expect(seams_system_read(sys, path, 0, -1), SEAMS_ERR_RANGE, fn, "frame 0");
  expect(seams_system_read(sys, path, -2, -1), SEAMS_ERR_RANGE, fn, "negative frame");
  expect(seams_system_read(sys, "no/such/file.lammpstrj", 1, -1), SEAMS_ERR_ARG, fn, "missing file");
  expect(seams_system_read(sys, path, 1, -1), SEAMS_OK, fn, "first frame");
  const int n = seams_system_count(sys);
  expect(seams_system_read(sys, path, 100000, -1), SEAMS_ERR_RANGE, fn, "past the last frame");
  truth(seams_system_count(sys) == n, fn, "a failed read keeps the frame");

  fn = "seams_path_nframes";
  size_t nframes = 77;
  expect(seams_path_nframes(NULL, &nframes), SEAMS_ERR_NULL, fn, "NULL path");
  expect(seams_path_nframes(path, NULL), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_path_nframes("no/such/file.lammpstrj", &nframes), SEAMS_ERR_ARG, fn, "missing file");
  truth(nframes == 77, fn, "failure leaves the output alone");
  expect(seams_path_nframes(path, &nframes), SEAMS_OK, fn, "count");
  truth(nframes >= 1, fn, "at least one frame");
  snprintf(path, sizeof path, "%s/tests/fixtures/malformed/mol2_empty_counts.mol2", root);
  expect(seams_path_nframes(path, &nframes), SEAMS_ERR_ARG, fn, "MOL2 with no counts line");
  expect(seams_system_read(sys, path, 1, -1), SEAMS_ERR_ARG, "seams_system_read",
         "MOL2 with no counts line");
  truth(seams_system_count(sys) == n, "seams_system_read", "a failed MOL2 read keeps the frame");
  snprintf(path, sizeof path, "%s/tests/fixtures/malformed/mmcif_no_data.mmcif", root);
  expect(seams_path_nframes(path, &nframes), SEAMS_ERR_ARG, fn, "mmCIF with no data block");
  expect(seams_system_read(sys, path, 1, -1), SEAMS_ERR_ARG, "seams_system_read",
         "mmCIF with no data block");
  truth(seams_system_count(sys) == n, "seams_system_read",
        "a failed mmCIF read keeps the frame");
  past_eof_contract(sys, root);
  broken_frame_contract(sys, root);
  chemfiles_formats_contract(sys, root);
  oxygen_names_contract(sys, root);
  packed_dump_contract(sys, root);
  xyz_columns_contract(sys, root);
  no_cell_contract(sys, root);
  seams_system_destroy(sys);
}

/* ------------------------------------------------------------------ */
/* Metadata                                                            */

static void meta_contract(void) {
  truth(seams_abi() == SEAMS_ABI, "seams_abi", "matches header");
  truth(seams_version() == SEAMS_VERSION_NUMBER, "seams_version", "matches header");
  truth(seams_version_major() == SEAMS_VERSION_MAJOR, "seams_version_major", "matches header");
  truth(seams_version_minor() == SEAMS_VERSION_MINOR, "seams_version_minor", "matches header");
  truth(seams_version_patch() == SEAMS_VERSION_PATCH, "seams_version_patch", "matches header");
  truth(strcmp(seams_version_string(), SEAMS_VERSION_STRING) == 0, "seams_version_string",
        "matches header");
  for (int code = SEAMS_OK; code <= SEAMS_ERR_INTERNAL; ++code) {
    const char *text = seams_status_string((seams_status)code);
    truth(text != NULL && text[0] != '\0' && strcmp(text, "unknown status") != 0,
          "seams_status_string", "named code");
  }
  truth(strcmp(seams_status_string((seams_status)99), "unknown status") == 0,
        "seams_status_string", "unknown code");
  for (int label = SEAMS_LABEL_CUBIC; label <= SEAMS_LABEL_REHEX; ++label) {
    truth(strcmp(seams_label_name(label), "unknown") != 0, "seams_label_name", "named label");
  }
  truth(strcmp(seams_label_name(-1), "unknown") == 0, "seams_label_name", "negative label");
  truth(strcmp(seams_label_name(9), "unknown") == 0, "seams_label_name", "label past the end");
  for (int sym = SEAMS_RING_UNCLASSIFIED; sym <= SEAMS_RING_OTHER; ++sym) {
    truth(strcmp(seams_ring_symmetry_name(sym), "unknown") != 0, "seams_ring_symmetry_name",
          "named symmetry");
  }
  truth(strcmp(seams_ring_symmetry_name(-1), "unknown") == 0, "seams_ring_symmetry_name",
        "negative symmetry");
  truth(strcmp(seams_ring_symmetry_name(12), "unknown") == 0, "seams_ring_symmetry_name",
        "symmetry past the end");

  expect(seams_set_num_threads(-1), SEAMS_ERR_RANGE, "seams_set_num_threads", "negative width");
  truth(seams_last_error() == seams_last_error_message() ||
            strcmp(seams_last_error(), seams_last_error_message()) == 0,
        "seams_last_error", "same string as seams_last_error_message");
  truth(seams_last_error_message()[0] != '\0', "seams_last_error_message", "set after a failure");
  truth(strcmp(seams_handle_error(NULL), seams_last_error_message()) == 0, "seams_handle_error",
        "NULL reads the thread-local string");
  expect(seams_set_num_threads(1), SEAMS_OK, "seams_set_num_threads", "one thread");
  truth(seams_last_error_message()[0] == '\0', "seams_last_error_message", "cleared by success");
  truth(seams_get_num_threads() == 1, "seams_get_num_threads", "reads the stored width");
  expect(seams_set_num_threads(0), SEAMS_OK, "seams_set_num_threads", "restore the default");
  truth(seams_get_num_threads() >= 1, "seams_get_num_threads", "positive default");
  expect(seams_set_num_threads(1), SEAMS_OK, "seams_set_num_threads", "serial for the rest");

  /* A handle keeps its own message after a later call on another handle. */
  seams_neighbours *nb = NULL;
  expect(seams_neighbours_build(g_empty, 3.5, 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_ERR_STATE,
         "seams_neighbours_build", "no frame");
  expect(seams_system_natoms(g_good, &(size_t){0}), SEAMS_OK, "seams_system_natoms", "frame");
  truth(seams_handle_error(g_empty)[0] != '\0', "seams_handle_error", "message survives on the handle");
  truth(seams_handle_error(g_good)[0] == '\0', "seams_handle_error", "clean handle has no message");
}

/* ------------------------------------------------------------------ */
/* Analysis entry points that take a frame                             */

/* Probe wrappers. Each calls one entry point with sys and cutoff and a
 * caller buffer of len entries. When g_null_out is set the primary
 * output pointer is NULL. g_graph is passed where the call takes one. */
static int g_null_out = 0;
static int g_graph = SEAMS_GRAPH_CUTOFF;
static int g_ibuf[N_MAX];
static int g_ibuf2[N_MAX];
static double g_dbuf[N_MAX];
static double g_dbuf2[N_MAX];
static double g_dbuf3[N_MAX];

typedef seams_status (*probe_fn)(seams_system *sys, double cutoff, size_t len);

enum {
  P_CUTOFF = 1u,  /* the second argument is a cutoff or radius */
  P_LEN = 2u,     /* the third argument is a checked buffer length */
  P_NULLOUT = 4u, /* NULL primary output is rejected */
  P_GRAPH = 8u    /* takes a graph code */
};

static seams_status p_neighbours_build(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_neighbours *nb = NULL;
  seams_status rc = seams_neighbours_build(sys, cutoff, 0, g_graph, g_null_out ? NULL : &nb);
  seams_neighbours_destroy(nb);
  return rc;
}
static seams_status p_neighbours_knn(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_neighbours *nb = NULL;
  seams_status rc = seams_neighbours_knn(sys, 4, cutoff, 0, 1, g_null_out ? NULL : &nb);
  seams_neighbours_destroy(nb);
  return rc;
}
static seams_status p_chill(seams_system *sys, double cutoff, size_t len) {
  return seams_chill(sys, cutoff, 0, g_graph, SEAMS_CHILL_PUBLISHED, g_null_out ? NULL : g_ibuf,
                     len, NULL);
}
static seams_status p_chill_plus(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  return seams_chill_plus(sys, cutoff, 0, g_graph, SEAMS_CHILL_PUBLISHED,
                          g_null_out ? NULL : g_ibuf, NULL);
}
static seams_status p_chill_plus_n(seams_system *sys, double cutoff, size_t len) {
  int counts[9];
  return seams_chill_plus_n(sys, cutoff, 0, g_graph, SEAMS_CHILL_PUBLISHED,
                            g_null_out ? NULL : g_ibuf, len, counts);
}
static seams_status p_ql(seams_system *sys, double cutoff, size_t len) {
  return seams_ql(sys, cutoff, 0, 6, g_graph, g_null_out ? NULL : g_dbuf, len,
                  g_null_out ? NULL : g_dbuf2, len);
}
static seams_status p_q4q6(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  return seams_q4q6(sys, cutoff, 0, g_null_out ? NULL : g_dbuf, g_null_out ? NULL : g_dbuf2);
}
static seams_status p_q4q6_n(seams_system *sys, double cutoff, size_t len) {
  return seams_q4q6_n(sys, cutoff, 0, g_null_out ? NULL : g_dbuf, len,
                      g_null_out ? NULL : g_dbuf2, len);
}
static seams_status p_q6bar(seams_system *sys, double cutoff, size_t len) {
  double mean = 0, median = 0;
  int n_ice = 0;
  if (g_null_out) {
    return seams_q6bar(sys, cutoff, 0, 0.36, NULL, 0, NULL, NULL, NULL);
  }
  return seams_q6bar(sys, cutoff, 0, 0.36, g_dbuf, len, &mean, &median, &n_ice);
}
static seams_status p_tetrahedral(seams_system *sys, double cutoff, size_t len) {
  return seams_tetrahedral_order(
      sys, NULL, 0, NULL, 0, SEAMS_TETRAHEDRAL_WITHIN_CUTOFF, cutoff,
      g_null_out ? NULL : g_dbuf, len);
}
static seams_status p_lsi(seams_system *sys, double cutoff, size_t len) {
  return seams_lsi(sys, NULL, 0, NULL, 0, cutoff,
                   g_null_out ? NULL : g_dbuf, len);
}
static seams_status p_steinhardt(seams_system *sys, double cutoff, size_t len) {
  return seams_steinhardt(sys, cutoff, 0, 4, g_null_out ? NULL : g_dbuf, len, NULL, 0);
}
static seams_status p_symmetry(seams_system *sys, double cutoff, size_t len) {
  (void)cutoff;
  return seams_system_symmetry(sys, 0.0, g_null_out ? NULL : g_ibuf, len);
}
static seams_status p_rings_find(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_rings *rings = NULL;
  seams_status rc = seams_rings_find(sys, cutoff, 0, g_graph, 6, g_null_out ? NULL : &rings);
  seams_rings_destroy(rings);
  return rc;
}
static seams_status p_cages_find(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_cage_set *cages = NULL;
  seams_status rc = seams_cages_find(sys, cutoff, 0, g_graph, 0, 0, g_null_out ? NULL : &cages);
  seams_cages_destroy(cages);
  return rc;
}
static seams_status p_cages(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_cage_set *cages = NULL;
  seams_status rc = seams_cages(sys, cutoff, 0, g_graph, 0, 0, g_null_out ? NULL : &cages);
  seams_cages_destroy(cages);
  return rc;
}
static seams_status p_cages_signature(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  size_t n_cages = 0, n_atoms = 0;
  return seams_cages_signature(sys, cutoff, 0, g_graph, "hc", g_null_out ? NULL : &n_cages,
                               g_null_out ? NULL : &n_atoms);
}
static seams_status p_signature_cages(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  size_t n_cages = 0, n_atoms = 0;
  return seams_signature_cages(sys, cutoff, 0, g_graph, "ddc", g_null_out ? NULL : &n_cages,
                               g_null_out ? NULL : &n_atoms);
}
static seams_status p_signature_cages_edge(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  size_t n_cages = 0, n_atoms = 0;
  return seams_signature_cages_edge(sys, cutoff, 0, g_graph, "512", "", g_null_out ? NULL : &n_cages,
                                    g_null_out ? NULL : &n_atoms);
}
static seams_status p_brine(seams_system *sys, double cutoff, size_t len) {
  (void)cutoff;
  seams_brine *front = NULL;
  seams_status rc =
      seams_brine_analyse(sys, g_ibuf2, len, 0, 0, 4, 2, g_null_out ? NULL : &front);
  seams_brine_destroy(front);
  return rc;
}
static seams_status p_rdf(seams_system *sys, double cutoff, size_t len) {
  size_t n_out = 0;
  double volume = 0;
  return seams_rdf(sys, cutoff, 20, 0, 0, g_dbuf, g_dbuf2, g_ibuf, len,
                   g_null_out ? NULL : &n_out, &volume);
}
static seams_status p_running_cn(seams_system *sys, double cutoff, size_t len) {
  size_t n_out = 0;
  return seams_running_cn(sys, cutoff, 20, 0, 0, g_dbuf, g_dbuf2, len,
                          g_null_out ? NULL : &n_out);
}
static seams_status p_coordination(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  double cn = 0;
  return seams_coordination(sys, cutoff, 0, 1, 1, g_null_out ? NULL : &cn);
}
static seams_status p_hbonds(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  int n_bonds = 0;
  return seams_hbonds(sys, cutoff, 1, 2, 2.42, 30.0, g_null_out ? NULL : &n_bonds);
}
static seams_status p_hbond_edges(seams_system *sys, double cutoff, size_t len) {
  seams_hbond_edge *edges = NULL;
  if (!g_null_out) {
    edges = calloc(len > 0 ? len : 1, sizeof(seams_hbond_edge));
    for (size_t i = 0; i < (len > 0 ? len : 1); ++i) {
      edges[i].size = sizeof(seams_hbond_edge);
    }
  }
  size_t n_out = 0;
  seams_status rc = seams_hbond_edges(sys, cutoff, 1, 2, 2.42, 30.0,
                                      SEAMS_HBOND_EDGE_WITH_H | SEAMS_HBOND_EDGE_WITH_GEOMETRY,
                                      edges, len, g_null_out ? NULL : &n_out);
  free(edges);
  return rc;
}
static seams_status p_directed(seams_system *sys, double cutoff, size_t len) {
  const int donors[] = {1};
  const int acceptors[] = {1};
  seams_directed_hbond *edges = NULL;
  if (!g_null_out) {
    edges = calloc(len > 0 ? len : 1, sizeof(*edges));
    if (edges == NULL) {
      return SEAMS_ERR_NOMEM;
    }
    for (size_t i = 0; i < (len > 0 ? len : 1); ++i) {
      edges[i].size = sizeof(*edges);
    }
  }
  size_t n_out = 0;
  seams_status rc = seams_directed_hbonds(sys, cutoff, 2.42, 30.0, donors, 1, acceptors, 1, 2, 1,
                                          edges, len, g_null_out ? NULL : &n_out);
  free(edges);
  return rc;
}
static seams_status p_density(seams_system *sys, double cutoff, size_t len) {
  (void)cutoff;
  size_t n_out = 0;
  return seams_density_axis(sys, 0, 10, 2, g_dbuf, g_dbuf3, len, g_null_out ? NULL : &n_out);
}
static seams_status p_fingerprint(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  seams_topo *fp = NULL;
  seams_status rc = seams_fingerprint(sys, cutoff, 0, 4, g_graph, 2, 0, g_null_out ? NULL : &fp);
  seams_fingerprint_destroy(fp);
  return rc;
}
static seams_status p_contacts(seams_system *sys, double cutoff, size_t len) {
  (void)cutoff;
  (void)len;
  size_t n_pairs = 0;
  int n_cation = 0, n_anion = 0;
  if (g_null_out) {
    return seams_contact_pairs(sys, "1=cationHead", NULL, NULL, NULL);
  }
  return seams_contact_pairs(sys, "1=cationHead", &n_pairs, &n_cation, &n_anion);
}
static seams_status p_domains(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  int n_subset = 0, largest = 0;
  double percolation = 0;
  if (g_null_out) {
    return seams_domains(sys, cutoff, "1=waterO", 0, NULL, NULL, NULL);
  }
  return seams_domains(sys, cutoff, "1=waterO", 0, &n_subset, &largest, &percolation);
}
static seams_status p_prisms(seams_system *sys, double cutoff, size_t len) {
  return seams_prisms(sys, cutoff, 0, g_null_out ? NULL : g_ibuf, g_ibuf2, len);
}
static seams_status p_monolayer(seams_system *sys, double cutoff, size_t len) {
  return seams_monolayer(sys, cutoff, 0, 6, 100.0, g_null_out ? NULL : g_ibuf, len);
}
static seams_status p_coverage(seams_system *sys, double cutoff, size_t len) {
  (void)len;
  double xy = 0.0, xz = 0.0, yz = 0.0;
  if (g_null_out) {
    return seams_coverage(sys, cutoff, 0, 6, NULL, &xz, &yz);
  }
  return seams_coverage(sys, cutoff, 0, 6, &xy, &xz, &yz);
}
static seams_status p_site_table(seams_system *sys, double cutoff, size_t len) {
  (void)cutoff;
  return seams_site_table(sys, "1=waterO", g_null_out ? NULL : g_ibuf, len);
}

static seams_status passthrough_quench(const double *xyz, size_t n, const double *box9,
                                       size_t box_len, double *xyz_out, size_t xyz_out_len,
                                       double *box9_out, size_t box9_out_len, void *user_data) {
  (void)user_data;
  if (xyz == NULL || box9 == NULL || xyz_out == NULL || xyz_out_len < 3 * n || box_len != 9) {
    return SEAMS_ERR_NULL;
  }
  memcpy(xyz_out, xyz, sizeof(double) * 3 * n);
  if (box9_out != NULL && box9_out_len == 9) {
    memcpy(box9_out, box9, sizeof(double) * 9);
  }
  return SEAMS_OK;
}

static seams_status p_quenched(seams_system *sys, double cutoff, size_t len) {
  int counts_raw[9] = {0}, counts_q[9] = {0};
  int rings_raw[16] = {0}, rings_q[16] = {0};
  int h_raw = 0, h_q = 0, edge_delta = 0, ring_delta = 0, class_delta = 0;
  const size_t n = len;
  return seams_quenched_analysis(
      sys, passthrough_quench, NULL, cutoff, 0, SEAMS_GRAPH_CUTOFF, 6, 1, 2, 2.42, 30.0,
      g_null_out ? NULL : g_ibuf, n, g_null_out ? NULL : g_ibuf2, n, counts_raw, counts_q,
      rings_raw, rings_q, 16, &h_raw, &h_q, &edge_delta, &ring_delta, &class_delta);
}

/* need is the shortest accepted buffer length for P_LEN probes. */
static void probe(const char *fn, probe_fn f, unsigned flags, size_t need) {
  const size_t len = need > 0 ? need : (size_t)g_n;
  expect(f(NULL, 3.5, len), SEAMS_ERR_NULL, fn, "NULL frame");
  expect(f(g_empty, 3.5, len), SEAMS_ERR_STATE, fn, "frame never filled");
  expect(f(g_nan, 3.5, len), SEAMS_ERR_STATE, fn, "frame load rejected a NaN coordinate");
  expect(f(g_badbox, 3.5, len), SEAMS_ERR_STATE, fn, "frame load rejected a wrong box");
  if (flags & P_CUTOFF) {
    expect(f(g_good, NAN, len), SEAMS_ERR_RANGE, fn, "NaN cutoff");
    expect(f(g_good, INFINITY, len), SEAMS_ERR_RANGE, fn, "infinite cutoff");
    expect(f(g_good, 0.0, len), SEAMS_ERR_RANGE, fn, "zero cutoff");
    expect(f(g_good, -3.5, len), SEAMS_ERR_RANGE, fn, "negative cutoff");
  }
  if (flags & P_LEN) {
    expect(f(g_good, 3.5, 0), SEAMS_ERR_RANGE, fn, "zero length");
    expect(f(g_good, 3.5, len - 1), SEAMS_ERR_RANGE, fn, "short length");
  }
  if (flags & P_NULLOUT) {
    g_null_out = 1;
    expect(f(g_good, 3.5, len), SEAMS_ERR_NULL, fn, "NULL output");
    g_null_out = 0;
  }
  if (flags & P_GRAPH) {
    g_graph = 99;
    expect(f(g_good, 3.5, len), SEAMS_ERR_ARG, fn, "unknown graph");
    g_graph = SEAMS_GRAPH_CUTOFF;
  }
  expect(f(g_good, 3.5, len), SEAMS_OK, fn, "valid call");
}

static void hydrogen_frame_contract(void) {
  const char *fn = "seams_system_set_hydrogen_frame";
  const double heavy[] = {0, 0, 0, 2.8, 0, 0};
  const double hydrogen[] = {1, 0, 0};
  const int types[] = {1, 1};
  const int htypes[] = {2};
  const int mols[] = {1, 2};
  const int hmols[] = {1};
  const double box[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  seams_system *sys = seams_system_create();
  expect(seams_system_set_hydrogen_frame(NULL, heavy, 2, types, NULL, mols, hydrogen, 1, htypes,
                                         NULL, hmols, box, 9),
         SEAMS_ERR_NULL, fn, "NULL sys");
  expect(seams_system_set_hydrogen_frame(sys, NULL, 2, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, box, 9),
         SEAMS_ERR_NULL, fn, "NULL heavy coordinates");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, NULL, 9),
         SEAMS_ERR_NULL, fn, "NULL box");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 0, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, box, 9),
         SEAMS_ERR_RANGE, fn, "zero heavies");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, NULL, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, box, 9),
         SEAMS_ERR_NULL, fn, "NULL heavy types");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, types, NULL, mols, NULL, 1, htypes, NULL,
                                         hmols, box, 9),
         SEAMS_ERR_NULL, fn, "NULL hydrogen coordinates");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, box, 6),
         SEAMS_ERR_RANGE, fn, "short box");
  double bad[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  bad[3] = 0;
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, bad, 9),
         SEAMS_ERR_BOX, fn, "zero edge");
  expect(seams_system_set_hydrogen_frame(sys, heavy, 2, types, NULL, mols, hydrogen, 1, htypes, NULL,
                                         hmols, box, 9),
         SEAMS_OK, fn, "linear water");
  truth(seams_system_count(sys) == 3, fn, "three atoms");
  seams_system_destroy(sys);
}

static seams_system *small_frame(const double *xyz, size_t n, double edge) {
  const double box[9] = {0, 0, 0, edge, edge, edge, 0, 0, 0};
  seams_system *sys = seams_system_create();
  if (sys != NULL && seams_system_set_atoms(sys, xyz, n, box, 9, NULL, NULL) != SEAMS_OK) {
    seams_system_destroy(sys);
    return NULL;
  }
  return sys;
}

static void csr_fails(const int *offsets, size_t offsets_len, const int *columns,
                      size_t columns_len, int max_depth, const seams_system *geometry,
                      seams_status want, const char *what) {
  static int sentinel;
  seams_rings *out = (seams_rings *)(void *)&sentinel;
  expect(seams_rings_from_csr(offsets, offsets_len, columns, columns_len, max_depth, geometry,
                              &out),
         want, "seams_rings_from_csr", what);
  truth(out == NULL, "seams_rings_from_csr", "a failed call leaves *out NULL");
}

/* Every rejected input of seams_rings_from_csr and seams_rings_winding. */
static void explicit_graph_contract(void) {
  const size_t over = (size_t)INT_MAX + 1;
  const int off[4] = {0, 1, 2, 3};
  const int col[3] = {1, 2, 0};
  const int off_late[4] = {1, 1, 2, 3};
  const int off_short[4] = {0, 1, 2, 2};
  const int off_back[4] = {0, 2, 1, 3};
  const int col_out[3] = {1, 2, 3};
  const int col_neg[3] = {1, 2, -1};
  expect(seams_rings_from_csr(off, 4, col, 3, 3, NULL, NULL), SEAMS_ERR_NULL,
         "seams_rings_from_csr", "NULL output");
  csr_fails(NULL, 4, col, 3, 3, NULL, SEAMS_ERR_NULL, "NULL offsets");
  csr_fails(off, 4, NULL, 3, 3, NULL, SEAMS_ERR_NULL, "NULL columns with a count");
  csr_fails(off, 0, col, 3, 3, NULL, SEAMS_ERR_RANGE, "no offsets");
  csr_fails(off, over + 1, col, 3, 3, NULL, SEAMS_ERR_RANGE, "vertex count above INT_MAX");
  csr_fails(off, 4, col, over, 3, NULL, SEAMS_ERR_RANGE, "column count above INT_MAX");
  csr_fails(off, 4, col, 3, 2, NULL, SEAMS_ERR_RANGE, "max_depth below 3");
  csr_fails(off, 4, col, 3, 13, NULL, SEAMS_ERR_RANGE, "max_depth above 12");
  csr_fails(off, 4, col, 3, 3, g_empty, SEAMS_ERR_STATE, "geometry never filled");
  csr_fails(off, 4, col, 3, 3, g_good, SEAMS_ERR_RANGE, "geometry atom count differs");
  csr_fails(off_late, 4, col, 3, 3, NULL, SEAMS_ERR_ARG, "offsets do not start at zero");
  csr_fails(off_short, 4, col, 3, 3, NULL, SEAMS_ERR_ARG, "offsets do not span the columns");
  csr_fails(off_back, 4, col, 3, 3, NULL, SEAMS_ERR_ARG, "offsets decrease");
  csr_fails(off, 4, col_out, 3, 3, NULL, SEAMS_ERR_ARG, "column past the last vertex");
  csr_fails(off, 4, col_neg, 3, 3, NULL, SEAMS_ERR_ARG, "negative column");

  const char *fn = "seams_rings_winding";
  int winding[1] = {0};
  int contractible[1] = {0};
  seams_rings *bare = NULL;
  expect(seams_rings_from_csr(off, 4, col, 3, 3, NULL, &bare), SEAMS_OK,
         "seams_rings_from_csr", "triangle without geometry");
  expect(seams_rings_winding(bare, 0, winding, 1, contractible, 1), SEAMS_ERR_STATE, fn,
         "rings without geometry");
  seams_rings_destroy(bare);

  const double triangle[9] = {1, 4, 4, 4, 4, 4, 7, 4, 4};
  seams_system *sys = small_frame(triangle, 3, 9.0);
  seams_rings *rings = NULL;
  truth(sys != NULL, fn, "triangle frame");
  expect(seams_rings_from_csr(off, 4, col, 3, 3, sys, &rings), SEAMS_OK,
         "seams_rings_from_csr", "triangle with geometry");
  expect(seams_rings_winding(NULL, 0, winding, 1, contractible, 1), SEAMS_ERR_NULL, fn,
         "NULL rings");
  expect(seams_rings_winding(rings, 0, NULL, 1, NULL, 1), SEAMS_ERR_NULL, fn,
         "both outputs NULL");
  expect(seams_rings_winding(rings, -1, winding, 1, contractible, 1), SEAMS_ERR_RANGE, fn,
         "negative axis");
  expect(seams_rings_winding(rings, 3, winding, 1, contractible, 1), SEAMS_ERR_RANGE, fn,
         "axis past z");
  expect(seams_rings_winding(rings, 0, winding, 0, contractible, 1), SEAMS_ERR_RANGE, fn,
         "short winding buffer");
  expect(seams_rings_winding(rings, 0, winding, 1, contractible, 0), SEAMS_ERR_RANGE, fn,
         "short contractible buffer");
  expect(seams_rings_winding(rings, 0, NULL, 0, contractible, 1), SEAMS_OK, fn,
         "contractible only");
  truth(contractible[0] == 0, fn, "the triangle winds once");
  expect(seams_rings_winding(rings, 0, winding, 1, NULL, 0), SEAMS_OK, fn, "winding only");
  truth(winding[0] == 1, fn, "the triangle winds +1 along x");
  seams_rings_destroy(rings);
  seams_system_destroy(sys);
}

/* Every rejected input of seams_tetrahedral_order and seams_lsi that the
 * generic probe does not reach. */
static void local_order_contract(void) {
  const size_t over = (size_t)INT_MAX + 1;
  const int centre[1] = {0};
  const int negative[1] = {-1};
  int outside[1];
  outside[0] = g_n;
  double value[1] = {0};
  const int near4 = SEAMS_TETRAHEDRAL_NEAREST_FOUR;

  const char *fn = "seams_tetrahedral_order";
  expect(seams_tetrahedral_order(g_good, NULL, 1, NULL, 0, near4, 0.0, value, 1), SEAMS_ERR_NULL,
         fn, "NULL centres with a count");
  expect(seams_tetrahedral_order(g_good, centre, 1, NULL, 1, near4, 0.0, value, 1),
         SEAMS_ERR_NULL, fn, "NULL partners with a count");
  expect(seams_tetrahedral_order(g_good, centre, over, NULL, 0, near4, 0.0, value, 1),
         SEAMS_ERR_RANGE, fn, "centre count above INT_MAX");
  expect(seams_tetrahedral_order(g_good, centre, 1, centre, over, near4, 0.0, value, 1),
         SEAMS_ERR_RANGE, fn, "partner count above INT_MAX");
  expect(seams_tetrahedral_order(g_good, centre, 1, NULL, 0, 2, 0.0, value, 1), SEAMS_ERR_ARG,
         fn, "unknown convention");
  expect(seams_tetrahedral_order(g_good, centre, 1, NULL, 0, -1, 0.0, value, 1), SEAMS_ERR_ARG,
         fn, "negative convention");
  expect(seams_tetrahedral_order(g_good, outside, 1, NULL, 0, near4, 0.0, value, 1),
         SEAMS_ERR_ARG, fn, "centre past the last atom");
  expect(seams_tetrahedral_order(g_good, negative, 1, NULL, 0, near4, 0.0, value, 1),
         SEAMS_ERR_ARG, fn, "negative centre");
  expect(seams_tetrahedral_order(g_good, centre, 1, outside, 1, near4, 0.0, value, 1),
         SEAMS_ERR_ARG, fn, "partner past the last atom");
  expect(seams_tetrahedral_order(g_good, centre, 1, NULL, 0, near4, NAN, value, 1), SEAMS_OK, fn,
         "nearest four ignores the cutoff");

  const double stacked[15] = {50, 50, 50, 50, 50, 50, 52, 50, 50, 50, 52, 50, 50, 50, 52};
  seams_system *sys = small_frame(stacked, 5, 100.0);
  truth(sys != NULL, fn, "coincident frame");
  expect(seams_tetrahedral_order(sys, centre, 1, NULL, 0, near4, 0.0, value, 1), SEAMS_ERR_ARG,
         fn, "partner on the centre");

  fn = "seams_lsi";
  expect(seams_lsi(g_good, NULL, 1, NULL, 0, 3.5, value, 1), SEAMS_ERR_NULL, fn,
         "NULL centres with a count");
  expect(seams_lsi(g_good, centre, 1, NULL, 1, 3.5, value, 1), SEAMS_ERR_NULL, fn,
         "NULL partners with a count");
  expect(seams_lsi(g_good, centre, over, NULL, 0, 3.5, value, 1), SEAMS_ERR_RANGE, fn,
         "centre count above INT_MAX");
  expect(seams_lsi(g_good, centre, 1, centre, over, 3.5, value, 1), SEAMS_ERR_RANGE, fn,
         "partner count above INT_MAX");
  expect(seams_lsi(g_good, outside, 1, NULL, 0, 3.5, value, 1), SEAMS_ERR_ARG, fn,
         "centre past the last atom");
  expect(seams_lsi(g_good, negative, 1, NULL, 0, 3.5, value, 1), SEAMS_ERR_ARG, fn,
         "negative centre");
  expect(seams_lsi(g_good, centre, 1, outside, 1, 3.5, value, 1), SEAMS_ERR_ARG, fn,
         "partner past the last atom");
  expect(seams_lsi(sys, centre, 1, NULL, 0, 3.5, value, 1), SEAMS_ERR_ARG, fn,
         "partner on the centre");
  seams_system_destroy(sys);
}

static void analysis_contract(void) {
  const unsigned C = P_CUTOFF, L = P_LEN, O = P_NULLOUT, G = P_GRAPH;
  for (int i = 0; i < g_n; ++i) {
    g_ibuf2[i] = i % 2;
  }
  probe("seams_neighbours_build", p_neighbours_build, C | O | G, 0);
  probe("seams_neighbours_knn", p_neighbours_knn, C | O, 0);
  probe("seams_chill", p_chill, C | L | O | G, 0);
  probe("seams_chill_plus", p_chill_plus, C | O | G, 0);
  probe("seams_chill_plus_n", p_chill_plus_n, C | L | O | G, 0);
  probe("seams_ql", p_ql, C | L | O | G, 0);
  probe("seams_q4q6", p_q4q6, C | O, 0);
  probe("seams_q4q6_n", p_q4q6_n, C | L | O, 0);
  probe("seams_q6bar", p_q6bar, C | L | O, 0);
  probe("seams_tetrahedral_order", p_tetrahedral, C | L | O, 0);
  probe("seams_lsi", p_lsi, C | L | O, 0);
  probe("seams_steinhardt", p_steinhardt, C | L | O, 0);
  probe("seams_system_symmetry", p_symmetry, L | O, 0);
  probe("seams_rings_find", p_rings_find, C | O | G, 0);
  probe("seams_cages_find", p_cages_find, C | O | G, 0);
  probe("seams_cages", p_cages, C | O | G, 0);
  probe("seams_cages_signature", p_cages_signature, C | O | G, 0);
  probe("seams_signature_cages", p_signature_cages, C | O | G, 0);
  probe("seams_signature_cages_edge", p_signature_cages_edge, C | O | G, 0);
  probe("seams_brine_analyse", p_brine, L | O, 0);
  probe("seams_rdf", p_rdf, C | L | O, 20);
  probe("seams_running_cn", p_running_cn, C | L | O, 20);
  probe("seams_coordination", p_coordination, C | O, 0);
  probe("seams_hbonds", p_hbonds, C | O, 0);
  probe("seams_hbond_edges", p_hbond_edges, C | O, (size_t)g_n);
  probe("seams_directed_hbonds", p_directed, C | O, 8);
  probe("seams_density_axis", p_density, L | O, 10);
  probe("seams_quenched_analysis", p_quenched, C | O, (size_t)g_n);
  probe("seams_fingerprint", p_fingerprint, C | O | G, 0);
  probe("seams_contact_pairs", p_contacts, O, 0);
  probe("seams_domains", p_domains, C | O, 0);
  probe("seams_prisms", p_prisms, C | L | O, 7);
  probe("seams_monolayer", p_monolayer, C | L | O, 7);
  probe("seams_coverage", p_coverage, C | O, 0);
  probe("seams_site_table", p_site_table, L | O, 0);

  for (int i = 0; i <= g_n; ++i) {
    g_ibuf[i] = 0;
  }
  seams_rings *explicit_rings = NULL;
  expect(seams_rings_from_csr(g_ibuf, (size_t)g_n + 1, NULL, 0, 6,
                              g_good, &explicit_rings),
         SEAMS_OK, "seams_rings_from_csr", "empty explicit graph");
  expect(seams_rings_winding(explicit_rings, 0, g_ibuf, (size_t)g_n,
                             g_ibuf2, (size_t)g_n),
         SEAMS_OK, "seams_rings_winding", "empty winding list");
  seams_rings_destroy(explicit_rings);
  explicit_graph_contract();
  local_order_contract();

  /* Arguments the generic probe does not reach. */
  size_t a = 0, b = 0;
  expect(seams_cages_signature(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, NULL, &a, &b), SEAMS_ERR_NULL,
         "seams_cages_signature", "NULL spec");
  expect(seams_contact_pairs(g_good, NULL, &a, NULL, NULL), SEAMS_ERR_NULL, "seams_contact_pairs",
         "NULL spec");
  expect(seams_domains(g_good, 3.5, NULL, 0, NULL, &(int){0}, NULL), SEAMS_ERR_NULL,
         "seams_domains", "NULL spec");
  expect(seams_domains(g_good, 3.5, "1=waterO", 7, NULL, &(int){0}, NULL), SEAMS_ERR_ARG,
         "seams_domains", "unknown subset");
  expect(seams_site_table(g_good, NULL, g_ibuf, (size_t)g_n), SEAMS_ERR_NULL, "seams_site_table",
         "NULL spec");
  expect(seams_chill(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 9, g_ibuf, (size_t)g_n, NULL),
         SEAMS_ERR_ARG, "seams_chill", "unknown rule");
  expect(seams_chill_plus_n(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 9, g_ibuf, (size_t)g_n, NULL),
         SEAMS_ERR_ARG, "seams_chill_plus_n", "unknown rule");
  expect(seams_ql(g_good, 3.5, 0, 5, SEAMS_GRAPH_CUTOFF, g_dbuf, (size_t)g_n, NULL, 0),
         SEAMS_ERR_RANGE, "seams_ql", "unsupported order");
  expect(seams_q6bar(g_good, 3.5, 0, NAN, NULL, 0, &(double){0}, NULL, NULL), SEAMS_ERR_RANGE,
         "seams_q6bar", "NaN ice cut");
  expect(seams_rings_find(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 2, &(seams_rings *){NULL}),
         SEAMS_ERR_RANGE, "seams_rings_find", "ring size below 3");
  expect(seams_rings_find(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 13, &(seams_rings *){NULL}),
         SEAMS_ERR_RANGE, "seams_rings_find", "ring size above 12");
  expect(seams_neighbours_build(g_good, 3.5, 0, SEAMS_GRAPH_SEEDED, &(seams_neighbours *){NULL}),
         SEAMS_ERR_ARG, "seams_neighbours_build", "seeded graph is cages only");
  expect(seams_neighbours_knn(g_good, 0, 3.5, 0, 1, &(seams_neighbours *){NULL}), SEAMS_ERR_RANGE,
         "seams_neighbours_knn", "zero k");
  expect(seams_brine_analyse(g_good, NULL, (size_t)g_n, 0, 0, 4, 2, &(seams_brine *){NULL}),
         SEAMS_ERR_NULL, "seams_brine_analyse", "NULL ice flags");
  expect(seams_brine_analyse(g_good, g_ibuf2, (size_t)g_n + 1, 0, 0, 4, 2, &(seams_brine *){NULL}),
         SEAMS_ERR_RANGE, "seams_brine_analyse", "long ice flags");
  expect(seams_brine_analyse(g_good, g_ibuf2, (size_t)g_n, 0, 0, 4, 3, &(seams_brine *){NULL}),
         SEAMS_ERR_RANGE, "seams_brine_analyse", "axis 3");
  expect(seams_density_axis(g_good, 0, 10, -1, g_dbuf, g_dbuf3, 10, &a), SEAMS_ERR_RANGE,
         "seams_density_axis", "negative axis");
  expect(seams_hbonds(g_good, 3.5, 1, 0, 2.42, 30.0, &(int){0}), SEAMS_ERR_ARG, "seams_hbonds",
         "hydrogen type 0");
  expect(seams_hbonds(g_good, 3.5, 1, 2, NAN, 30.0, &(int){0}), SEAMS_ERR_RANGE, "seams_hbonds",
         "NaN distance cutoff");
  {
    size_t hb_n = 0;
    seams_hbond_edge hb_row[1];
    hb_row[0].size = sizeof(hb_row[0]);
    expect(seams_hbond_edges(g_good, 3.5, 1, 2, 2.42, 30.0, SEAMS_HBOND_EDGE_WITH_H, NULL, 0,
                             &hb_n),
           SEAMS_OK, "seams_hbond_edges", "query mode");
    expect(seams_hbond_edges(g_good, 3.5, 1, 2, 2.42, 30.0, 7, hb_row, 1, &hb_n), SEAMS_ERR_ARG,
           "seams_hbond_edges", "unknown fields");
    hb_row[0].size = 0;
    expect(seams_hbond_edges(g_good, 3.5, 1, 2, 2.42, 30.0, SEAMS_HBOND_EDGE_WITH_H, hb_row, 1,
                             &hb_n),
           SEAMS_ERR_ARG, "seams_hbond_edges", "zero struct size");
    hb_row[0].size = 2;
    expect(seams_hbond_edges(g_good, 3.5, 1, 2, 2.42, 30.0, SEAMS_HBOND_EDGE_WITH_H, hb_row, 1,
                             &hb_n),
           SEAMS_ERR_ARG, "seams_hbond_edges", "tiny struct size");
    hb_row[0].size = sizeof(hb_row[0]);
    if (hb_n > 0) {
      expect(seams_hbond_edges(g_good, 3.5, 1, 2, 2.42, 30.0, SEAMS_HBOND_EDGE_WITH_H, hb_row,
                               hb_n - 1, &hb_n),
             SEAMS_ERR_RANGE, "seams_hbond_edges", "short edge buffer");
    }
  }
  {
    int counts_raw[9] = {0}, counts_q[9] = {0};
    int rings_raw[16] = {0}, rings_q[16] = {0};
    int h_raw = 0, h_q = 0, ed = 0, rd = 0, cd = 0;
    expect(seams_quenched_analysis(g_good, passthrough_quench, NULL, 3.5, 0, SEAMS_GRAPH_CUTOFF, 2,
                                   1, 2, 2.42, 30.0, g_ibuf, (size_t)g_n, g_ibuf2, (size_t)g_n,
                                   counts_raw, counts_q, rings_raw, rings_q, 16, &h_raw, &h_q,
                                   &ed, &rd, &cd),
           SEAMS_ERR_RANGE, "seams_quenched_analysis", "max_depth 2");
    expect(seams_quenched_analysis(g_good, passthrough_quench, NULL, 3.5, 0, SEAMS_GRAPH_CUTOFF,
                                   13, 1, 2, 2.42, 30.0, g_ibuf, (size_t)g_n, g_ibuf2, (size_t)g_n,
                                   counts_raw, counts_q, rings_raw, rings_q, 16, &h_raw, &h_q,
                                   &ed, &rd, &cd),
           SEAMS_ERR_RANGE, "seams_quenched_analysis", "max_depth 13");
    expect(seams_quenched_analysis(g_good, passthrough_quench, NULL, 3.5, 0, SEAMS_GRAPH_CUTOFF,
                                   INT_MAX, 1, 2, 2.42, 30.0, g_ibuf, (size_t)g_n, g_ibuf2,
                                   (size_t)g_n, counts_raw, counts_q, rings_raw, rings_q, 16,
                                   &h_raw, &h_q, &ed, &rd, &cd),
           SEAMS_ERR_RANGE, "seams_quenched_analysis", "max_depth INT_MAX");
    expect(seams_quenched_analysis(g_good, passthrough_quench, NULL, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6,
                                   1, 0, 2.42, 30.0, g_ibuf, (size_t)g_n, g_ibuf2, (size_t)g_n,
                                   counts_raw, counts_q, rings_raw, rings_q, 16, &h_raw, &h_q,
                                   &ed, &rd, &cd),
           SEAMS_ERR_ARG, "seams_quenched_analysis", "hydrogen type 0");
  }
  {
    double xy = 0.0, xz = 0.0, yz = 0.0;
    expect(seams_coverage(g_good, 3.5, 0, 2, &xy, &xz, &yz), SEAMS_ERR_RANGE, "seams_coverage",
           "depth below 3");
    expect(seams_coverage(g_good, 3.5, 0, 7, &xy, &xz, &yz), SEAMS_ERR_RANGE, "seams_coverage",
           "depth above 6");
    expect(seams_coverage(g_good, 3.5, 0, 6, &xy, NULL, &yz), SEAMS_ERR_NULL, "seams_coverage",
           "NULL xz");
    expect(seams_coverage(g_good, 3.5, 0, 6, &xy, &xz, NULL), SEAMS_ERR_NULL, "seams_coverage",
           "NULL yz");
  }
  expect(seams_monolayer(g_good, 3.5, 0, 6, NAN, g_ibuf, 7), SEAMS_ERR_RANGE, "seams_monolayer",
         "NaN sheet area");
  expect(seams_monolayer(g_good, 3.5, 0, 6, 0.0, g_ibuf, 7), SEAMS_ERR_RANGE, "seams_monolayer",
         "zero sheet area");
  expect(seams_prisms(g_good, 3.5, 0, g_ibuf, NULL, 7), SEAMS_ERR_NULL, "seams_prisms",
         "NULL imperfect");
  expect(seams_q4q6_n(g_good, 3.5, 0, g_dbuf, (size_t)g_n, g_dbuf2, 1), SEAMS_ERR_RANGE,
         "seams_q4q6_n", "short q6 with a full q4");
  expect(seams_q4q6_n(g_good, 3.5, 0, NULL, 0, g_dbuf2, (size_t)g_n), SEAMS_OK, "seams_q4q6_n",
         "q6 alone");

  /* The length-checked spellings agree with the ABI 1 ones. */
  int a_labels[N_MAX], b_labels[N_MAX];
  expect(seams_chill_plus(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED, a_labels, NULL),
         SEAMS_OK, "seams_chill_plus", "reference");
  expect(seams_chill_plus_n(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED, b_labels,
                            (size_t)g_n, NULL),
         SEAMS_OK, "seams_chill_plus_n", "same frame");
  truth(memcmp(a_labels, b_labels, sizeof(int) * (size_t)g_n) == 0, "seams_chill_plus_n",
        "labels match seams_chill_plus");
}

/* ------------------------------------------------------------------ */
/* Result handles                                                      */

/* The cutoff graph of the frame in sys must build, and its rows must hold
 * want neighbours together. */
static void expect_listed(seams_system *sys, double cutoff, size_t want, const char *what) {
  const char *fn = "seams_neighbours_build";
  seams_neighbours *nb = NULL;
  expect(seams_neighbours_build(sys, cutoff, 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_OK, fn, what);
  if (nb == NULL) {
    return;
  }
  size_t n_off = 0, nnz = 0;
  expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK,
         "seams_neighbours_copy", what);
  if (nnz != want) {
    char detail[64];
    snprintf(detail, sizeof detail, "%lu listed at cutoff %g", (unsigned long)nnz, cutoff);
    fault(fn, what, detail);
  }
  g_checks += 1;
  seams_neighbours_destroy(nb);
}

/* Two atoms are neighbours when some periodic image of the pair is strictly
 * closer than the cutoff, on the coordinates and the cell as stored. The
 * frames here are the ones a wrap, a cell coordinate or a square computed in
 * binary64 gets wrong. */
static void neighbour_cell_contract(void) {
  const char *fn = "seams_neighbours_build";
  const double cutoffs[2] = {0.5, 3.5};
  const double near[6] = {1.0, 1.0, 1.0, 2.0, 1.2, 1.1};
  const double wide[9] = {0.0, 0.0, 0.0, 1e160, 1e160, 1e160, 0.0, 0.0, 0.0};
  seams_system *sys = seams_system_create();
  expect(seams_system_set_atoms(sys, near, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "orthorhombic edge 1e160");
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 0, SEAMS_GRAPH_MUTUAL, &nb), SEAMS_ERR_RANGE,
           fn, "mutual graph on an orthorhombic edge of 1e160");
    const char *msg = seams_last_error_message();
    truth(msg != NULL && strstr(msg, "singular or non-positive cell") != NULL, fn,
          "mutual mesh message");
    seams_neighbours_destroy(nb);
  }
  int wide_row[2] = {-1, -1};
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_OK, fn,
           "named atoms, origin (0, 0, 0), edge 1e160");
    size_t n_off = 0, nnz = 0;
    if (nb == NULL) {
      truth(0, fn, "cutoff graph on an orthorhombic edge of 1e160");
    } else {
      expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn,
             "query orthorhombic edge 1e160");
      truth(nnz == (size_t)(i == 0 ? 0 : 2), fn,
            i == 0 ? "(1,1,1) and (2,1.2,1.1) are empty at cutoff 0.5"
                   : "(1,1,1) and (2,1.2,1.1) list each other at cutoff 3.5");
      if (i == 1 && nnz == 2) {
        int off[8], cols[8];
        expect(seams_neighbours_copy(nb, off, n_off, &n_off, cols, nnz, &nnz), SEAMS_OK, fn,
               "rows on edge 1e160");
        wide_row[0] = cols[0];
        wide_row[1] = cols[1];
      }
    }
    seams_neighbours_destroy(nb);
  }
  const double modest[9] = {0.0, 0.0, 0.0, 30.0, 30.0, 30.0, 0.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, near, 2, modest, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "edge 30");
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_OK, fn,
           "cutoff graph on an edge of 30");
    size_t n_off = 0, nnz = 0;
    if (nb == NULL) {
      truth(0, fn, "cutoff graph on an edge of 30");
    } else {
      expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn,
             "query edge 30");
      truth(nnz == (size_t)(i == 0 ? 0 : 2), fn, "edge 30 matches the 1e160 counts");
      if (i == 1 && nnz == 2) {
        int off[8], cols[8];
        expect(seams_neighbours_copy(nb, off, n_off, &n_off, cols, nnz, &nnz), SEAMS_OK, fn,
               "rows on edge 30");
        truth(cols[0] == wide_row[0] && cols[1] == wide_row[1], fn,
              "edge 30 has the same rows as edge 1e160");
      }
    }
    seams_neighbours_destroy(nb);
  }
  /* Both pairs are sqrt(1.05) apart. A wrap into [0, 1e160) rounds every
   * small negative coordinate to the far face, so in wrapped coordinates the
   * atoms of a pair coincide along x. */
  const double negative[2][6] = {
      {-0.9, 0.0, 0.0, 0.1, 0.2, 0.1},
      {-2.0, -1.0, -4.0, -1.0, -0.8, -3.9},
  };
  for (int p = 0; p < 2; ++p) {
    expect(seams_system_set_atoms(sys, negative[p], 2, wide, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "negative coordinates, edge 1e160");
    expect_listed(sys, 0.5, 0, "negative coordinates, edge 1e160");
    expect_listed(sys, 3.5, 2, "negative coordinates, edge 1e160");
    expect(seams_system_set_atoms(sys, negative[p], 2, modest, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "negative coordinates, edge 30");
    expect_listed(sys, 0.5, 0, "negative coordinates, edge 30");
    expect_listed(sys, 3.5, 2, "negative coordinates, edge 30");
  }
  /* 0x1.6c2d4256ffcc4p+588 / 1e160 rounds to a whole number. The remainder
   * is 4.95e159, close to half the edge. */
  const double whole[6] = {0.0, 0.0, 0.0, 0x1.6c2d4256ffcc4p+588, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, whole, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "whole-number quotient on edge 1e160");
  expect_listed(sys, 0.5, 0, "whole-number quotient on edge 1e160");
  /* The box origin does not enter the distance of a pair. */
  const double shiftedBox[9] = {5.0, -2.0, 0.25, 1e160, 1e160, 1e160, 0.0, 0.0, 0.0};
  const double shiftedSmall[9] = {5.0, -2.0, 0.25, 30.0, 30.0, 30.0, 0.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, near, 2, shiftedBox, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "origin (5, -2, 0.25), edge 1e160");
  expect_listed(sys, 0.5, 0, "origin (5, -2, 0.25), edge 1e160");
  expect_listed(sys, 3.5, 2, "origin (5, -2, 0.25), edge 1e160");
  expect(seams_system_set_atoms(sys, near, 2, shiftedSmall, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "origin (5, -2, 0.25), edge 30");
  expect_listed(sys, 0.5, 0, "origin (5, -2, 0.25), edge 30");
  expect_listed(sys, 3.5, 2, "origin (5, -2, 0.25), edge 30");
  const double tri160[9] = {0.0, 0.0, 0.0, 1e160, 1e160, 1e160, 1.0, 0.5, -0.25};
  expect(seams_system_set_atoms(sys, near, 2, tri160, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "triclinic edge 1e160");
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 0, SEAMS_GRAPH_MUTUAL, &nb), SEAMS_ERR_RANGE,
           fn, "mutual graph on a triclinic edge of 1e160");
    const char *msg = seams_last_error_message();
    truth(msg != NULL && strstr(msg, "singular or non-positive cell") != NULL, fn,
          "triclinic mutual mesh message");
    seams_neighbours_destroy(nb);
  }
  expect_listed(sys, 0.5, 0, "triclinic edge 1e160");
  expect_listed(sys, 3.5, 2, "triclinic edge 1e160");

  /* 10 * 2^52 is exact, and a whole number of edges of 10. */
  const double coef = 10.0 * 4503599627370496.0;
  const double ends[6] = {0.0, 0.0, 0.0, coef, 0.0, 0.0};
  const double tilted[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 1.0, 0.0, 0.0};
  const double ortho[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 0.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, ends, 2, tilted, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "2^52 triclinic edges apart");
  expect_listed(sys, 0.5, 2, "2^52 triclinic edges apart");
  expect_listed(sys, 3.5, 2, "2^52 triclinic edges apart");
  /* (2^53 - 1) / 2 = 2^52 - 0.5, so the nearest images are half an edge, or
   * exactly 1, apart. */
  const double below[6] = {0.0, 0.0, 0.0, 9007199254740991.0, 0.0, 0.0};
  const double belowBox[9] = {0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 0.25, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, below, 2, belowBox, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "2^52 - 0.5 triclinic edges apart");
  expect_listed(sys, 0.5, 0, "2^52 - 0.5 triclinic edges apart");
  expect_listed(sys, 1.0, 0, "2^52 - 0.5 triclinic edges apart, at the cutoff");
  expect_listed(sys, nextafter(1.0, 2.0), 2, "2^52 - 0.5 triclinic edges apart");
  expect_listed(sys, 3.5, 2, "2^52 - 0.5 triclinic edges apart");
  /* 2^51 of the second cell vector (100, 10, 0). dx / lx is past 2^52. */
  const double step = 4503599627370496.0;
  const double solved[6] = {0.0, 0.0, 0.0, 50.0 * step, 10.0 * (step / 2.0), 0.0};
  const double skew[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 100.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, solved, 2, skew, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "2^51 tilted cell vectors apart");
  expect_listed(sys, 0.5, 2, "2^51 tilted cell vectors apart");
  expect_listed(sys, 3.5, 2, "2^51 tilted cell vectors apart");
  expect(seams_system_set_atoms(sys, ends, 2, ortho, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "2^52 orthorhombic edges apart");
  expect_listed(sys, 0.5, 2, "2^52 orthorhombic edges apart");
  expect_listed(sys, 3.5, 2, "2^52 orthorhombic edges apart");

  /* 45035996273704968 is 10 * 2^52 + 8, so the images are 3 apart. */
  const double threeApart[6] = {5.0, 5.0, 5.0, 45035996273704968.0, 5.0, 5.0};
  expect(seams_system_set_atoms(sys, threeApart, 2, tilted, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "triclinic images 3 apart");
  expect_listed(sys, 0.5, 0, "triclinic images 3 apart");
  expect_listed(sys, 3.0, 0, "triclinic images 3 apart, at the cutoff");
  expect_listed(sys, 3.5, 2, "triclinic images 3 apart");

  /* 4 + 10 * 2^52 is stored as 10 * 2^52, so the images are 4 apart. */
  const double fourApart[6] = {4.0, 0.0, 0.0, 4.0 + coef, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, fourApart, 2, ortho, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "orthorhombic images 4 apart");
  expect_listed(sys, 0.5, 0, "orthorhombic images 4 apart");
  expect_listed(sys, 3.5, 0, "orthorhombic images 4 apart");
  /* A pair at the cutoff is not inside it. */
  const double touch[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, touch, 2, ortho, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "pair at the cutoff");
  expect_listed(sys, 0.5, 0, "pair at the cutoff");
  expect_listed(sys, nextafter(0.5, 1.0), 2, "pair just inside the cutoff");
  /* Type 99 matches no atom, so the link-cell stage returns before the
   * cell is built. */
  expect(seams_system_set_atoms(sys, near, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "type 99 on orthorhombic edge 1e160");
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 99, SEAMS_GRAPH_MUTUAL, &nb), SEAMS_OK, fn,
           "type 99 mutual orthorhombic edge is empty");
    size_t n_off = 0, nnz = 0;
    if (nb == NULL) {
      truth(0, fn, "type 99 mutual orthorhombic edge is empty");
    } else {
      expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn,
             "query type 99 orthorhombic mutual");
      truth(nnz == 0, fn, "type 99 orthorhombic mutual has no pairs");
    }
    seams_neighbours_destroy(nb);
  }
  expect(seams_system_set_atoms(sys, near, 2, tri160, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "type 99 on triclinic edge 1e160");
  for (int i = 0; i < 2; ++i) {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, cutoffs[i], 99, SEAMS_GRAPH_MUTUAL, &nb), SEAMS_OK, fn,
           "type 99 mutual triclinic edge is empty");
    size_t n_off = 0, nnz = 0;
    if (nb == NULL) {
      truth(0, fn, "type 99 mutual triclinic edge is empty");
    } else {
      expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn,
             "query type 99 triclinic mutual");
      truth(nnz == 0, fn, "type 99 triclinic mutual has no pairs");
    }
    seams_neighbours_destroy(nb);
  }
  {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, 0.5, 99, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_OK, fn,
           "type 99 cutoff on triclinic edge 1e160");
    size_t n_off = 0, nnz = 0;
    if (nb == NULL) {
      truth(0, fn, "type 99 cutoff on triclinic edge 1e160");
    } else {
      expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn,
             "query type 99 triclinic cutoff");
      truth(nnz == 0, fn, "type 99 triclinic cutoff has no pairs");
    }
    seams_neighbours_destroy(nb);
  }
  /* 1e160 and 1e162 are not powers of ten in binary64. The remainder of the
   * second by the first is -6.9e145. */
  const double hundredEdges[6] = {0.0, 0.0, 0.0, 1e162, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, hundredEdges, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "1e162 on edge 1e160");
  expect_listed(sys, 0.5, 0, "1e162 on edge 1e160");
  const double oneAndHalf[6] = {0.0, 0.0, 0.0, 1.5e160, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, oneAndHalf, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "1.5e160 on edge 1e160");
  expect_listed(sys, 0.5, 0, "1.5e160 on edge 1e160");
  /* Adjacent doubles, 5.1e30 apart. */
  const double adjacent[6] = {3.2581295480326344e+46, 0.0, 0.0, 3.2581295480326338e+46, 0.0,
                              0.0};
  expect(seams_system_set_atoms(sys, adjacent, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "adjacent doubles on edge 1e160");
  expect_listed(sys, 0.5, 0, "adjacent doubles on edge 1e160");
  /* 5 and 4096 are 4091 apart whatever the edge and the origin. */
  const double originFive[9] = {5.0, 0.0, 0.0, 1e160, 1e160, 1e160, 0.0, 0.0, 0.0};
  const double at4096[6] = {5.0, 0.0, 0.0, 4096.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, at4096, 2, originFive, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "origin 5 and x = 4096");
  expect_listed(sys, 4091.0, 0, "origin 5 and x = 4096, at the cutoff");
  expect_listed(sys, nextafter(4091.0, 5000.0), 2, "origin 5 and x = 4096");
  /* The squares of the separation and of the cutoff overflow. */
  const double overflow[6] = {0.0, 0.0, 0.0, 2e154, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, overflow, 2, wide, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "squares that overflow");
  expect_listed(sys, 3e154, 2, "squares that overflow");
  expect_listed(sys, 2e154, 0, "squares that overflow, at the cutoff");
  /* 1e308 - origin overflows. The atoms are 2e308 apart, which leaves 8 on an
   * edge of 30. */
  const double lowOrigin[9] = {-1e308, 0.0, 0.0, 30.0, 30.0, 30.0, 0.0, 0.0, 0.0};
  const double ofRange[6] = {-1e308, 0.0, 0.0, 1e308, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, ofRange, 2, lowOrigin, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "2e308 apart on edge 30");
  expect_listed(sys, 0.5, 0, "2e308 apart on edge 30");
  expect_listed(sys, 8.0, 0, "2e308 apart on edge 30, at the cutoff");
  expect_listed(sys, 8.5, 2, "2e308 apart on edge 30");
  /* The reciprocal of the edge overflows. 1 is a whole number of edges. */
  const double tiny = ldexp(1.0, -1070);
  const double tinyBox[9] = {0.0, 0.0, 0.0, tiny, tiny, tiny, 0.0, 0.0, 0.0};
  const double tinyPair[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, tinyPair, 2, tinyBox, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "edge 2^-1070");
  expect_listed(sys, 0.5, 2, "edge 2^-1070");
  /* origin + coordinate overflows. The atoms are 1e305 apart. */
  const double highOrigin[9] = {1e308, 0.0, 0.0, 1e308, 1e308, 1e308, 0.0, 0.0, 0.0};
  const double highPair[6] = {0.9e308, 0.0, 0.0, 0.901e308, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, highPair, 2, highOrigin, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "origin and edge 1e308");
  expect_listed(sys, 0.5, 0, "origin and edge 1e308");
  /* Layers 1e-17 apart, and a pair that is 3 apart as stored. At a cutoff of
   * 3.5 that settles it. At 2.5 another layer could be closer, but there are
   * too many in reach to try, and the lattice reduction that decides instead
   * takes no cell this thin. */
  const double layered[9] = {0.0, 0.0, 0.0, 10.0, 10.0, 1e-17, 1.0, 0.0, 0.0};
  const double inLayer[6] = {0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
  expect(seams_system_set_atoms(sys, inLayer, 2, layered, 9, NULL, NULL), SEAMS_OK,
         "seams_system_set_atoms", "layers 1e-17 apart");
  expect_listed(sys, 3.5, 2, "layers 1e-17 apart");
  {
    seams_neighbours *nb = NULL;
    expect(seams_neighbours_build(sys, 2.5, 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_ERR_RANGE, fn,
           "layers 1e-17 apart");
    seams_neighbours_destroy(nb);
  }
  seams_system_destroy(sys);
}

/* Cell edges far shorter or longer than the cutoff once overflowed the
 * cell count and stencil reach of the cutoff search (found by
 * capi_reload_fuzzer under UBSan). Any status but an internal error passes;
 * the sanitizer builds catch the overflow itself. */
static void extreme_cells_contract(void) {
  const double xyz[12] = {0.1, 0.2, 0.3, 1.0, 1.1, 1.2, 2.0, 2.1, 2.2, 3.0, 3.1, 3.2};
  const double edges[2] = {1e-20, 1e250};
  seams_system *sys = seams_system_create();
  for (int e = 0; e < 2; ++e) {
    for (int tilted = 0; tilted < 2; ++tilted) {
      const double edge = edges[e];
      const double tilt = tilted ? 0.25 * edge : 0.0;
      const double box[9] = {0, 0, 0, edge, edge, edge, tilt, 0, 0};
      const char *what = e == 0 ? (tilted ? "thin tilted cell" : "thin cell")
                                : (tilted ? "long tilted cell" : "long cell");
      if (seams_system_set_atoms(sys, xyz, 4, box, 9, NULL, NULL) != SEAMS_OK) {
        continue;
      }
      int labels[4];
      truth(seams_chill_plus_n(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED, labels,
                               4, NULL) != SEAMS_ERR_INTERNAL,
            "seams_chill_plus_n", what);
      seams_neighbours *nb = NULL;
      truth(seams_neighbours_build(sys, 3.5, 0, SEAMS_GRAPH_CUTOFF, &nb) != SEAMS_ERR_INTERNAL,
            "seams_neighbours_build", what);
      seams_neighbours_destroy(nb);
    }
  }
  seams_system_destroy(sys);
}

static void neighbours_contract(void) {
  seams_neighbours *nb = NULL;
  expect(seams_neighbours_build(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, &nb), SEAMS_OK,
         "seams_neighbours_build", "list");
  if (nb == NULL) {
    return;
  }
  const char *fn = "seams_neighbours_count";
  truth(seams_neighbours_count(NULL) == 0, fn, "NULL is zero");
  truth(seams_neighbours_count(nb) == g_n, fn, "one row per atom");

  fn = "seams_neighbours_nrows";
  size_t rows = 0;
  expect(seams_neighbours_nrows(NULL, &rows), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_neighbours_nrows(nb, NULL), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_neighbours_nrows(nb, &rows), SEAMS_OK, fn, "rows");
  truth(rows == (size_t)g_n, fn, "matches the count");

  fn = "seams_neighbours_copy";
  size_t n_off = 0, nnz = 0;
  expect(seams_neighbours_copy(NULL, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_neighbours_copy(nb, NULL, 0, NULL, NULL, 0, &nnz), SEAMS_ERR_NULL, fn, "NULL n_offsets");
  expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, NULL), SEAMS_ERR_NULL, fn, "NULL nnz");
  expect(seams_neighbours_copy(nb, NULL, 0, &n_off, NULL, 0, &nnz), SEAMS_OK, fn, "query");
  truth(n_off == (size_t)g_n + 1 && nnz == (size_t)g_n * 4, fn, "ice Ic has four neighbours each");
  expect(seams_neighbours_copy(nb, g_ibuf, 0, &n_off, NULL, 0, &nnz), SEAMS_ERR_RANGE, fn,
         "zero offset capacity");
  expect(seams_neighbours_copy(nb, g_ibuf, n_off - 1, &n_off, NULL, 0, &nnz), SEAMS_ERR_RANGE, fn,
         "short offsets");
  int *cols = malloc(sizeof(int) * (nnz > 0 ? nnz : 1));
  expect(seams_neighbours_copy(nb, g_ibuf, n_off, &n_off, cols, 0, &nnz), SEAMS_ERR_RANGE, fn,
         "zero column capacity");
  expect(seams_neighbours_copy(nb, g_ibuf, n_off, &n_off, cols, nnz, &nnz), SEAMS_OK, fn, "copy");
  truth(g_ibuf[0] == 0 && (size_t)g_ibuf[g_n] == nnz, fn, "offsets are a prefix sum");

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
  fn = "seams_neighbours_csr";
  const int *off = NULL, *col = NULL;
  int ioff = 0, innz = 0;
  expect(seams_neighbours_csr(NULL, &off, &ioff, &col, &innz), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_neighbours_csr(nb, NULL, &ioff, &col, &innz), SEAMS_ERR_NULL, fn, "NULL offsets");
  expect(seams_neighbours_csr(nb, &off, &ioff, &col, NULL), SEAMS_ERR_NULL, fn, "NULL nnz");
  expect(seams_neighbours_csr(nb, &off, &ioff, &col, &innz), SEAMS_OK, fn, "borrow");
  truth(off != NULL && ioff == g_n + 1 && (size_t)innz == nnz &&
            memcmp(col, cols, sizeof(int) * nnz) == 0,
        fn, "borrowed view matches the copy");
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
  free(cols);

  fn = "seams_rings_chordless";
  size_t n_six = 0;
  expect(seams_rings_chordless(NULL, 6, NULL, 0, &n_six, NULL, 0), SEAMS_ERR_NULL, fn,
         "NULL handle");
  expect(seams_rings_chordless(nb, 6, NULL, 0, NULL, NULL, 0), SEAMS_ERR_NULL, fn,
         "every output NULL");
  expect(seams_rings_chordless(nb, 6, g_ibuf, 6, NULL, NULL, 0), SEAMS_ERR_NULL, fn,
         "rows without a count");
  expect(seams_rings_chordless(nb, 2, NULL, 0, &n_six, NULL, 0), SEAMS_ERR_RANGE, fn, "size 2");
  expect(seams_rings_chordless(nb, 13, NULL, 0, &n_six, NULL, 0), SEAMS_ERR_RANGE, fn, "size 13");
  int *per = malloc(sizeof(int) * (size_t)(g_n > 0 ? g_n : 1));
  if (g_n > 0) {
    expect(seams_rings_chordless(nb, 6, NULL, 0, &n_six, per, (size_t)g_n - 1), SEAMS_ERR_RANGE,
           fn, "short per_atom");
  }
  expect(seams_rings_chordless(nb, 6, NULL, 0, &n_six, per, (size_t)g_n), SEAMS_OK, fn, "count");
  truth(n_six > 0, fn, "ice Ic has six-cycles");
  long through = 0;
  for (int i = 0; i < g_n; ++i) {
    through += per[i];
  }
  truth(through == (long)n_six * 6, fn, "each cycle counts once on each of its six atoms");
  int *six = malloc(sizeof(int) * (n_six > 0 ? n_six * 6 : 1));
  size_t n_short = 0;
  expect(seams_rings_chordless(nb, 6, six, n_six * 6 - 1, &n_short, NULL, 0), SEAMS_ERR_RANGE, fn,
         "short rows");
  truth(n_short == n_six, fn, "a short buffer still reports the count");
  expect(seams_rings_chordless(nb, 6, six, n_six * 6, &n_short, NULL, 0), SEAMS_OK, fn, "rows");
  int lowest_first = 1;
  for (size_t c = 0; c < n_six; ++c) {
    for (int k = 1; k < 6; ++k) {
      lowest_first = lowest_first && six[c * 6] < six[c * 6 + (size_t)k];
    }
  }
  truth(lowest_first, fn, "each row starts at its lowest atom");
  free(six);
  free(per);

  fn = "seams_neighbours_destroy";
  seams_neighbours_destroy(NULL);
  cover(fn);
  seams_neighbours_destroy(nb);
  seams_neighbours_destroy(nb);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void rings_contract(void) {
  seams_rings *rings = NULL;
  expect(seams_rings_find(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 6, &rings), SEAMS_OK,
         "seams_rings_find", "rings");
  if (rings == NULL) {
    return;
  }
  const char *fn = "seams_rings_count";
  truth(seams_rings_count(NULL) == 0, fn, "NULL is zero");
  const int count = seams_rings_count(rings);
  truth(count > 0, fn, "ice Ic has six-rings");

  fn = "seams_rings_nrings";
  size_t nr = 0;
  expect(seams_rings_nrings(NULL, &nr), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_nrings(rings, NULL), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_rings_nrings(rings, &nr), SEAMS_OK, fn, "count");
  truth(nr == (size_t)count, fn, "matches the int count");

  fn = "seams_rings_histogram";
  int hist[13];
  expect(seams_rings_histogram(NULL, hist, 13), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_histogram(rings, NULL, 13), SEAMS_ERR_NULL, fn, "NULL counts");
  expect(seams_rings_histogram(rings, hist, 0), SEAMS_ERR_RANGE, fn, "zero length");
  expect(seams_rings_histogram(rings, hist, -1), SEAMS_ERR_RANGE, fn, "negative length");
  expect(seams_rings_histogram(rings, hist, 13), SEAMS_OK, fn, "histogram");
  truth(hist[6] == count, fn, "every ring is a six-ring");

  fn = "seams_rings_histogram_n";
  int hist_n[13];
  expect(seams_rings_histogram_n(NULL, hist_n, 13), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_histogram_n(rings, NULL, 13), SEAMS_ERR_NULL, fn, "NULL counts");
  expect(seams_rings_histogram_n(rings, hist_n, 0), SEAMS_ERR_RANGE, fn, "zero length");
  expect(seams_rings_histogram_n(rings, hist_n, 13), SEAMS_OK, fn, "histogram");
  truth(memcmp(hist, hist_n, sizeof hist) == 0, fn, "matches the int-length histogram");
  expect(seams_rings_histogram_n(rings, hist_n, 4), SEAMS_OK, fn, "sizes past the buffer");
  truth(hist_n[0] == 0 && hist_n[3] == 0, fn, "sizes past the buffer are dropped");

  int *sizes = malloc(sizeof(int) * nr);
  int *sym = malloc(sizeof(int) * nr);
  fn = "seams_rings_labels";
  expect(seams_rings_labels(NULL, sizes, sym), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_labels(rings, NULL, NULL), SEAMS_ERR_NULL, fn, "both outputs NULL");
  expect(seams_rings_labels(rings, sizes, sym), SEAMS_OK, fn, "labels");

  fn = "seams_rings_labels_n";
  int *sizes_n = malloc(sizeof(int) * nr);
  int *sym_n = malloc(sizeof(int) * nr);
  expect(seams_rings_labels_n(NULL, sizes_n, nr, sym_n, nr), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_labels_n(rings, NULL, 0, NULL, 0), SEAMS_ERR_NULL, fn, "both outputs NULL");
  expect(seams_rings_labels_n(rings, sizes_n, 0, NULL, 0), SEAMS_ERR_RANGE, fn, "zero sizes length");
  expect(seams_rings_labels_n(rings, sizes_n, nr, sym_n, nr - 1), SEAMS_ERR_RANGE, fn,
         "short symmetry");
  expect(seams_rings_labels_n(rings, sizes_n, nr, sym_n, nr), SEAMS_OK, fn, "labels");
  truth(memcmp(sizes, sizes_n, sizeof(int) * nr) == 0 && memcmp(sym, sym_n, sizeof(int) * nr) == 0,
        fn, "matches seams_rings_labels");
  free(sizes);
  free(sym);
  free(sizes_n);
  free(sym_n);

  fn = "seams_rings_vertices";
  int atoms[12];
  size_t nv = 0;
  expect(seams_rings_vertices(NULL, 0, atoms, 12, &nv), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_vertices(rings, 0, atoms, 12, NULL), SEAMS_ERR_NULL, fn, "NULL n_out");
  expect(seams_rings_vertices(rings, -1, atoms, 12, &nv), SEAMS_ERR_RANGE, fn, "negative index");
  expect(seams_rings_vertices(rings, count, atoms, 12, &nv), SEAMS_ERR_RANGE, fn, "index past the end");
  expect(seams_rings_vertices(rings, 0, NULL, 0, &nv), SEAMS_OK, fn, "query");
  truth(nv == 6, fn, "six vertices");
  expect(seams_rings_vertices(rings, 0, atoms, 0, &nv), SEAMS_ERR_RANGE, fn, "zero capacity");
  expect(seams_rings_vertices(rings, 0, atoms, 5, &nv), SEAMS_ERR_RANGE, fn, "short capacity");
  expect(seams_rings_vertices(rings, 0, atoms, 12, &nv), SEAMS_OK, fn, "vertices");

  fn = "seams_rings_fraction";
  double frac = -1;
  expect(seams_rings_fraction(NULL, 6, &frac), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_rings_fraction(rings, 6, NULL), SEAMS_ERR_NULL, fn, "NULL out");
  expect(seams_rings_fraction(rings, 6, &frac), SEAMS_OK, fn, "fraction");
  truth(frac > 0.99 && frac <= 1.0, fn, "every atom sits on a six-ring");

  fn = "seams_rings_destroy";
  seams_rings_destroy(NULL);
  cover(fn);
  seams_rings_destroy(rings);
  seams_rings_destroy(rings);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void cages_contract(void) {
  seams_cage_set *cages = NULL;
  expect(seams_cages_find(g_good, 3.5, 0, SEAMS_GRAPH_CUTOFF, 0, 0, &cages), SEAMS_OK,
         "seams_cages_find", "cages");
  if (cages == NULL) {
    return;
  }
  const char *fn = "seams_cages_counts";
  int hex = -1, cubic = -1, water = -1, both = -1;
  expect(seams_cages_counts(NULL, &hex, &cubic, &water, &both), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_cages_counts(cages, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "every output NULL");
  expect(seams_cages_counts(cages, &hex, &cubic, &water, &both), SEAMS_OK, fn, "counts");
  truth(hex + cubic + water + both == g_n, fn, "counts partition the frame");

  fn = "seams_cages_labels";
  expect(seams_cages_labels(NULL, g_ibuf, (size_t)g_n), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_cages_labels(cages, NULL, (size_t)g_n), SEAMS_ERR_NULL, fn, "NULL buffer");
  expect(seams_cages_labels(cages, g_ibuf, 0), SEAMS_ERR_RANGE, fn, "zero length");
  expect(seams_cages_labels(cages, g_ibuf, (size_t)g_n - 1), SEAMS_ERR_RANGE, fn, "short length");
  expect(seams_cages_labels(cages, g_ibuf, (size_t)g_n), SEAMS_OK, fn, "labels");

  fn = "seams_cages_destroy";
  seams_cages_destroy(NULL);
  cover(fn);
  seams_cages_destroy(cages);
  seams_cages_destroy(cages);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void brine_contract(void) {
  seams_brine *front = NULL;
  int ice[N_MAX];
  for (int i = 0; i < g_n; ++i) {
    ice[i] = g_xyz[3 * i + 2] < 0.5 * g_box[5];
  }
  expect(seams_brine_analyse(g_good, ice, (size_t)g_n, 0, 0, 4, 2, &front), SEAMS_OK,
         "seams_brine_analyse", "front");
  if (front == NULL) {
    return;
  }
  double x = 0;
  int flag = 0;
  const char *fn = "seams_brine_fronts";
  expect(seams_brine_fronts(NULL, &x, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_brine_fronts(front, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "every output NULL");
  expect(seams_brine_fronts(front, &x, &x, &x, &flag), SEAMS_OK, fn, "fronts");

  fn = "seams_brine_rejection";
  expect(seams_brine_rejection(NULL, &x, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_brine_rejection(front, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "every output NULL");
  expect(seams_brine_rejection(front, &x, &x, &x, &flag), SEAMS_OK, fn, "rejection");

  fn = "seams_brine_pockets";
  expect(seams_brine_pockets(NULL, &flag, NULL), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_brine_pockets(front, NULL, NULL), SEAMS_ERR_NULL, fn, "both outputs NULL");
  expect(seams_brine_pockets(front, &flag, &flag), SEAMS_OK, fn, "pockets");

  fn = "seams_brine_profile";
  size_t bins = 0;
  expect(seams_brine_profile(NULL, NULL, NULL, NULL, 0, &bins), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_brine_profile(front, NULL, NULL, NULL, 0, NULL), SEAMS_ERR_NULL, fn, "NULL n_out");
  expect(seams_brine_profile(front, NULL, NULL, NULL, 0, &bins), SEAMS_OK, fn, "query");
  truth(bins == 4, fn, "four bins");
  expect(seams_brine_profile(front, g_dbuf, NULL, NULL, 0, &bins), SEAMS_ERR_RANGE, fn, "zero capacity");
  expect(seams_brine_profile(front, g_dbuf, g_dbuf2, g_dbuf3, bins - 1, &bins), SEAMS_ERR_RANGE, fn,
         "short capacity");
  expect(seams_brine_profile(front, g_dbuf, g_dbuf2, g_dbuf3, bins, &bins), SEAMS_OK, fn, "profile");

  fn = "seams_brine_destroy";
  seams_brine_destroy(NULL);
  cover(fn);
  seams_brine_destroy(front);
  seams_brine_destroy(front);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

/* The ice of g_good with other cells of its lattice. The nine numbers are the
 * corner, the edges and the tilts xy, xz and yz, which are whole edges here. */
static void leaning_ice_contract(void) {
  const char *fn = "seams_system_symmetry";
  const double tilts[5][3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {5, 1, 1}};
  seams_system *sys = seams_system_create();
  for (int t = 0; t < 5; ++t) {
    double box[9];
    memcpy(box, g_box, sizeof box);
    for (int k = 0; k < 3; ++k) {
      box[6 + k] = tilts[t][k] * g_box[3];
    }
    expect(seams_system_set_atoms(sys, g_xyz, (size_t)g_n, box, 9, g_types, NULL), SEAMS_OK,
           "seams_system_set_atoms", "leaning ice");
    int labels[N_MAX];
    int cubic = 0;
    expect(seams_system_symmetry(sys, 0.0, labels, (size_t)g_n), SEAMS_OK, fn, "leaning ice");
    for (int i = 0; i < g_n; ++i) {
      cubic += labels[i] == 1;
    }
    truth(cubic == g_n, fn, "every site of cubic ice has its label in a leaning cell");
  }
  seams_system_destroy(sys);
}

static void fingerprint_contract(void) {
  seams_topo *fp = NULL;
  expect(seams_fingerprint(g_good, 3.5, 0, 4, SEAMS_GRAPH_CUTOFF, 2, 0, &fp), SEAMS_OK,
         "seams_fingerprint", "fingerprint");
  if (fp == NULL) {
    return;
  }
  char key[4096];
  size_t len = 0;
  const char *fn = "seams_fingerprint_key";
  expect(seams_fingerprint_key(NULL, key, sizeof key, &len), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_fingerprint_key(fp, key, sizeof key, NULL), SEAMS_ERR_NULL, fn, "NULL n_out");
  expect(seams_fingerprint_key(fp, NULL, 0, &len), SEAMS_OK, fn, "query");
  truth(len > 0 && len < sizeof key, fn, "non-empty key");
  expect(seams_fingerprint_key(fp, key, 0, &len), SEAMS_ERR_RANGE, fn, "zero capacity");
  expect(seams_fingerprint_key(fp, key, len, &len), SEAMS_ERR_RANGE, fn, "no room for the NUL");
  expect(seams_fingerprint_key(fp, key, len + 1, &len), SEAMS_OK, fn, "key");
  truth(strlen(key) == len, fn, "NUL-terminated");

  fn = "seams_fingerprint_atom";
  expect(seams_fingerprint_atom(NULL, 0, key, sizeof key, &len), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_fingerprint_atom(fp, 0, key, sizeof key, NULL), SEAMS_ERR_NULL, fn, "NULL n_out");
  expect(seams_fingerprint_atom(fp, -1, key, sizeof key, &len), SEAMS_ERR_RANGE, fn, "negative index");
  expect(seams_fingerprint_atom(fp, g_n, key, sizeof key, &len), SEAMS_ERR_RANGE, fn,
         "index past the end");
  expect(seams_fingerprint_atom(fp, 0, key, 0, &len), SEAMS_ERR_RANGE, fn, "zero capacity");
  expect(seams_fingerprint_atom(fp, 0, key, sizeof key, &len), SEAMS_OK, fn, "atom key");

  fn = "seams_fingerprint_rings";
  int census[13];
  expect(seams_fingerprint_rings(NULL, census, 13), SEAMS_ERR_NULL, fn, "NULL handle");
  expect(seams_fingerprint_rings(fp, NULL, 13), SEAMS_ERR_NULL, fn, "NULL counts");
  expect(seams_fingerprint_rings(fp, census, 0), SEAMS_ERR_RANGE, fn, "zero length");
  expect(seams_fingerprint_rings(fp, census, 13), SEAMS_OK, fn, "census");

  fn = "seams_fingerprint_destroy";
  seams_fingerprint_destroy(NULL);
  cover(fn);
  seams_fingerprint_destroy(fp);
  seams_fingerprint_destroy(fp);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void trajectory_contract(void) {
  const char *fn = "seams_mols";
  int mols_buf[N_MAX] = {0};
  expect(seams_mols(NULL, mols_buf, (size_t)g_n), SEAMS_ERR_NULL, fn, "null sys");
  expect(seams_mols(g_good, NULL, (size_t)g_n), SEAMS_ERR_NULL, fn, "null mols");
  expect(seams_mols(g_empty, mols_buf, (size_t)g_n), SEAMS_ERR_STATE, fn, "empty sys");
  expect(seams_mols(g_good, mols_buf, (size_t)(g_n - 1)), SEAMS_ERR_RANGE, fn, "short mols");
  expect(seams_mols(g_good, mols_buf, (size_t)g_n), SEAMS_OK, fn, "valid");

  fn = "seams_set_mols";
  expect(seams_set_mols(NULL, mols_buf, (size_t)g_n), SEAMS_ERR_NULL, fn, "null sys");
  expect(seams_set_mols(g_good, NULL, (size_t)g_n), SEAMS_ERR_NULL, fn, "null mols");
  expect(seams_set_mols(g_empty, mols_buf, (size_t)g_n), SEAMS_ERR_STATE, fn, "empty sys");
  expect(seams_set_mols(g_good, mols_buf, (size_t)(g_n - 1)), SEAMS_ERR_RANGE, fn, "wrong len");
  expect(seams_set_mols(g_good, mols_buf, (size_t)g_n), SEAMS_OK, fn, "valid");

  fn = "seams_molecule_centres";
  size_t nm = 0;
  double centres[3 * N_MAX] = {0};
  double bad_mass[N_MAX] = {0};
  expect(seams_molecule_centres(NULL, NULL, 0, NULL, 0, NULL, NULL, 0, &nm), SEAMS_ERR_NULL, fn,
         "null sys");
  expect(seams_molecule_centres(g_good, NULL, 0, NULL, 0, NULL, NULL, 0, NULL), SEAMS_ERR_NULL, fn,
         "null n_mols");
  expect(seams_molecule_centres(g_empty, NULL, 0, NULL, 0, NULL, NULL, 0, &nm), SEAMS_ERR_STATE, fn,
         "empty sys");
  expect(seams_molecule_centres(g_good, mols_buf, 1, NULL, 0, NULL, NULL, 0, &nm), SEAMS_ERR_RANGE,
         fn, "bad mols_len");
  expect(seams_molecule_centres(g_good, NULL, 0, bad_mass, (size_t)g_n, NULL, NULL, 0, &nm),
         SEAMS_ERR_ARG, fn, "non-positive mass");
  expect(seams_molecule_centres(g_good, NULL, 0, NULL, 0, NULL, NULL, 0, &nm), SEAMS_OK, fn,
         "query");
  expect(seams_molecule_centres(g_good, NULL, 0, NULL, 0, mols_buf, centres, 1, &nm),
         SEAMS_ERR_RANGE, fn, "short cap");
  expect(seams_molecule_centres(g_good, NULL, 0, NULL, 0, mols_buf, centres, nm, &nm), SEAMS_OK, fn,
         "valid");

  fn = "seams_traj_unwrap_positions";
  const double box_ok[9] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  const double box_bad[9] = {0, 0, 0, 0, 10, 10, 0, 0, 0};
  const double xyz2[6] = {9.5, 1.0, 2.0, 0.5, 1.0, 2.0};
  double xyz_nan[6] = {9.5, NAN, 2.0, 0.5, 1.0, 2.0};
  double unwrap_out[6] = {0};
  expect(seams_traj_unwrap_positions(NULL, 2, 1, box_ok, 1, unwrap_out, 6), SEAMS_ERR_NULL, fn,
         "null xyz");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, NULL, 1, unwrap_out, 6), SEAMS_ERR_NULL, fn,
         "null boxes");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, box_ok, 1, NULL, 6), SEAMS_ERR_NULL, fn,
         "null out");
  expect(seams_traj_unwrap_positions(xyz2, 0, 1, box_ok, 1, unwrap_out, 6), SEAMS_ERR_RANGE, fn,
         "zero frames");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, box_ok, 3, unwrap_out, 6), SEAMS_ERR_RANGE, fn,
         "bad nboxes");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, box_ok, 1, unwrap_out, 5), SEAMS_ERR_RANGE, fn,
         "short out");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, box_bad, 1, unwrap_out, 6), SEAMS_ERR_BOX, fn,
         "bad box");
  expect(seams_traj_unwrap_positions(xyz_nan, 2, 1, box_ok, 1, unwrap_out, 6), SEAMS_ERR_ARG, fn,
         "nan xyz");
  expect(seams_traj_unwrap_positions(xyz2, 2, 1, box_ok, 1, unwrap_out, 6), SEAMS_OK, fn, "valid");

  fn = "seams_traj_unwrap_centres";
  const double mol_xyz[12] = {9.8, 0, 0, 0.2, 0, 0, 0.3, 0, 0, 0.7, 0, 0};
  const int mol_two[2] = {1, 1};
  int mid_out[2] = {0};
  expect(seams_traj_unwrap_centres(NULL, 2, 2, box_ok, 1, mol_two, 2, NULL, 0, NULL, 0, NULL, 0,
                                   &nm),
         SEAMS_ERR_NULL, fn, "null xyz");
  expect(seams_traj_unwrap_centres(mol_xyz, 2, 2, box_ok, 1, mol_two, 2, NULL, 0, NULL, 0, NULL, 0,
                                   NULL),
         SEAMS_ERR_NULL, fn, "null nm");
  expect(seams_traj_unwrap_centres(mol_xyz, 2, 2, box_ok, 1, mol_two, 1, NULL, 0, NULL, 0, NULL, 0,
                                   &nm),
         SEAMS_ERR_RANGE, fn, "bad mols_len");
  expect(seams_traj_unwrap_centres(mol_xyz, 2, 2, box_bad, 1, mol_two, 2, NULL, 0, NULL, 0, NULL, 0,
                                   &nm),
         SEAMS_ERR_BOX, fn, "bad box");
  expect(seams_traj_unwrap_centres(mol_xyz, 2, 2, box_ok, 1, mol_two, 2, NULL, 0, mid_out, 2,
                                   unwrap_out, 3, &nm),
         SEAMS_ERR_RANGE, fn, "short centres");
  expect(seams_traj_unwrap_centres(mol_xyz, 2, 2, box_ok, 1, mol_two, 2, NULL, 0, mid_out, 2,
                                   unwrap_out, 6, &nm),
         SEAMS_OK, fn, "valid");

  fn = "seams_water_vectors";
  size_t nw = 0;
  expect(seams_water_vectors(NULL, 1, 2, NULL, NULL, NULL, NULL, NULL, 0, &nw), SEAMS_ERR_NULL, fn,
         "null sys");
  expect(seams_water_vectors(g_good, 1, 2, NULL, NULL, NULL, NULL, NULL, 0, NULL), SEAMS_ERR_NULL,
         fn, "null nw");
  expect(seams_water_vectors(g_empty, 1, 2, NULL, NULL, NULL, NULL, NULL, 0, &nw), SEAMS_ERR_STATE,
         fn, "empty sys");
  expect(seams_water_vectors(g_good, 1, 1, NULL, NULL, NULL, NULL, NULL, 0, &nw), SEAMS_ERR_ARG, fn,
         "same species");
  expect(seams_water_vectors(g_good, 1, 2, NULL, NULL, NULL, NULL, NULL, 0, &nw), SEAMS_OK, fn,
         "valid");

  fn = "seams_molecule_dipoles";
  double dip[3 * N_MAX] = {0};
  double uvec[3 * N_MAX] = {0};
  expect(seams_molecule_dipoles(NULL, NULL, 0, NULL, 0, NULL, NULL, NULL, 0, &nm), SEAMS_ERR_NULL,
         fn, "null sys");
  expect(seams_molecule_dipoles(g_empty, NULL, 0, NULL, 0, NULL, NULL, NULL, 0, &nm),
         SEAMS_ERR_STATE, fn, "empty sys");
  expect(seams_molecule_dipoles(g_good, NULL, 1, NULL, 0, NULL, NULL, NULL, 0, &nm),
         SEAMS_ERR_RANGE, fn, "mols null with len");
  expect(seams_molecule_dipoles(g_good, NULL, 0, NULL, 0, NULL, NULL, NULL, 0, &nm), SEAMS_OK, fn,
         "query");
  expect(seams_molecule_dipoles(g_good, NULL, 0, NULL, 0, mols_buf, dip, uvec, 1, &nm),
         SEAMS_ERR_RANGE, fn, "short cap");
  expect(seams_molecule_dipoles(g_good, NULL, 0, NULL, 0, mols_buf, dip, uvec, nm, &nm), SEAMS_OK,
         fn, "valid");

  fn = "seams_orientation_order";
  const double vecs[6] = {0, 0, 1, 1, 0, 0};
  const double z_axis[3] = {0, 0, 1};
  const double zero_axis[3] = {0, 0, 0};
  double ctheta[2] = {0}, p2buf[2] = {0}, mp1 = 0, mp2 = 0;
  expect(seams_orientation_order(vecs, 2, NULL, ctheta, p2buf, 2, &mp1, &mp2), SEAMS_ERR_NULL, fn,
         "null axis");
  expect(seams_orientation_order(NULL, 2, z_axis, ctheta, p2buf, 2, &mp1, &mp2), SEAMS_ERR_NULL, fn,
         "null vecs");
  expect(seams_orientation_order(vecs, 2, z_axis, NULL, NULL, 0, NULL, NULL), SEAMS_ERR_NULL, fn,
         "no outputs");
  expect(seams_orientation_order(vecs, 2, zero_axis, NULL, NULL, 0, &mp1, &mp2), SEAMS_ERR_ARG, fn,
         "zero axis");
  expect(seams_orientation_order(vecs, 2, z_axis, ctheta, p2buf, 1, &mp1, &mp2), SEAMS_ERR_RANGE,
         fn, "short cap");
  expect(seams_orientation_order(vecs, 2, z_axis, ctheta, p2buf, 2, &mp1, &mp2), SEAMS_OK, fn,
         "valid");

  fn = "seams_msd_create";
  seams_msd *msd = NULL;
  expect(seams_msd_create(1, 4, 1, 1.0, NULL, &msd), SEAMS_ERR_NULL, fn, "null axis");
  expect(seams_msd_create(1, 4, 1, 1.0, z_axis, NULL), SEAMS_ERR_NULL, fn, "null out");
  expect(seams_msd_create(0, 4, 1, 1.0, z_axis, &msd), SEAMS_ERR_RANGE, fn, "zero natoms");
  expect(seams_msd_create(1, 4, 0, 1.0, z_axis, &msd), SEAMS_ERR_RANGE, fn, "zero stride");
  expect(seams_msd_create(1, 4, 1, -1.0, z_axis, &msd), SEAMS_ERR_ARG, fn, "negative dt");
  expect(seams_msd_create(1, 4, 1, 1.0, zero_axis, &msd), SEAMS_ERR_ARG, fn, "zero axis");
  expect(seams_msd_create(1, 4, 1, 1.0, z_axis, &msd), SEAMS_OK, fn, "valid");

  fn = "seams_msd_curve";
  size_t nlags = 0;
  double lt[4] = {0}, mtot[4] = {0}, maxl[4] = {0}, mlat[4] = {0};
  size_t norig[4] = {0};
  expect(seams_msd_curve(NULL, NULL, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_NULL, fn,
         "null msd");
  expect(seams_msd_curve(msd, NULL, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_STATE, fn,
         "empty msd");

  fn = "seams_msd_fit";
  double dtot = 0, dax = 0, dlat = 0, alpha = 0;
  expect(seams_msd_fit(NULL, 0.0, 0.0, &dtot, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "null msd");
  expect(seams_msd_fit(msd, 0.0, 0.0, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "no outputs");
  expect(seams_msd_fit(msd, 0.0, 0.0, &dtot, NULL, NULL, NULL), SEAMS_ERR_STATE, fn, "too few lags");

  fn = "seams_msd_push";
  const double p0[3] = {0, 0, 0}, p1[3] = {0, 0, 1}, p2_pt[3] = {0, 0, 2};
  const double pnan[3] = {NAN, 0, 0};
  expect(seams_msd_push(NULL, p0, 1, NULL, 0), SEAMS_ERR_NULL, fn, "null msd");
  expect(seams_msd_push(msd, NULL, 1, NULL, 0), SEAMS_ERR_NULL, fn, "null xyz");
  expect(seams_msd_push(msd, p0, 2, NULL, 0), SEAMS_ERR_RANGE, fn, "wrong natoms");
  expect(seams_msd_push(msd, p0, 1, box_ok, 3), SEAMS_ERR_RANGE, fn, "bad box_len");
  expect(seams_msd_push(msd, p0, 1, box_bad, 9), SEAMS_ERR_BOX, fn, "bad box");
  expect(seams_msd_push(msd, pnan, 1, NULL, 0), SEAMS_ERR_ARG, fn, "nan xyz");
  expect(seams_msd_push(msd, p0, 1, NULL, 0), SEAMS_OK, fn, "frame 0");
  expect(seams_msd_push(msd, p1, 1, box_ok, 9), SEAMS_ERR_STATE, fn, "mixed box mode");
  expect(seams_msd_push(msd, p1, 1, NULL, 0), SEAMS_OK, fn, "frame 1");
  expect(seams_msd_push(msd, p2_pt, 1, NULL, 0), SEAMS_OK, fn, "frame 2");

  fn = "seams_msd_curve";
  expect(seams_msd_curve(msd, lt, mtot, maxl, mlat, norig, 1, &nlags), SEAMS_ERR_RANGE, fn,
         "short cap");
  expect(seams_msd_curve(msd, lt, mtot, maxl, mlat, norig, 4, &nlags), SEAMS_OK, fn, "valid");

  fn = "seams_msd_fit";
  expect(seams_msd_fit(msd, 2.0, 1.0, &dtot, &dax, &dlat, &alpha), SEAMS_ERR_RANGE, fn,
         "inverted window");
  expect(seams_msd_fit(msd, NAN, 1.0, &dtot, &dax, &dlat, &alpha), SEAMS_ERR_ARG, fn, "nan window");
  expect(seams_msd_fit(msd, 0.0, 0.0, &dtot, &dax, &dlat, &alpha), SEAMS_OK, fn, "valid");

  fn = "seams_msd_destroy";
  seams_msd_destroy(NULL);
  cover(fn);
  seams_msd_destroy(msd);
  seams_msd_destroy(msd);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");

  fn = "seams_hbond_tcf_create";
  seams_hbond_tcf *tcf = NULL;
  expect(seams_hbond_tcf_create(4, 1, 1.0, 1, NULL), SEAMS_ERR_NULL, fn, "null out");
  expect(seams_hbond_tcf_create(4, 0, 1.0, 1, &tcf), SEAMS_ERR_RANGE, fn, "zero stride");
  expect(seams_hbond_tcf_create(4, 1, 0.0, 1, &tcf), SEAMS_ERR_ARG, fn, "zero dt");
  expect(seams_hbond_tcf_create(4, 1, 1.0, 1, &tcf), SEAMS_OK, fn, "valid");

  fn = "seams_hbond_tcf_curve";
  expect(seams_hbond_tcf_curve(NULL, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_NULL, fn,
         "null tcf");
  expect(seams_hbond_tcf_curve(tcf, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_STATE, fn,
         "empty tcf");

  fn = "seams_hbond_tcf_fit";
  double tc_i = 0, tc_e = 0, ts_i = 0, ts_e = 0;
  expect(seams_hbond_tcf_fit(NULL, 0.0, 0.0, &tc_i, NULL, NULL, NULL), SEAMS_ERR_NULL, fn,
         "null tcf");
  expect(seams_hbond_tcf_fit(tcf, 0.0, 0.0, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn,
         "no outputs");
  expect(seams_hbond_tcf_fit(tcf, 0.0, 0.0, &tc_i, NULL, NULL, NULL), SEAMS_ERR_STATE, fn,
         "too few lags");

  fn = "seams_hbond_tcf_push";
  const int don[2] = {1, 2}, acc[2] = {3, 4};
  expect(seams_hbond_tcf_push(NULL, don, acc, 2), SEAMS_ERR_NULL, fn, "null tcf");
  expect(seams_hbond_tcf_push(tcf, NULL, acc, 2), SEAMS_ERR_NULL, fn, "null donors");
  expect(seams_hbond_tcf_push(tcf, don, acc, 2), SEAMS_OK, fn, "frame 0");
  expect(seams_hbond_tcf_push(tcf, don, acc, 1), SEAMS_OK, fn, "frame 1");

  fn = "seams_hbond_tcf_curve";
  expect(seams_hbond_tcf_curve(tcf, lt, mtot, maxl, norig, 1, &nlags), SEAMS_ERR_RANGE, fn,
         "short cap");
  expect(seams_hbond_tcf_curve(tcf, lt, mtot, maxl, norig, 4, &nlags), SEAMS_OK, fn, "valid");

  fn = "seams_hbond_tcf_fit";
  expect(seams_hbond_tcf_fit(tcf, 2.0, 1.0, &tc_i, &tc_e, &ts_i, &ts_e), SEAMS_ERR_RANGE, fn,
         "inverted window");
  expect(seams_hbond_tcf_fit(tcf, 0.0, 0.0, &tc_i, &tc_e, &ts_i, &ts_e), SEAMS_OK, fn, "valid");

  fn = "seams_hbond_tcf_destroy";
  seams_hbond_tcf_destroy(NULL);
  cover(fn);
  seams_hbond_tcf_destroy(tcf);
  seams_hbond_tcf_destroy(tcf);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");

  fn = "seams_reorient_create";
  seams_reorient *rot = NULL;
  expect(seams_reorient_create(1, 4, 1, 1.0, NULL), SEAMS_ERR_NULL, fn, "null out");
  expect(seams_reorient_create(0, 4, 1, 1.0, &rot), SEAMS_ERR_RANGE, fn, "zero n_vectors");
  expect(seams_reorient_create(1, 4, 1, -0.5, &rot), SEAMS_ERR_ARG, fn, "negative dt");
  expect(seams_reorient_create(1, 4, 1, 1.0, &rot), SEAMS_OK, fn, "valid");

  fn = "seams_reorient_curve";
  expect(seams_reorient_curve(NULL, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_NULL, fn,
         "null rot");
  expect(seams_reorient_curve(rot, NULL, NULL, NULL, NULL, 0, &nlags), SEAMS_ERR_STATE, fn,
         "empty rot");

  fn = "seams_reorient_fit";
  expect(seams_reorient_fit(NULL, 0.0, 0.0, &tc_i, NULL, NULL, NULL), SEAMS_ERR_NULL, fn,
         "null rot");
  expect(seams_reorient_fit(rot, 0.0, 0.0, NULL, NULL, NULL, NULL), SEAMS_ERR_NULL, fn,
         "no outputs");
  expect(seams_reorient_fit(rot, 0.0, 0.0, &tc_i, NULL, NULL, NULL), SEAMS_ERR_STATE, fn,
         "too few lags");

  fn = "seams_reorient_push";
  const double rv0[3] = {0, 0, 1}, rv1[3] = {0.6, 0, 0.8};
  expect(seams_reorient_push(NULL, rv0, 1), SEAMS_ERR_NULL, fn, "null rot");
  expect(seams_reorient_push(rot, NULL, 1), SEAMS_ERR_NULL, fn, "null vectors");
  expect(seams_reorient_push(rot, rv0, 2), SEAMS_ERR_RANGE, fn, "wrong count");
  expect(seams_reorient_push(rot, pnan, 1), SEAMS_ERR_ARG, fn, "nan vectors");
  expect(seams_reorient_push(rot, rv0, 1), SEAMS_OK, fn, "frame 0");
  expect(seams_reorient_push(rot, rv1, 1), SEAMS_OK, fn, "frame 1");

  fn = "seams_reorient_curve";
  expect(seams_reorient_curve(rot, lt, mtot, maxl, norig, 1, &nlags), SEAMS_ERR_RANGE, fn,
         "short cap");
  expect(seams_reorient_curve(rot, lt, mtot, maxl, norig, 4, &nlags), SEAMS_OK, fn, "valid");

  fn = "seams_reorient_fit";
  expect(seams_reorient_fit(rot, 2.0, 1.0, &tc_i, &tc_e, &ts_i, &ts_e), SEAMS_ERR_RANGE, fn,
         "inverted window");
  expect(seams_reorient_fit(rot, 0.0, 0.0, &tc_i, &tc_e, &ts_i, &ts_e), SEAMS_OK, fn, "valid");

  fn = "seams_reorient_destroy";
  seams_reorient_destroy(NULL);
  cover(fn);
  seams_reorient_destroy(rot);
  seams_reorient_destroy(rot);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

static void pore_contract(void) {
  size_t n_out = 0;
  const char *fn = "seams_density_fractional";
  expect(seams_density_fractional(NULL, 0, 4, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0,
                                  &n_out),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_density_fractional(g_empty, 0, 4, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL,
                                  0, &n_out),
         SEAMS_ERR_STATE, fn, "frame never filled");
  expect(seams_density_fractional(g_good, 0, 4, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0,
                                  NULL),
         SEAMS_ERR_NULL, fn, "NULL n_out");
  expect(seams_density_fractional(g_good, 0, 0, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0,
                                  &n_out),
         SEAMS_ERR_RANGE, fn, "zero bins");
  expect(seams_density_fractional(g_good, 0, 4, 3, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0,
                                  &n_out),
         SEAMS_ERR_RANGE, fn, "axis 3");
  const double short_dir[2] = {0.0, 0.0};
  expect(seams_density_fractional(g_good, 0, 4, 2, short_dir, 2, 0.0, NULL, 0, NULL, NULL, NULL,
                                  NULL, 0, &n_out),
         SEAMS_ERR_RANGE, fn, "short direction");
  const double zero_dir[3] = {0.0, 0.0, 0.0};
  expect(seams_density_fractional(g_good, 0, 4, 2, zero_dir, 3, 0.0, NULL, 0, NULL, NULL, NULL,
                                  NULL, 0, &n_out),
         SEAMS_ERR_ARG, fn, "zero direction");
  double bad_mass = -1.0;
  expect(seams_density_fractional(g_good, 1, 4, 2, NULL, 0, 0.0, &bad_mass, 1, NULL, NULL, NULL,
                                  NULL, 0, &n_out),
         SEAMS_ERR_RANGE, fn, "masses shorter than the atom count");
  double masses[N_MAX];
  for (int i = 0; i < g_n; ++i) {
    masses[i] = 1.0;
  }
  masses[0] = -1.0;
  expect(seams_density_fractional(g_good, 0, 4, 2, NULL, 0, 0.0, masses, (size_t)g_n, NULL, NULL,
                                  NULL, NULL, 0, &n_out),
         SEAMS_ERR_ARG, fn, "negative mass");
  expect(seams_density_fractional(g_good, 0, 4, 2, NULL, 0, 0.0, NULL, 0, g_dbuf, NULL, NULL, NULL,
                                  3, &n_out),
         SEAMS_ERR_RANGE, fn, "short column");
  truth(n_out == 4, fn, "short column still reports the bin count");
  expect(seams_density_fractional(g_good, 0, 4, 2, NULL, 0, 0.0, NULL, 0, NULL, NULL, NULL, NULL, 0,
                                  &n_out),
         SEAMS_OK, fn, "query");
  truth(n_out == 4, fn, "four bins");
  expect(seams_density_fractional(g_good, 0, 4, 2, NULL, 0, 0.0, NULL, 0, g_dbuf, g_dbuf2, g_dbuf3,
                                  g_dbuf, 4, &n_out),
         SEAMS_OK, fn, "filled columns");

  fn = "seams_pore_frame";
  double axis[3], centre[3], frac[3];
  int index = -1;
  expect(seams_pore_frame(NULL, 0, -1, NULL, 0, NULL, 0, axis, centre, frac, &index),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_pore_frame(g_empty, 0, -1, NULL, 0, NULL, 0, axis, centre, frac, &index),
         SEAMS_ERR_STATE, fn, "frame never filled");
  expect(seams_pore_frame(g_good, 0, -1, NULL, 0, NULL, 0, NULL, centre, frac, &index),
         SEAMS_ERR_NULL, fn, "NULL axis");
  expect(seams_pore_frame(g_good, 0, 3, NULL, 0, NULL, 0, axis, centre, frac, &index),
         SEAMS_ERR_RANGE, fn, "axis 3");
  expect(seams_pore_frame(g_good, 0, -1, short_dir, 2, NULL, 0, axis, centre, frac, &index),
         SEAMS_ERR_RANGE, fn, "short direction");
  const double diagonal[3] = {1.0, 1.0, 0.0};
  expect(seams_pore_frame(g_good, 0, -1, diagonal, 3, NULL, 0, axis, centre, frac, &index),
         SEAMS_ERR_ARG, fn, "direction is not a cell edge");
  expect(seams_pore_frame(g_good, 0, -1, NULL, 0, NULL, 0, axis, centre, frac, &index), SEAMS_OK,
         fn, "longest edge");
  truth(index == 0, fn, "equal edges keep axis 0");

  fn = "seams_pore_profiles";
  size_t nr = 0, nt = 0, ns = 0;
  expect(seams_pore_profiles(NULL, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_pore_profiles(g_empty, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_STATE, fn, "frame never filled");
  expect(seams_pore_profiles(g_good, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, NULL, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_NULL, fn, "NULL radial count");
  expect(seams_pore_profiles(g_good, 0, 0, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_RANGE, fn, "zero radial bins");
  expect(seams_pore_profiles(g_good, 0, 4, 4, 4, -1.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_RANGE, fn, "negative r_max");
  expect(seams_pore_profiles(g_good, 0, 4, 4, 4, 0.0, 2, diagonal, 3, NULL, 0, 0, 0.0, NULL, 0,
                             NULL, NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL,
                             NULL, NULL, NULL, 0, &ns),
         SEAMS_ERR_ARG, fn, "direction is not a cell edge");
  expect(seams_pore_profiles(g_good, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, g_dbuf,
                             NULL, NULL, NULL, 3, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_ERR_RANGE, fn, "short radial column");
  expect(seams_pore_profiles(g_good, 0, 4, 4, 4, 0.0, 2, NULL, 0, NULL, 0, 0, 0.0, NULL, 0, NULL,
                             NULL, NULL, NULL, 0, &nr, NULL, NULL, NULL, NULL, 0, &nt, NULL, NULL,
                             NULL, NULL, 0, &ns),
         SEAMS_OK, fn, "query");
  truth(nr == 4 && nt == 4 && ns == 4, fn, "four bins on each profile");

  fn = "seams_host_guest";
  size_t ng = 0, nty = 0;
  expect(seams_host_guest(NULL, 1, 0, 3.5, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nty, NULL, 0),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_host_guest(g_empty, 1, 0, 3.5, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nty, NULL,
                          0),
         SEAMS_ERR_STATE, fn, "frame never filled");
  expect(seams_host_guest(g_good, 1, 0, 3.5, NULL, NULL, NULL, NULL, 0, NULL, NULL, 0, &nty, NULL,
                          0),
         SEAMS_ERR_NULL, fn, "NULL guest count");
  expect(seams_host_guest(g_good, 0, 0, 3.5, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nty, NULL, 0),
         SEAMS_ERR_RANGE, fn, "guest type 0");
  expect(seams_host_guest(g_good, 1, 0, -1.0, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nty, NULL,
                          0),
         SEAMS_ERR_RANGE, fn, "negative cutoff");
  expect(seams_host_guest(g_good, 1, 0, 3.5, g_ibuf, NULL, NULL, NULL, 1, &ng, NULL, 0, &nty, NULL,
                          0),
         SEAMS_ERR_RANGE, fn, "short guest column");
  expect(seams_host_guest(g_good, 1, 0, 0.0, NULL, NULL, NULL, NULL, 0, &ng, NULL, 0, &nty, NULL, 0),
         SEAMS_OK, fn, "query");
  truth(ng == (size_t)g_n && nty == 0, fn, "every atom is a guest and no framework type remains");

  fn = "seams_soap_spectrum";
  size_t soap_dim = 0;
  double soap_small[1] = {0.0};
  expect(seams_soap_spectrum(NULL, 2, 2, 3.5, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_soap_spectrum(g_good, 2, 2, 3.5, 0.5, NULL, 0, NULL, 0, NULL),
         SEAMS_ERR_NULL, fn, "NULL dim_out");
  expect(seams_soap_spectrum(g_empty, 2, 2, 3.5, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_STATE, fn, "frame never filled");
  expect(seams_soap_spectrum(g_good, 0, 2, 3.5, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "n_max 0");
  expect(seams_soap_spectrum(g_good, 2, -1, 3.5, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "negative l_max");
  expect(seams_soap_spectrum(g_good, 2, 2, 0.0, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "non-positive cutoff");
  expect(seams_soap_spectrum(g_good, 2, 2, 3.5, 0.0, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "non-positive sigma");
  expect(seams_soap_spectrum(g_good, 2, 2, 3.5, 0.5, soap_small, 1, NULL, 0, &soap_dim),
         SEAMS_ERR_RANGE, fn, "short values buffer");
  expect(seams_soap_spectrum(g_good, 2, 2, 3.5, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_OK, fn, "query");
  truth(soap_dim > 0, fn, "positive per-atom SOAP dimension");
  expect(seams_soap_spectrum(g_good, 2, 2, INFINITY, 0.5, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "infinite SOAP cutoff");
  expect(seams_soap_spectrum(g_good, 2, 2, 3.5, NAN, NULL, 0, NULL, 0, &soap_dim),
         SEAMS_ERR_ARG, fn, "nonfinite Gaussian width");

  fn = "seams_soap_spectrum_route";
  size_t route_dim = 0;
  expect(seams_soap_spectrum_route(NULL, 2, 2, 3.5, 0.5, SEAMS_SOAP_PROCESS, NULL, 0, NULL, 0,
                                   &route_dim),
         SEAMS_ERR_NULL, fn, "NULL frame");
  expect(seams_soap_spectrum_route(g_good, 2, 2, 3.5, 0.5, 3, NULL, 0, NULL, 0, &route_dim),
         SEAMS_ERR_ARG, fn, "unknown route");
  expect(seams_soap_spectrum_route(g_good, 2, 2, 3.5, 0.5, SEAMS_SOAP_PROCESS, NULL, 0, NULL, 0,
                                   &route_dim),
         SEAMS_OK, fn, "query");
  truth(route_dim == soap_dim, fn, "the dimension of seams_soap_spectrum");
}

/* ------------------------------------------------------------------ */
/* Smooth collective variables                                         */

/* The four tetrahedron vertices give G = a^2 I. Its determinant lies
 * outside binary64 at both scales, but the volume and gradient fit. */
static void cv_volume_contract(void) {
  const char *fn = "seams_cv_value";
  for (int exponent = -200; exponent <= 200; exponent += 400) {
    const double a = ldexp(1.0, exponent);
    const double lo = 7 * a, hi = 9 * a;
    const double xyz[12] = {hi, hi, hi, hi, lo, lo, lo, hi, lo, lo, lo, hi};
    const double box[9] = {0, 0, 0, 16 * a, 16 * a, 16 * a, 0, 0, 0};
    seams_system *sys = seams_system_create();
    seams_cv *cv = NULL;
    expect(seams_system_set_atoms(sys, xyz, 4, box, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "scaled tetrahedron");
    expect(seams_cv_create(a, 0, 6, 0, 3 * a, 4 * a, 6, &cv), SEAMS_OK, "seams_cv_create",
           "scaled switch");
    expect(seams_cv_rebuild(cv, sys, 0, NULL, 0, 0), SEAMS_OK, "seams_cv_rebuild",
           "scaled tetrahedron");
    double volume = 0.0, grad[12] = {0};
    expect(seams_cv_value(cv, sys, SEAMS_CV_GYRATION_VOLUME, -1, &volume, grad, 12),
           SEAMS_OK, fn, "scaled gyration volume");
    const double expected = ldexp((20.0 / 3.0) * acos(-1.0) * sqrt(5.0), 3 * exponent);
    truth(fabs(volume / expected - 1.0) < 1e-15, fn, "volume scales as a cubed");
    for (int k = 0; k < 12; ++k) {
      const double sign = xyz[k] == hi ? 1.0 : -1.0;
      truth(fabs(grad[k] / (expected / (4 * a)) - sign) < 1e-15, fn,
            "volume gradient scales as a squared");
    }
    seams_cv_destroy(cv);
    seams_system_destroy(sys);
  }
}

static void cv_contract(void) {
  const char *fn = "seams_switch_rational";
  double s = 0.0;
  double ds = 0.0;
  expect(seams_switch_rational(2.8, 0.3, 2.6, 6, 12, 3.0, 3.5, NULL, &ds), SEAMS_ERR_NULL, fn,
         "null s");
  expect(seams_switch_rational(NAN, 0.3, 2.6, 6, 12, 3.0, 3.5, &s, &ds), SEAMS_ERR_RANGE, fn,
         "nan r");
  expect(seams_switch_rational(2.8, -0.3, 2.6, 6, 12, 3.0, 3.5, &s, &ds), SEAMS_ERR_RANGE, fn,
         "negative r0");
  expect(seams_switch_rational(2.8, 0.3, 2.6, 6, 4, 3.0, 3.5, &s, &ds), SEAMS_ERR_RANGE, fn,
         "m below n");
  expect(seams_switch_rational(2.8, 0.3, 2.6, INT_MIN, 0, 3.0, 3.5, &s, &ds), SEAMS_ERR_RANGE,
         fn, "negative n before doubling");
  truth(s == 0.0 && ds == 0.0, fn, "bad exponents leave the outputs unchanged");
  expect(seams_switch_rational(2.8, 0.3, 2.6, 6, 12, 3.5, 3.5, &s, &ds), SEAMS_ERR_RANGE, fn,
         "empty taper");
  expect(seams_switch_rational(2.8, 0.3, 2.6, 6, 12, 3.0, INFINITY, &s, &ds), SEAMS_ERR_RANGE,
         fn, "infinite d_max");
  expect(seams_switch_rational(2.8, 0.3, 2.6, 6, 12, 3.0, 3.5, &s, NULL), SEAMS_OK, fn,
         "null dsdr");
  truth(s > 0.0 && s < 1.0, fn, "s between zero and one");
  /* At 9/8 the value is 1 / (1 + (9/8)^2048). Rounding the
   * reciprocal before taking the power loses about 1e-13. */
  double only = 0.0;
  expect(seams_switch_rational(1.125, 1, 0, 2048, 4096, 2, 3, &only, NULL), SEAMS_OK, fn,
         "large exponent without slope");
  expect(seams_switch_rational(1.125, 1, 0, 2048, 4096, 2, 3, &s, &ds), SEAMS_OK, fn,
         "large exponent with slope");
  truth(only == s, fn, "same value with and without slope");
  truth(fabs(s / 1.73633703173862278258e-105 - 1.0) < 1e-15, fn, "large exponent value");
  truth(fabs(ds / -3.16090510311173285220e-102 - 1.0) < 1e-15, fn, "large exponent slope");

  /* At x = 1/2 the rounded value is one. The derivative still contains
   * -2048 * 2^-2047 / r0, well within the normal range. */
  expect(seams_switch_rational(0x1p-1061, 0x1p-1060, 0, 2048, 4096, 2, 3, &s, &ds),
         SEAMS_OK, fn, "subnormal length scale");
  truth(s == 1.0 && ds == -0x1p-976, fn, "normal slope after scaling");

  expect(seams_switch_rational(0x1p-1020, 1, 0, 6, 12, 0, 0x1p-380, &s, &ds),
         SEAMS_OK, fn, "short taper");
  truth(s == 1.0 && ds == -30 * 0x1p-900, fn, "taper slope after scaling");

  fn = "seams_cv_create";
  seams_cv *cv = NULL;
  expect(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.2, 6, NULL), SEAMS_ERR_NULL, fn, "null out");
  expect(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.2, 2, &cv), SEAMS_ERR_RANGE, fn,
         "max_ring 2");
  expect(seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.2, 11, &cv), SEAMS_ERR_RANGE, fn,
         "max_ring 11");
  expect(seams_cv_create(0.3, 2.6, INT_MIN, 0, 3.0, 3.2, 6, &cv), SEAMS_ERR_RANGE, fn,
         "negative n before doubling");
  expect(seams_cv_create(0.3, 3.1, 6, 12, 3.0, 3.2, 6, &cv), SEAMS_ERR_RANGE, fn,
         "d0 above d_on");
  truth(cv == NULL, fn, "out cleared on failure");
  expect(seams_cv_create(0.3, 2.8, 6, 0, 3.0, 3.2, 6, &cv), SEAMS_OK, fn, "valid");

  fn = "seams_cv_topology";
  size_t ne = 0;
  size_t nr = 0;
  size_t np = 0;
  expect(seams_cv_topology(NULL, &ne, &nr, &np), SEAMS_ERR_NULL, fn, "null cv");
  expect(seams_cv_topology(cv, NULL, NULL, NULL), SEAMS_ERR_NULL, fn, "every output null");
  expect(seams_cv_topology(cv, &ne, &nr, &np), SEAMS_ERR_STATE, fn, "before rebuild");

  fn = "seams_cv_value";
  double v = 0.0;
  double grad[3 * N_MAX];
  expect(seams_cv_value(cv, g_good, SEAMS_CV_RING_COUNT, 6, &v, NULL, 0), SEAMS_ERR_STATE, fn,
         "before rebuild");

  fn = "seams_cv_needs_rebuild";
  int stale = -1;
  expect(seams_cv_needs_rebuild(NULL, g_good, &stale), SEAMS_ERR_NULL, fn, "null cv");
  expect(seams_cv_needs_rebuild(cv, g_good, NULL), SEAMS_ERR_NULL, fn, "null stale");
  expect(seams_cv_needs_rebuild(cv, g_empty, &stale), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_cv_needs_rebuild(cv, g_good, &stale), SEAMS_OK, fn, "before rebuild");
  truth(stale == 1, fn, "stale before rebuild");

  fn = "seams_cv_rebuild";
  const int dup[3] = {0, 1, 0};
  const int out_of_frame[2] = {0, N_MAX + 1};
  expect(seams_cv_rebuild(NULL, g_good, 0, NULL, 0, 0.3), SEAMS_ERR_NULL, fn, "null cv");
  expect(seams_cv_rebuild(cv, NULL, 0, NULL, 0, 0.3), SEAMS_ERR_NULL, fn, "null system");
  expect(seams_cv_rebuild(cv, g_empty, 0, NULL, 0, 0.3), SEAMS_ERR_STATE, fn, "no frame");
  expect(seams_cv_rebuild(cv, g_good, 0, NULL, 0, -0.1), SEAMS_ERR_RANGE, fn, "negative skin");
  expect(seams_cv_rebuild(cv, g_good, 0, NULL, 0, NAN), SEAMS_ERR_RANGE, fn, "nan skin");
  expect(seams_cv_rebuild(cv, g_good, 0, NULL, 0, 4.0), SEAMS_ERR_BOX, fn,
         "list wider than half the cell");
  expect(seams_cv_rebuild(cv, g_good, 0, dup, 3, 0.3), SEAMS_ERR_ARG, fn, "repeated atom");
  expect(seams_cv_rebuild(cv, g_good, 0, out_of_frame, 2, 0.3), SEAMS_ERR_RANGE, fn,
         "atom outside the frame");
  expect(seams_cv_rebuild(cv, g_good, 0, NULL, 0, 0.3), SEAMS_OK, fn, "valid");

  /* Edges 1e8, 1e8 and 20 pass the half-cell check and overflow linkcell's
   * bins. The mutual graph of seams_neighbours_build fails the same way. */
  {
    seams_system *wide = seams_system_create();
    const double xyz[6] = {1.0, 1.0, 1.0, 2.0, 1.2, 1.1};
    const double box[9] = {0.0, 0.0, 0.0, 1.0e8, 1.0e8, 20.0, 0.0, 0.0, 0.0};
    expect(seams_system_set_atoms(wide, xyz, 2, box, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "1e8 by 1e8 by 20 cell");
    expect(seams_cv_rebuild(cv, wide, 0, NULL, 0, 0.3), SEAMS_ERR_RANGE, fn,
           "linked-cell mesh is too fine");
    const char *msg = seams_last_error_message();
    truth(msg != NULL && strstr(msg, "linked-cell mesh is too fine") != NULL, fn,
          "mesh message");
    seams_system *mesh = seams_system_create();
    expect(seams_system_set_atoms(mesh, g_xyz, (size_t)g_n, box, 9, g_types, NULL),
           SEAMS_OK, "seams_system_set_atoms", "same atoms, too-fine cell");
    stale = 0;
    expect(seams_cv_needs_rebuild(cv, mesh, &stale), SEAMS_OK, "seams_cv_needs_rebuild",
           "compares state and does not bin");
    truth(stale == 1, "seams_cv_needs_rebuild", "stale when only the cell differs");
    seams_system_destroy(mesh);
    seams_system_destroy(wide);
  }

  /* Skin 0.1. Moving the origin atom by 30 * 2^52 on the same cell makes
   * the minimum-image coefficient too large. stale is left as it was. */
  {
    fn = "seams_cv_needs_rebuild";
    seams_cv *far = NULL;
    expect(seams_cv_create(0.3, 2.8, 6, 0, 3.0, 3.2, 6, &far), SEAMS_OK, "seams_cv_create",
           "far-move workspace");
    seams_system *moved = seams_system_create();
    const double xyz[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    const double box[9] = {0.0, 0.0, 0.0, 30.0, 30.0, 30.0, 0.0, 0.0, 0.0};
    expect(seams_system_set_atoms(moved, xyz, 2, box, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "edge 30 before the far move");
    expect(seams_cv_rebuild(far, moved, 0, NULL, 0, 0.1), SEAMS_OK, "seams_cv_rebuild",
           "skin 0.1");
    const double shifted[6] = {30.0 * 4503599627370496.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    expect(seams_system_set_atoms(moved, shifted, 2, box, 9, NULL, NULL), SEAMS_OK,
           "seams_system_set_atoms", "move of 30 * 2^52");
    stale = 7;
    expect(seams_cv_needs_rebuild(far, moved, &stale), SEAMS_ERR_RANGE, fn,
           "far move on the same cell");
    truth(stale == 7, fn, "far move leaves stale unchanged");
    const char *moveMsg = seams_last_error_message();
    truth(moveMsg != NULL &&
              strstr(moveMsg, "minimum-image lattice coefficient exceeds binary64 integer precision") !=
                  NULL,
          fn, "far-move coefficient message");
    seams_cv_destroy(far);
    seams_system_destroy(moved);
    fn = "seams_cv_rebuild";
  }

  fn = "seams_cv_topology";
  expect(seams_cv_topology(cv, &ne, &nr, NULL), SEAMS_OK, fn, "valid");
  truth(ne == 2 * (size_t)g_n && nr == 2 * (size_t)g_n, fn,
        "ice Ic has two bonds and two six-rings per molecule");

  fn = "seams_cv_needs_rebuild";
  expect(seams_cv_needs_rebuild(cv, g_good, &stale), SEAMS_OK, fn, "after rebuild");
  truth(stale == 0, fn, "fresh after rebuild");

  fn = "seams_cv_value";
  const size_t dim = 3 * (size_t)g_n;
  expect(seams_cv_value(NULL, g_good, SEAMS_CV_RING_COUNT, 6, &v, NULL, 0), SEAMS_ERR_NULL, fn,
         "null cv");
  expect(seams_cv_value(cv, NULL, SEAMS_CV_RING_COUNT, 6, &v, NULL, 0), SEAMS_ERR_NULL, fn,
         "null system");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_RING_COUNT, 6, NULL, NULL, 0), SEAMS_ERR_NULL, fn,
         "null value");
  expect(seams_cv_value(cv, g_empty, SEAMS_CV_RING_COUNT, 6, &v, NULL, 0), SEAMS_ERR_STATE, fn,
         "no frame");
  expect(seams_cv_value(cv, g_good, 10, 0, &v, NULL, 0), SEAMS_ERR_RANGE, fn, "unknown kind");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_GYRATION_E2, -1, &v, NULL, 0), SEAMS_OK, fn,
         "eigenvalue product");
  truth(v > 0.0, fn, "eigenvalue product of ice is positive");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_RING_COUNT, 7, &v, NULL, 0), SEAMS_ERR_RANGE, fn,
         "ring size above max_ring");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_HEX_BASAL_PAIRS, 6, &v, NULL, 0), SEAMS_ERR_RANGE,
         fn, "hexagon pairs with arg 6");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_GYRATION_RG2, -2, &v, NULL, 0), SEAMS_ERR_RANGE,
         fn, "gyration weight -2");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_STATE, 0, &v, NULL, 0), SEAMS_ERR_RANGE, fn,
         "no state yet");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_RING_COUNT, 6, &v, grad, dim - 1),
         SEAMS_ERR_RANGE, fn, "short gradient");
  expect(seams_cv_value(cv, g_good, SEAMS_CV_RING_COUNT, 6, &v, grad, dim), SEAMS_OK, fn,
         "valid");
  /* Ideal ice Ic bonds sit at 2.75 A, below d0, so every weight is one. */
  truth(v == 2.0 * g_n, fn, "every ice Ic six-ring has weight one");

  fn = "seams_cv_state_clause";
  expect(seams_cv_state_clause(NULL, 0, SEAMS_CV_RING_COUNT, 6, 1.0, 1.0, 1), SEAMS_ERR_NULL,
         fn, "null cv");
  expect(seams_cv_state_clause(cv, 1, SEAMS_CV_RING_COUNT, 6, 1.0, 1.0, 1), SEAMS_ERR_RANGE,
         fn, "skips a state");
  expect(seams_cv_state_clause(cv, 0, 10, 0, 1.0, 1.0, 1), SEAMS_ERR_RANGE, fn, "unknown kind");
  expect(seams_cv_state_clause(cv, 0, SEAMS_CV_RING_COUNT, 6, 1.0, 0.0, 1), SEAMS_ERR_RANGE,
         fn, "zero width");
  expect(seams_cv_state_clause(cv, 0, SEAMS_CV_RING_COUNT, 6, NAN, 1.0, 1), SEAMS_ERR_RANGE,
         fn, "nan threshold");
  expect(seams_cv_state_clause(cv, 0, SEAMS_CV_STATE, 0, 0.0, 0.0, 1), SEAMS_ERR_RANGE, fn,
         "state refers to itself");
  expect(seams_cv_state_clause(cv, 0, SEAMS_CV_RING_COUNT, 6, 2.0 * g_n, 1.0, 1), SEAMS_OK,
         fn, "first state");
  expect(seams_cv_state_clause(cv, 1, SEAMS_CV_STATE, 0, 0.0, 0.0, 0), SEAMS_OK, fn,
         "complement");

  fn = "seams_cv_states";
  double chi[2] = {0.0, 0.0};
  size_t nstates = 0;
  expect(seams_cv_states(NULL, g_good, chi, 2, &nstates, NULL, 0), SEAMS_ERR_NULL, fn,
         "null cv");
  expect(seams_cv_states(cv, g_good, chi, 2, NULL, NULL, 0), SEAMS_ERR_NULL, fn,
         "null n_states");
  expect(seams_cv_states(cv, g_good, NULL, 0, &nstates, NULL, 0), SEAMS_OK, fn, "count query");
  truth(nstates == 2, fn, "two states");
  expect(seams_cv_states(cv, g_empty, chi, 2, &nstates, NULL, 0), SEAMS_ERR_STATE, fn,
         "no frame");
  expect(seams_cv_states(cv, g_good, chi, 1, &nstates, NULL, 0), SEAMS_ERR_RANGE, fn,
         "short chi");
  expect(seams_cv_states(cv, g_good, chi, 2, &nstates, grad, dim), SEAMS_ERR_RANGE, fn,
         "short gradient");
  expect(seams_cv_states(cv, g_good, chi, 2, &nstates, NULL, 0), SEAMS_OK, fn, "valid");
  truth(fabs(chi[0] - 0.5) < 1e-12 && fabs(chi[0] + chi[1] - 1.0) < 1e-12, fn,
        "logistic at its threshold and its complement");

  fn = "seams_cv_destroy";
  seams_cv_destroy(NULL);
  cover(fn);
  seams_cv_destroy(cv);
  seams_cv_destroy(cv);
  truth(seams_last_error_message()[0] != '\0', fn, "double destroy is reported");
}

/* ------------------------------------------------------------------ */

static void voronoi_contract(void) {
  const double point[] = {0.3, 0.0, 2.8};
  const double box[] = {0, 0, 0, 3, 3, 3, 0, 0, 0};
  seams_system *sys = seams_system_create();
  seams_voronoi *cells = NULL;
  const char *fn = "seams_voronoi_find";
  expect(seams_voronoi_find(NULL, 0, &cells), SEAMS_ERR_NULL, fn, "null system");
  expect(seams_voronoi_find(sys, 0, &cells), SEAMS_ERR_STATE, fn, "empty system");
  expect(seams_system_set_atoms(sys, point, 1, box, 9, NULL, NULL), SEAMS_OK, fn, "cube");
  expect(seams_voronoi_find(sys, -1, &cells), SEAMS_ERR_RANGE, fn, "negative seed radius");
  expect(seams_voronoi_find(sys, 0, &cells), SEAMS_OK, fn, "automatic seed radius");
  seams_system_destroy(sys);

  fn = "seams_voronoi_get_view";
  seams_voronoi_view view;
  expect(seams_voronoi_get_view(NULL, &view), SEAMS_ERR_NULL, fn, "null tessellation");
  expect(seams_voronoi_get_view(cells, NULL), SEAMS_ERR_NULL, fn, "null view");
  expect(seams_voronoi_get_view(cells, &view), SEAMS_OK, fn, "geometry owns its data");
  if (cells != NULL && view.n_sites == 1 && view.n_faces == 6 && view.n_vertices == 24) {
    truth(fabs(view.volumes[0] - 27.0) < 1e-11, fn, "volume");
    truth(fabs(view.surface_areas[0] - 54.0) < 1e-11, fn, "surface area");
    truth(view.site_offsets[0] == 0 && view.site_offsets[1] == 6, fn, "site offsets");
    truth(view.shifts != NULL, fn, "shifts pointer");
    unsigned seen_dirs = 0;
    for (size_t face = 0; face < view.n_faces; ++face) {
      truth(view.neighbours[face] == 0, fn, "self-image");
      truth(fabs(view.face_areas[face] - 9.0) < 1e-11, fn, "face area");
      truth(view.face_offsets[face + 1] - view.face_offsets[face] == 4, fn, "four vertices");
      const int sx = view.shifts[3 * face];
      const int sy = view.shifts[3 * face + 1];
      const int sz = view.shifts[3 * face + 2];
      truth(abs(sx) + abs(sy) + abs(sz) == 1, fn, "unit lattice shift");
      /* Three corners in turn span a positive volume with the site when they
         go round the face outwards. */
      const double *corner = view.vertex_offsets + 3 * view.face_offsets[face];
      const double turn =
          corner[0] * (corner[4] * corner[8] - corner[5] * corner[7]) +
          corner[1] * (corner[5] * corner[6] - corner[3] * corner[8]) +
          corner[2] * (corner[3] * corner[7] - corner[4] * corner[6]);
      truth(turn > 0.0, fn, "outward-wound vertices");
      if (sx == -1) seen_dirs |= 1u << 0;
      if (sx == 1) seen_dirs |= 1u << 1;
      if (sy == -1) seen_dirs |= 1u << 2;
      if (sy == 1) seen_dirs |= 1u << 3;
      if (sz == -1) seen_dirs |= 1u << 4;
      if (sz == 1) seen_dirs |= 1u << 5;
    }
    truth(seen_dirs == 0x3fu, fn, "all six axis shifts present");
  } else {
    truth(0, fn, "one site, six faces and 24 face vertices");
  }
  seams_voronoi_destroy(NULL);
  cover("seams_voronoi_destroy");
  seams_voronoi_destroy(cells);

  const double long_box[] = {0, 0, 0, 3, 3, 30, 0, 0, 0};
  sys = seams_system_create();
  fn = "seams_voronoi_find";
  expect(seams_system_set_atoms(sys, point, 1, long_box, 9, NULL, NULL),
         SEAMS_OK, fn, "elongated box");
  expect(seams_voronoi_find(sys, 1.25, &cells), SEAMS_OK, fn,
         "a small seed reaches the long periodic image");
  if (cells != NULL) {
    expect(seams_voronoi_get_view(cells, &view), SEAMS_OK, fn, "elongated box view");
    truth(view.n_faces == 6 && fabs(view.volumes[0] - 270.0) < 1e-10, fn,
          "all six periodic images partition the elongated box");
  }
  seams_voronoi_destroy(cells);
  seams_system_destroy(sys);

  /* Unwrapped orthorhombic lattice: verify view.shifts keeps shifts beyond one box. */
  const double sc_box[] = {0, 0, 0, 10, 10, 10, 0, 0, 0};
  double wrapped_xyz[125 * 3];
  double unwrapped_xyz[125 * 3];
  int wind[125][3];
  for (int ix = 0; ix < 5; ++ix) {
    for (int iy = 0; iy < 5; ++iy) {
      for (int iz = 0; iz < 5; ++iz) {
        const size_t idx = (size_t)((ix * 5 + iy) * 5 + iz);
        wind[idx][0] = (int)(idx % 5) - 2;
        wind[idx][1] = (int)((idx / 5) % 3) - 1;
        wind[idx][2] = (int)((idx / 15) % 5) - 2;
        wrapped_xyz[3 * idx] = 1.0 + 2.0 * (double)ix;
        wrapped_xyz[3 * idx + 1] = 1.0 + 2.0 * (double)iy;
        wrapped_xyz[3 * idx + 2] = 1.0 + 2.0 * (double)iz;
        unwrapped_xyz[3 * idx] = wrapped_xyz[3 * idx] + 10.0 * (double)wind[idx][0];
        unwrapped_xyz[3 * idx + 1] = wrapped_xyz[3 * idx + 1] + 10.0 * (double)wind[idx][1];
        unwrapped_xyz[3 * idx + 2] = wrapped_xyz[3 * idx + 2] + 10.0 * (double)wind[idx][2];
      }
    }
  }
  seams_system *sys_w = seams_system_create();
  seams_system *sys_u = seams_system_create();
  seams_voronoi *cells_w = NULL;
  seams_voronoi *cells_u = NULL;
  fn = "seams_voronoi_get_view";
  expect(seams_system_set_atoms(sys_w, wrapped_xyz, 125, sc_box, 9, NULL, NULL),
         SEAMS_OK, fn, "wrapped simple cubic");
  expect(seams_system_set_atoms(sys_u, unwrapped_xyz, 125, sc_box, 9, NULL, NULL),
         SEAMS_OK, fn, "unwrapped simple cubic");
  expect(seams_voronoi_find(sys_w, 0.0, &cells_w), SEAMS_OK, fn, "wrapped voronoi");
  expect(seams_voronoi_find(sys_u, 0.0, &cells_u), SEAMS_OK, fn, "unwrapped voronoi");
  if (cells_w != NULL && cells_u != NULL) {
    seams_voronoi_view vw;
    seams_voronoi_view vu;
    expect(seams_voronoi_get_view(cells_w, &vw), SEAMS_OK, fn, "wrapped view");
    expect(seams_voronoi_get_view(cells_u, &vu), SEAMS_OK, fn, "unwrapped view");
    truth(vw.n_sites == 125 && vu.n_sites == 125 && vw.n_faces == vu.n_faces,
          fn, "unwrapped site and face counts match");
    int saw_far_shift = 0;
    int all_matched = 1;
    for (size_t i = 0; i < vw.n_sites && all_matched; ++i) {
      const size_t wb = vw.site_offsets[i];
      const size_t we = vw.site_offsets[i + 1];
      const size_t ub = vu.site_offsets[i];
      const size_t ue = vu.site_offsets[i + 1];
      if (we - wb != ue - ub) {
        all_matched = 0;
        break;
      }
      for (size_t f = wb; f < we; ++f) {
        const int nb = vw.neighbours[f];
        const int ex = vw.shifts[3 * f] + wind[i][0] - wind[nb][0];
        const int ey = vw.shifts[3 * f + 1] + wind[i][1] - wind[nb][1];
        const int ez = vw.shifts[3 * f + 2] + wind[i][2] - wind[nb][2];
        if (ex > 1 || ex < -1 || ey > 1 || ey < -1 || ez > 1 || ez < -1) {
          saw_far_shift = 1;
        }
        int found = 0;
        for (size_t g = ub; g < ue; ++g) {
          if (vu.neighbours[g] == nb && vu.shifts[3 * g] == ex &&
              vu.shifts[3 * g + 1] == ey && vu.shifts[3 * g + 2] == ez) {
            found = 1;
            break;
          }
        }
        if (!found) {
          all_matched = 0;
          break;
        }
      }
    }
    truth(saw_far_shift, fn, "unwrapped view exercised shifts beyond one box");
    truth(all_matched, fn, "unwrapped view.shifts matches wrapped plus winding");
  }
  seams_voronoi_destroy(cells_w);
  seams_voronoi_destroy(cells_u);
  seams_system_destroy(sys_w);
  seams_system_destroy(sys_u);
}

static void radical_voronoi_contract(void) {
  /* Caesium chloride lattice of edge a. The planes to the eight unlike neighbours cut the
   * octahedron |x| + |y| + |z| <= t, and the six images of a site cut off its corners. */
  const double a = 4.0;
  const double points[] = {0, 0, 0, 2, 2, 2};
  const double box[] = {0, 0, 0, 4, 4, 4, 0, 0, 0};
  const double radii[] = {1.5, 1.0};
  const char *fn = "seams_voronoi_find_radical";
  seams_system *sys = seams_system_create();
  seams_voronoi *cells = NULL;
  expect(seams_voronoi_find_radical(NULL, radii, 2, 0, &cells), SEAMS_ERR_NULL, fn, "null system");
  expect(seams_voronoi_find_radical(sys, radii, 2, 0, &cells), SEAMS_ERR_STATE, fn, "empty system");
  expect(seams_system_set_atoms(sys, points, 2, box, 9, NULL, NULL), SEAMS_OK, fn, "two sites");
  expect(seams_voronoi_find_radical(sys, radii, 2, 0, NULL), SEAMS_ERR_NULL, fn, "null result");
  expect(seams_voronoi_find_radical(sys, NULL, 2, 0, &cells), SEAMS_ERR_NULL, fn, "null radii");
  expect(seams_voronoi_find_radical(sys, radii, 1, 0, &cells), SEAMS_ERR_ARG, fn, "one radius");
  expect(seams_voronoi_find_radical(sys, radii, 3, 0, &cells), SEAMS_ERR_ARG, fn, "three radii");
  expect(seams_voronoi_find_radical(sys, radii, 2, -1, &cells), SEAMS_ERR_RANGE, fn,
         "negative seed radius");
  const double refused[] = {-1.0, NAN, INFINITY, DBL_MAX};
  for (size_t k = 0; k < sizeof refused / sizeof refused[0]; ++k) {
    const double wrong[] = {1.5, refused[k]};
    expect(seams_voronoi_find_radical(sys, wrong, 2, 0, &cells), SEAMS_ERR_RANGE, fn,
           "a radius that is negative, not finite or has no square");
  }
  truth(cells == NULL, fn, "a refused call gives no result");

  expect(seams_voronoi_find_radical(sys, radii, 2, 0, &cells), SEAMS_OK, fn, "mixed radii");
  seams_voronoi_view view;
  if (cells != NULL && seams_voronoi_get_view(cells, &view) == SEAMS_OK && view.n_sites == 2) {
    for (int site = 0; site < 2; ++site) {
      const double sign = site == 0 ? 1.0 : -1.0;
      const double shift = sign * (radii[0] * radii[0] - radii[1] * radii[1]) / a;
      const double t = 0.75 * a + shift;
      const double h = t - 0.5 * a;
      const double volume = 4.0 * t * t * t / 3.0 - 4.0 * h * h * h;
      truth(fabs(view.volumes[site] - volume) < 1e-11, fn, "volume of a truncated octahedron");
      truth(view.site_offsets[site + 1] - view.site_offsets[site] == 14, fn, "fourteen faces");
      for (size_t face = view.site_offsets[site]; face < view.site_offsets[site + 1]; ++face) {
        const double area = view.neighbours[face] == site
                                ? 2.0 * h * h
                                : 0.5 * sqrt(3.0) * (t * t - 3.0 * h * h);
        truth(fabs(view.face_areas[face] - area) < 1e-11, fn, "area of a square or a hexagon");
      }
    }
  } else {
    truth(0, fn, "two cells");
  }
  seams_voronoi_destroy(cells);

  /* The second site lies in the cell of every image of the first. */
  const double swallowing[] = {3.5, 0.1};
  expect(seams_voronoi_find_radical(sys, swallowing, 2, 0, &cells), SEAMS_OK, fn,
         "a site without a cell");
  if (cells != NULL && seams_voronoi_get_view(cells, &view) == SEAMS_OK && view.n_sites == 2) {
    truth(fabs(view.volumes[0] - 64.0) < 1e-11 && view.volumes[1] == 0.0 &&
              view.surface_areas[1] == 0.0,
          fn, "the larger site owns the box");
    truth(view.n_faces == 6 && view.site_offsets[1] == 6 && view.site_offsets[2] == 6, fn,
          "a site without a cell has no face");
  } else {
    truth(0, fn, "one cell and one empty row");
  }
  seams_voronoi_destroy(cells);

  /* Equal radii give the ordinary cells. */
  const double equal[] = {1.3, 1.3};
  seams_voronoi *ordinary = NULL;
  expect(seams_voronoi_find_radical(sys, equal, 2, 0, &cells), SEAMS_OK, fn, "equal radii");
  expect(seams_voronoi_find(sys, 0, &ordinary), SEAMS_OK, fn, "ordinary cells");
  seams_voronoi_view plain;
  if (cells != NULL && ordinary != NULL && seams_voronoi_get_view(cells, &view) == SEAMS_OK &&
      seams_voronoi_get_view(ordinary, &plain) == SEAMS_OK) {
    truth(view.n_faces == plain.n_faces && fabs(view.volumes[0] - plain.volumes[0]) < 1e-11 &&
              fabs(view.volumes[1] - plain.volumes[1]) < 1e-11,
          fn, "equal radii give the ordinary cells");
  }
  seams_voronoi_destroy(ordinary);
  seams_voronoi_destroy(cells);

  const double together[] = {1, 1, 1, 1, 1, 1};
  expect(seams_system_set_atoms(sys, together, 2, box, 9, NULL, NULL), SEAMS_OK, fn,
         "two sites at one position");
  expect(seams_voronoi_find_radical(sys, equal, 2, 0, &cells), SEAMS_ERR_ARG, fn,
         "equal radii at one position");
  seams_system_destroy(sys);
}

/* Two waters with the massless site of a four-site model (type 3), which is nearer
 * to both hydrogens than the oxygen is. */
static void charge_site_contract(void) {
  const char *fn = "seams_directed_hbonds";
  const double box[9] = {0, 0, 0, 20.0, 20.0, 20.0, 0, 0, 0};
  const double xyz[8 * 3] = {
      5.0, 5.0, 5.0,       /* O1 */
      5.9572, 5.0, 5.0,    /* H11 pointing to O2 */
      4.76, 5.9266, 5.0,   /* H12 */
      5.0946, 5.1223, 5.0, /* M1 */
      7.8, 5.0, 5.0,       /* O2 */
      8.3859, 5.7569, 5.0, /* H21 */
      8.3859, 4.2431, 5.0, /* H22 */
      7.9546, 5.0, 5.0,    /* M2 */
  };
  const int types[8] = {1, 2, 2, 3, 1, 2, 2, 3};
  const int ids[8] = {1, 2, 3, 4, 5, 6, 7, 8};
  const int mols[8] = {1, 1, 1, 1, 2, 2, 2, 2};
  const int oxygen = 1;
  seams_directed_hbond edge;
  memset(&edge, 0, sizeof edge);
  edge.size = (uint32_t)sizeof edge;
  size_t n = 0;
  seams_system *sys = seams_system_create();
  expect(seams_system_set_atoms(sys, xyz, 8, box, 9, types, ids), SEAMS_OK,
         "seams_system_set_atoms", "two four-site waters");
  expect(seams_set_mols(sys, mols, 8), SEAMS_OK, "seams_set_mols", "two four-site waters");
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, &oxygen, 1, &oxygen, 1, 2, 1, &edge, 1, &n),
         SEAMS_OK, fn, "two four-site waters");
  truth(n == 1 && edge.donor == 0 && edge.hydrogen == 1 && edge.acceptor == 4, fn,
        "a charge site takes no hydrogen from its oxygen");
  seams_system_destroy(sys);
}

/* Two waters stored without molecule IDs. The oxygens and the hydrogens pair by
 * their places when every atom has its own ID as molecule and when it has 0. */
static void without_molecules_contract(void) {
  const double box[9] = {0, 0, 0, 20.0, 20.0, 20.0, 0, 0, 0};
  const double oxygens[2 * 3] = {5.0, 5.0, 5.0, 7.8, 5.0, 5.0};
  const double hydrogens[4 * 3] = {
      5.9572, 5.0, 5.0,    /* H11 pointing to O2 */
      4.76, 5.9266, 5.0,   /* H12 */
      8.3859, 5.7569, 5.0, /* H21 */
      8.3859, 4.2431, 5.0, /* H22 */
  };
  const int types[2] = {1, 1};
  const int htypes[4] = {2, 2, 2, 2};
  const int zeros[6] = {0};
  const int oxygen = 1;
  seams_system *sys = seams_system_create();
  expect(seams_system_set_hydrogen_frame(sys, oxygens, 2, types, NULL, NULL, hydrogens, 4, htypes,
                                         NULL, NULL, box, 9),
         SEAMS_OK, "seams_system_set_hydrogen_frame", "two waters without molecules");
  for (int pass = 0; pass < 2; ++pass) {
    int bonds = 0;
    size_t n = 0;
    seams_hbond_edge edge;
    seams_directed_hbond directed;
    memset(&edge, 0, sizeof edge);
    memset(&directed, 0, sizeof directed);
    edge.size = (uint32_t)sizeof edge;
    directed.size = (uint32_t)sizeof directed;
    expect(seams_hbonds(sys, 3.5, 1, 2, 2.42, 30.0, &bonds), SEAMS_OK, "seams_hbonds",
           "two waters without molecules");
    truth(bonds == 1, "seams_hbonds", "the bond of two waters without molecules");
    expect(seams_hbond_edges(sys, 3.5, 1, 2, 2.42, 30.0, SEAMS_HBOND_EDGE_WITH_H, &edge, 1, &n),
           SEAMS_OK, "seams_hbond_edges", "two waters without molecules");
    truth(n == 1 && edge.donor == 0 && edge.hydrogen == 2 && edge.acceptor == 1,
          "seams_hbond_edges", "the bond of two waters without molecules");
    expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, &oxygen, 1, &oxygen, 1, 2, 1, &directed, 1,
                                 &n),
           SEAMS_OK, "seams_directed_hbonds", "two waters without molecules");
    truth(n == 1 && directed.donor == 0 && directed.hydrogen == 2 && directed.acceptor == 1,
          "seams_directed_hbonds", "the bond of two waters without molecules");
    expect(seams_set_mols(sys, zeros, 6), SEAMS_OK, "seams_set_mols", "molecule 0 for every atom");
  }
  seams_system_destroy(sys);
}

static void two_pass_cache_contract(void) {
  /* Two waters forming one directed H-bond: O1(1) -> H1(2) ... O2(1). */
  const double box[9] = {0, 0, 0, 20.0, 20.0, 20.0, 0, 0, 0};
  double xyz[6 * 3] = {
      5.0, 5.0, 5.0,  /* O1 */
      5.95, 5.0, 5.0, /* H11 pointing to O2 */
      4.7, 5.9, 5.0,  /* H12 */
      7.8, 5.0, 5.0,  /* O2 */
      8.1, 5.9, 5.0,  /* H21 */
      8.1, 4.1, 5.0,  /* H22 */
  };
  const int types[6] = {1, 2, 2, 1, 2, 2};
  const int ids[6] = {1, 2, 3, 4, 5, 6};
  const int mols_diff[6] = {1, 1, 1, 2, 2, 2};
  const int mols_same[6] = {1, 1, 1, 1, 1, 1};
  const int otype[1] = {1};

  seams_system *sys = seams_system_create();
  expect(seams_system_set_atoms(sys, xyz, 6, box, 9, types, ids), SEAMS_OK,
         "seams_system_set_atoms", "two-pass cache frame");
  expect(seams_set_mols(sys, mols_diff, 6), SEAMS_OK, "seams_set_mols", "distinct molecules");

  /* Two-pass directed H-bond query + fill. */
  size_t n = 0;
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, NULL, 0, &n),
         SEAMS_OK, "seams_directed_hbonds", "size query");
  truth(n == 1, "seams_directed_hbonds", "dimer has one directed H-bond");
  seams_directed_hbond edge;
  memset(&edge, 0, sizeof edge);
  edge.size = (uint32_t)sizeof edge;
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, &edge, 1, &n),
         SEAMS_OK, "seams_directed_hbonds", "cached fill");
  truth(n == 1 && edge.donor == 0 && edge.hydrogen == 1 && edge.acceptor == 3,
        "seams_directed_hbonds", "cached edge indices match dimer");

  /* Mutating molIDs invalidates the directed H-bond cache. */
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, NULL, 0, &n),
         SEAMS_OK, "seams_directed_hbonds", "re-populate cache");
  expect(seams_set_mols(sys, mols_same, 6), SEAMS_OK, "seams_set_mols", "merge molecules");
  edge.size = (uint32_t)sizeof edge;
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, &edge, 1, &n),
         SEAMS_OK, "seams_directed_hbonds", "invalidated after set_mols");
  truth(n == 0, "seams_directed_hbonds", "exclude_same_mol drops merged dimer");

  /* Restore distinct molecules and verify set_positions invalidates cache. */
  expect(seams_set_mols(sys, mols_diff, 6), SEAMS_OK, "seams_set_mols", "restore molecules");
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, NULL, 0, &n),
         SEAMS_OK, "seams_directed_hbonds", "size query before move");
  truth(n == 1, "seams_directed_hbonds", "restored dimer bond");
  xyz[3 * 3] = 14.0; /* Move O2 far away. */
  expect(seams_system_set_positions(sys, xyz, 6, NULL, 0), SEAMS_OK,
         "seams_system_set_positions", "move acceptor away");
  edge.size = (uint32_t)sizeof edge;
  expect(seams_directed_hbonds(sys, 3.5, 2.42, 30.0, otype, 1, otype, 1, 2, 1, &edge, 1, &n),
         SEAMS_OK, "seams_directed_hbonds", "invalidated after set_positions");
  truth(n == 0, "seams_directed_hbonds", "moved dimer has no H-bond");

  /* RDF / running_cn / density_axis O(1) size query + short buffer + fill parity. */
  double vol_q = 0.0, vol_f = 0.0;
  size_t nb_q = 0, nb_f = 0;
  double r[8], g[8], cn[8], dz[6], drho[6];
  expect(seams_rdf(sys, 6.0, 8, 1, 1, NULL, NULL, NULL, 0, &nb_q, &vol_q), SEAMS_OK,
         "seams_rdf", "O(1) size query");
  expect(seams_rdf(sys, 6.0, 8, 1, 1, r, g, NULL, 4, &nb_f, &vol_f), SEAMS_ERR_RANGE,
         "seams_rdf", "short buffer rejected");
  expect(seams_rdf(sys, 6.0, 8, 1, 1, r, g, NULL, 8, &nb_f, &vol_f), SEAMS_OK,
         "seams_rdf", "full fill");
  truth(nb_q == 8 && nb_f == 8 && fabs(vol_q - vol_f) < 1e-9, "seams_rdf",
        "size query volume and bins match fill");

  expect(seams_running_cn(sys, 6.0, 8, 1, 1, NULL, NULL, 0, &nb_q), SEAMS_OK,
         "seams_running_cn", "O(1) size query");
  expect(seams_running_cn(sys, 6.0, 8, 1, 1, r, cn, 8, &nb_f), SEAMS_OK,
         "seams_running_cn", "full fill");
  truth(nb_q == 8 && nb_f == 8, "seams_running_cn", "size query matches fill");

  expect(seams_density_axis(sys, 1, 6, 2, NULL, NULL, 0, &nb_q), SEAMS_OK,
         "seams_density_axis", "O(1) size query");
  expect(seams_density_axis(sys, 1, 6, 2, dz, drho, 6, &nb_f), SEAMS_OK,
         "seams_density_axis", "full fill");
  truth(nb_q == 6 && nb_f == 6, "seams_density_axis", "size query matches fill");

  seams_system_destroy(sys);
}

static int coverage(const char *list) {
  FILE *in = fopen(list, "r");
  if (in == NULL) {
    fprintf(stderr, "FAIL cannot open %s\n", list);
    return 1;
  }
  char line[256];
  int missing = 0;
  int listed = 0;
  while (fgets(line, sizeof line, in) != NULL) {
    line[strcspn(line, "\r\n")] = '\0';
    if (line[0] == '\0' || line[0] == '#') {
      continue;
    }
    listed += 1;
    int seen = 0;
    for (int i = 0; i < g_ncovered; ++i) {
      if (strcmp(g_covered[i], line) == 0) {
        seen = 1;
        break;
      }
    }
    if (!seen) {
      fprintf(stderr, "FAIL %s has no contract test\n", line);
      missing += 1;
    }
  }
  fclose(in);
  printf("capi_contract: %d listed functions, %d covered names\n", listed, g_ncovered);
  return missing;
}

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s <symbols-list> <source-root>\n", argv[0]);
    return 2;
  }
  frames();
  meta_contract();
  frame_contract();
  frame_io_contract();
  finite_scan_contract();
  read_contract(argv[2]);
  hydrogen_frame_contract();
  analysis_contract();
  extreme_cells_contract();
  neighbour_cell_contract();
  neighbours_contract();
  rings_contract();
  cages_contract();
  brine_contract();
  leaning_ice_contract();
  fingerprint_contract();
  trajectory_contract();
  pore_contract();
  cv_contract();
  cv_volume_contract();
  voronoi_contract();
  radical_voronoi_contract();
  charge_site_contract();
  without_molecules_contract();
  two_pass_cache_contract();
  seams_system_destroy(g_good);
  seams_system_destroy(g_empty);
  seams_system_destroy(g_nan);
  seams_system_destroy(g_badbox);
  g_fails += coverage(argv[1]);
  printf("capi_contract: %d checks, %d failures\n", g_checks, g_fails);
  return g_fails == 0 ? 0 : 1;
}
