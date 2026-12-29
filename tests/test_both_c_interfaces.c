// Copyright (c) d-SEAMS developers
/* One C program on both C interfaces. libseams and libseams_lang each count
 * the frames of a file, and each keeps the reason of its own last failure.
 * The former names of the language interface are names of the C API as well.
 * This file leaves them out and asks the library itself whether it still has
 * them.
 *
 * Usage: test_both_c_interfaces DUMP FRAMES LANGUAGE_LIBRARY */
#include <seams.h>

#define SEAMS_LANG_DISABLE_DEPRECATED
#include <seams_lang.h>

#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fails = 0;

static void check(int ok, const char *what) {
  if (!ok) {
    fprintf(stderr, "FAIL %s (libseams: '%s', libseams_lang: '%s')\n", what,
            seams_last_error_message(), seams_lang_last_error());
    ++g_fails;
  }
}

/* C has no cast from the address of an object to a function. */
static int find(void *library, const char *name, void *function) {
  void *const address = dlsym(library, name);
  memcpy(function, &address, sizeof address);
  return address != NULL;
}

int main(int argc, char **argv) {
  if (argc != 4) {
    fprintf(stderr, "usage: %s DUMP FRAMES LANGUAGE_LIBRARY\n", argv[0]);
    return 2;
  }
  const char *const dump = argv[1];
  const int frames = atoi(argv[2]);

  size_t counted = 0;
  check(seams_path_nframes(dump, &counted) == SEAMS_OK && counted == (size_t)frames,
        "the C API counts the frames");
  check(seams_lang_path_nframes(dump) == frames, "the language interface counts the frames");

  check(seams_path_nframes(NULL, &counted) == SEAMS_ERR_NULL, "the C API refuses a null path");
  check(seams_last_error_message()[0] != '\0' && seams_lang_last_error()[0] == '\0',
        "the language interface has no part in a failure of the C API");
  check(seams_lang_path_nframes("missing.lammpstrj") == -1, "a missing file has no count");
  check(strstr(seams_lang_last_error(), "missing.lammpstrj") != NULL &&
            strstr(seams_last_error_message(), "missing.lammpstrj") == NULL,
        "the C API has no part in a failure of the language interface");

  void *const library = dlopen(argv[3], RTLD_NOW);
  if (library == NULL) {
    fprintf(stderr, "FAIL %s\n", dlerror());
    return 1;
  }
  const char *(*former_error)(void) = NULL;
  int (*former_count)(const char *) = NULL;
  if (!find(library, "seams_last_error", &former_error) ||
      !find(library, "seams_path_nframes", &former_count)) {
    fprintf(stderr, "FAIL libseams_lang has lost one of the former names\n");
    return 1;
  }
  check(strcmp(former_error(), seams_lang_last_error()) == 0, "the reason by its former name");
  check(former_count(dump) == frames, "the count by its former name");
  check(former_error()[0] == '\0' && seams_lang_last_error()[0] == '\0',
        "a success clears the reason under both names");
  dlclose(library);
  return g_fails == 0 ? 0 : 1;
}
