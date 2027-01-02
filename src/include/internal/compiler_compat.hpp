// Copyright (c) d-SEAMS developers
#pragma once

// GNU target attributes and the inline xgetbv stay on GCC and Clang,
// including clang-cl. MSVC has no target attribute; those kernels take
// the scalar twin, which uses the same operation order.

#if defined(__GNUC__) || defined(__clang__)
#define SEAMS_TARGET(spec) __attribute__((target(spec)))
// Clang rejects the GCC optimize attribute. The kernels keep their
// default optimisation there; GCC still requests the named pass.
#if defined(__clang__)
#define SEAMS_OPTIMIZE(spec)
#else
#define SEAMS_OPTIMIZE(spec) __attribute__((optimize(spec)))
#endif
#define SEAMS_WEAK __attribute__((weak))
#define SEAMS_NOINLINE __attribute__((noinline))
// Coverage builds pass -fno-inline. always_inline would still copy the
// body, and gcov can then mark a line hit with no evaluated branch.
#if defined(SEAMS_COVERAGE_BUILD)
#define SEAMS_ALWAYS_INLINE inline
#define SEAMS_INLINE_ATTR
#else
#define SEAMS_ALWAYS_INLINE __attribute__((always_inline)) inline
#define SEAMS_INLINE_ATTR __attribute__((always_inline))
#endif
#define SEAMS_COLD __attribute__((cold))
// Reads memory and returns a value, nothing else. A caller can keep its own
// loads in registers across the call.
#define SEAMS_PURE __attribute__((pure))
#define SEAMS_EXPORT_USED __attribute__((visibility("default"), used))
#define SEAMS_GNU_TARGET 1
#else
#define SEAMS_TARGET(spec)
#define SEAMS_OPTIMIZE(spec)
#define SEAMS_WEAK
#define SEAMS_NOINLINE
#define SEAMS_ALWAYS_INLINE __forceinline
#define SEAMS_INLINE_ATTR
#define SEAMS_COLD
#define SEAMS_PURE
#define SEAMS_EXPORT_USED
#endif

// Exception types that cross from libyodaLib into libseams. libc++ matches
// a handler by the address of typeinfo, and libseams is built with hidden
// visibility, so the key function is one default-visibility symbol in
// libyodaLib. On Windows, SEAMS_EH_EXPORT dllexports the class from
// libyodaLib and every other translation unit dllimports it.
// SEAMS_EH_STATIC keeps the class in this module, with neither
// dllimport nor dllexport. MSVC matches
// the decorated type name, so those addresses are not one value.
#if defined(_WIN32)
#if defined(SEAMS_EH_EXPORT)
#define SEAMS_EH_API __declspec(dllexport)
#elif defined(SEAMS_EH_STATIC)
#define SEAMS_EH_API
#else
#define SEAMS_EH_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define SEAMS_EH_API __attribute__((visibility("default")))
#else
#define SEAMS_EH_API
#endif

#if defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)
#define SEAMS_HOST_X86 1
#endif
