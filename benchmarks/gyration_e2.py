"""Serial timing of the flat-cluster gyration eigenvalue product.

One regular hexagon of radius 2.75 angstrom. Its ellipsoid volume is 0.
SEAMS_CV_GYRATION_E2 is the timed call, value and gradient together.
Imports and the rebuild sit outside the timed region. The process is
one thread. Airspeed Velocity records time_planar_hexagon. A direct run
prints six raw repeats.
"""

import ctypes
import os
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
KIND_E2 = 6
N_ATOMS = 6


def _kind():
    text = (ROOT / "include" / "seams.h").read_text(encoding="utf-8")
    found = re.search(r"SEAMS_CV_GYRATION_E2\s*=\s*(\d+)", text)
    if found is None:
        raise NotImplementedError("SEAMS_CV_GYRATION_E2 is not in include/seams.h")
    return int(found.group(1))


def _library():
    named = os.environ.get("SEAMS_LIB", "")
    candidates = []
    if named:
        candidates.append(Path(named))
    candidates.append(ROOT / "build" / "src" / "libseams.so")
    candidates.append(ROOT / "bbdir-release" / "src" / "libseams.so")
    for path in candidates:
        if path.is_file():
            return path
    raise NotImplementedError("libseams.so is not built")


def _hexagon():
    import math

    xyz = []
    for k in range(N_ATOMS):
        t = k * math.pi / 3.0
        xyz.extend((10.0 + 2.75 * math.cos(t), 10.0 + 2.75 * math.sin(t), 10.0))
    box = [0.0, 0.0, 0.0, 20.0, 20.0, 20.0, 0.0, 0.0, 0.0]
    return xyz, box


class _Call:
    def __init__(self, lib):
        self.lib = lib
        self.kind = _kind()
        xyz, box = _hexagon()
        self.xyz = (ctypes.c_double * len(xyz))(*xyz)
        self.box = (ctypes.c_double * len(box))(*box)
        self.grad = (ctypes.c_double * (3 * N_ATOMS))()
        self.value = ctypes.c_double()
        lib.seams_system_create.restype = ctypes.c_void_p
        lib.seams_system_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_system_set_atoms.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
            ctypes.c_void_p,
            ctypes.c_void_p,
        ]
        lib.seams_system_set_atoms.restype = ctypes.c_int
        lib.seams_cv_create.argtypes = [
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.c_double,
            ctypes.c_double,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_void_p),
        ]
        lib.seams_cv_create.restype = ctypes.c_int
        lib.seams_cv_destroy.argtypes = [ctypes.c_void_p]
        lib.seams_cv_rebuild.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_void_p,
            ctypes.c_size_t,
            ctypes.c_double,
        ]
        lib.seams_cv_rebuild.restype = ctypes.c_int
        lib.seams_cv_value.argtypes = [
            ctypes.c_void_p,
            ctypes.c_void_p,
            ctypes.c_int,
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
            ctypes.c_size_t,
        ]
        lib.seams_cv_value.restype = ctypes.c_int
        self.sys = lib.seams_system_create()
        if not self.sys:
            raise RuntimeError("seams_system_create failed")
        rc = lib.seams_system_set_atoms(
            self.sys, self.xyz, N_ATOMS, self.box, 9, None, None
        )
        if rc != 0:
            raise RuntimeError("seams_system_set_atoms returned %s" % rc)
        self.cv = ctypes.c_void_p()
        rc = lib.seams_cv_create(0.3, 2.6, 6, 12, 3.0, 3.5, 6, ctypes.byref(self.cv))
        if rc != 0:
            raise RuntimeError("seams_cv_create returned %s" % rc)
        rc = lib.seams_cv_rebuild(self.cv, self.sys, 0, None, 0, 0.3)
        if rc != 0:
            raise RuntimeError("seams_cv_rebuild returned %s" % rc)

    def evaluate(self):
        rc = self.lib.seams_cv_value(
            self.cv,
            self.sys,
            self.kind,
            -1,
            ctypes.byref(self.value),
            self.grad,
            3 * N_ATOMS,
        )
        if rc != 0:
            raise RuntimeError("seams_cv_value returned %s" % rc)
        return self.value.value

    def close(self):
        self.lib.seams_cv_destroy(self.cv)
        self.lib.seams_system_destroy(self.sys)


class GyrationE2:
    """Planar hexagon, eigenvalue-product value and gradient."""

    def setup(self):
        for name, value in (
            ("OMP_NUM_THREADS", "1"),
            ("OMP_DYNAMIC", "FALSE"),
            ("RAYON_NUM_THREADS", "1"),
        ):
            os.environ[name] = value
        self.call = _Call(ctypes.CDLL(str(_library())))

    def time_planar_hexagon(self):
        self.call.evaluate()

    def teardown(self):
        self.call.close()


def main():
    for name, value in (
        ("OMP_NUM_THREADS", "1"),
        ("OMP_DYNAMIC", "FALSE"),
        ("RAYON_NUM_THREADS", "1"),
    ):
        os.environ[name] = value
    call = _Call(ctypes.CDLL(str(_library())))
    try:
        if call.kind != KIND_E2:
            raise RuntimeError("SEAMS_CV_GYRATION_E2 is %s" % call.kind)
        value = call.evaluate()
        print("kind %s value %.16g atoms %s" % (call.kind, value, N_ATOMS))
        for i in range(6):
            t0 = time.perf_counter()
            call.evaluate()
            t1 = time.perf_counter()
            print("repeat %s seconds %.9f" % (i, t1 - t0))
    finally:
        call.close()


if __name__ == "__main__":
    try:
        main()
    except NotImplementedError as exc:
        print(exc, file=sys.stderr)
        sys.exit(1)
