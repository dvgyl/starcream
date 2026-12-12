"""Compile the exact integer kernels in the working directory."""

from pathlib import Path
import ctypes, os, subprocess, sys
import numpy as np
from functools import lru_cache


@lru_cache(None)
def core():
    root = Path(__file__).resolve().parent
    temp = root / "tmp"
    temp.mkdir(exist_ok=True)
    name = temp / ("integers-" + str(os.getpid()) + ".so")
    env = dict(os.environ, TMPDIR=str(temp), CLANG_MODULE_CACHE_PATH=str(temp / "modules"))
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "-fPIC", "-shared", str(root / "kernels.cpp"), "-o", str(name)],
        env=env,
        check=True,
    )
    lib = ctypes.CDLL(str(name))
    name.unlink()
    ptr = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
    ptr32 = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    I = ctypes.c_int
    lib.sky_quad.argtypes = [
        I,
        np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS"),
        ptr32,
        ptr,
        ptr,
    ]
    lib.thermo.argtypes = [I, ptr, ptr]
    lib.positive.argtypes = [I, ptr, I, ptr32, ptr32]
    lib.inverse.argtypes = [I, ptr32, ptr]
    lib.projected.argtypes = [I, ptr, ctypes.c_int64, ptr]
    return lib
