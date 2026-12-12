"""Generate or verify a CPL interval subdivision."""

import ctypes, os, subprocess, sys, time
from functools import lru_cache
from pathlib import Path
import numpy as np
from model import wb

SCALE = 2**40


@lru_cache(None)
def build():
    root = Path(__file__).resolve().parent
    tmp = root / "tmp"
    tmp.mkdir(exist_ok=True)
    name = tmp / ("cover-" + str(os.getpid()) + ".so")
    env = dict(os.environ, TMPDIR=str(tmp), CLANG_MODULE_CACHE_PATH=str(tmp / "modules"))
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-fPIC",
            "-shared",
            "-ftrapv",
            str(root / "cpl_cover.cpp"),
            "-o",
            str(name),
        ],
        env=env,
        check=True,
    )
    L = ctypes.CDLL(str(name))
    name.unlink()

    def ptr(k):
        return np.ctypeslib.ndpointer(dtype=k, flags="C_CONTIGUOUS")

    p = ptr(np.int64)
    i = ctypes.c_int
    q = ctypes.c_int64
    L.cover.argtypes = [i, p, p, p, p, p, ptr(np.float64), q, q, ptr(np.int32), i, p, i]
    return L


def cover(mats, target, path=None, limit=2000000):
    assert [x.shape for x in mats] == [(1453, 8), (17,), (1537, 7), (8, 5), (196,)]
    replay = path is not None
    if not replay:
        path = np.empty(limit * 8 + 128, dtype=np.int32)
    assert path.ndim == 1 and len(path) < 2**31 and -32 * SCALE < target < 32 * SCALE
    stats = np.zeros(10, dtype=np.int64)
    ret = build().cover(
        len(mats[0]), *mats, np.ascontiguousarray(wb), target, limit, path, len(path), stats, int(replay)
    )
    if ret != 1:
        raise ArithmeticError((ret, stats.tolist(), stats[5:9] / SCALE))
    return path[: stats[9]], stats.tolist()


if __name__ == "__main__":
    build()
    for cat in sys.argv[2:] or ["BAO", "Union", "Pantheon", "Dovekie"]:
        f = np.load("tmp/" + cat + ".npz")
        mats = [f[k] for k in f.files]
        target = int(mats.pop()[0] - round(float(sys.argv[1]) * SCALE / 108))
        t = time.time()
        try:
            path, stats = cover(mats, target, limit=1000000)
            print(cat, target, stats, "time", time.time() - t, flush=True)
            np.save("tmp/" + cat + "-tree.npy", path)
        except Exception as e:
            print(cat, target, str(e), "time", time.time() - t, flush=True)
