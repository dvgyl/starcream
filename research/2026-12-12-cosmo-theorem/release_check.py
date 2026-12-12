"""Match the supplied arrays to the Plik-lite and ACT DR6 v1.2 releases."""

from pathlib import Path
import hashlib, sys, tarfile, shutil, tempfile
import numpy as np
from scipy.io import FortranFile
from sky import files

P = Path("provenance/plite")
L = Path("provenance/act")


def plik():
    p = files()[0]
    for suffix, bins, start, key in [("", 215, 30, "win"), ("_low_ell", 2, 2, "low_win")]:
        lo, hi, w = [np.loadtxt(P / (k + suffix + ".dat")) for k in ["blmin", "blmax", "bweight"]]
        win = np.zeros((bins, 2509))
        for i in range(bins):
            u = np.arange(int(lo[i]), int(hi[i]) + 1)
            win[i, u + start] = w[u] * (2 * np.pi / ((u + start) * (u + start + 1)))
        assert np.array_equal(p[key], win)
    v = np.loadtxt(P / "CTT_bin_low_ell_2018.dat")
    assert np.array_equal(v[:, 1], p["low_data"]) and np.array_equal(v[:, 2], p["low_err"])
    assert np.array_equal(p["data"], np.loadtxt(P / "cl_cmb_plik_v22.dat")[:, 1])
    with FortranFile(P / "c_matrix_plik_v22.dat", "r") as f:
        c = f.read_reals(float).reshape(613, 613)
    C = np.tril(c) + np.tril(c, -1).T
    error = np.max(abs(C - p["chol"] @ p["chol"].T))
    assert error < 2.0e-15
    print(
        "Plik-lite data, low-T errors and windows match. Maximum covariance difference",
        error,
        flush=True,
    )


def act():
    q = files()[1]
    y = np.loadtxt(L / "clkk_bandpowers_act.txt")
    planck = np.loadtxt(L / "clkk_bandpowers_planck.txt")
    W = np.loadtxt(L / "covmat_actplanck.txt")
    idx = np.r_[np.arange(len(y))[2:-6], len(y) + np.arange(9)]
    assert len(idx) == 19 and np.array_equal(q["data"], np.r_[y[2:-6], planck])
    assert np.array_equal(q["cov"], W[np.ix_(idx, idx)])
    assert q["hartlap"] == (400 - 19 - 2) / (400 - 1)
    print("The 19 lensing data values, their covariance and the Hartlap factor match.", flush=True)


def rebuild(base):
    # Standardize the public release to the same 3000 multipoles as the supplied operator.
    N = 3000

    def read(f):
        return np.loadtxt(base / "like_corrs" / f)

    def padded(ell, x):
        i = int(ell[0])
        assert 0 <= i <= 2 and np.all(np.diff(ell) == 1)
        v = np.zeros(N)
        v[i:] = x[: N - i]
        return v

    t = read("cosmo2017_10K_acc3_lensedCls.dat")
    ell = t[:, 0]
    f = [padded(ell, t[:, i] * 2 * np.pi / ell / (ell + 1)) for i in [1, 4, 2, 3]]
    ph = read("cosmo2017_10K_acc3_lenspotentialCls.dat")
    f.append(padded(ph[:, 0], ph[:, 5] * np.pi / 2))
    F = np.array(f)
    conv = 2 * np.pi / np.maximum(np.arange(N) * (np.arange(N) + 1), 1.0)
    conv[:2] = 0.0
    pred = []
    bias = []

    def norm_file(tag):
        name = (
            ("PLANCK_" if tag else "")
            + "n0mv_fiducial_lmin600_lmax3000_Lmin0_Lmax"
            + ("3000" if tag else "4000")
            + ".txt"
        )
        return read(name).T

    j0 = int(norm_file(True)[0, 0])
    for tag in (False, True):
        which = "planck" if tag else "act"
        W = np.loadtxt(base / ("binning_matrix_" + which + ".txt"))[:, :N]
        if not tag:
            W = W[2:-6]
        ref = norm_file(tag)
        norm = padded(ref[:, 0], ref[:, 1])
        assert np.min(norm[2:]) > 0.0
        weight = W.copy()
        weight[:, :2] = 0
        weight[:, 2:] *= -2 * F[4, 2:] / norm[2:]
        name = (
            ("P18_" if tag else "")
            + "norm_correction_matrix_Lmin0_Lmax"
            + ("3000" if tag else "4000")
            + ".npy"
        )
        K = np.load(base / "like_corrs" / name, mmap_mode="r")
        op = np.zeros((len(W), 5, N))
        for i, key in enumerate(["TT", "TE", "EE", "BB", "KK"]):
            name = (
                "N1_planck_der_" + key + "_lmin100_lmax2048.txt"
                if tag
                else "N1der_" + key + "_lmin600_lmax3000_full.txt"
            )
            matrix = np.loadtxt(base / "like_corrs" / name, max_rows=N - j0)
            op[:, i, j0:] = W[:, j0:] @ matrix[: N - j0, : N - j0]
            del matrix
            if key != "KK":
                op[:, i] += weight @ K[[0, 3, 1, 2][i], :N, :N]
        bias.append(np.einsum("ijk,jk->i", op, F))
        op[:, 4] += W
        op[:, :4] *= conv
        pred.append(op)
    R = np.concatenate(pred, axis=0)
    offset = np.concatenate(bias)
    with np.load(L / "rebuilt.npz") as d:
        assert np.allclose(offset, d["offset"], rtol=2.0e-11, atol=1.0e-21)
        for i in range(5):
            assert np.max(abs(R[:, i] - d["response"][:, i])) < np.max(abs(R[:, i])) * 1.0e-11
    print("The ACT release reconstruction matches the archived comparison arrays.", flush=True)


def npipe():
    r = Path("provenance/pr4")
    q = files()[1]
    p = np.zeros((9, 5, 3002))
    for i in range(9):
        j, s = np.loadtxt(r / f"pr4_window_window{i + 1}.dat").T
        m = np.loadtxt(r / f"pr4_lens_delta_window_window{i + 1}.dat")
        assert m.shape == (2501, 5) and (m[:, 0] == np.arange(2501)).all()
        p[i, 4, j.astype(int)] = s
        p[i, 4, m[:, 0].astype(int)] += m[:, 4]
        for u, v in [(0, 1), (1, 3), (2, 2)]:
            p[i, u, m[:, 0].astype(int)] = m[:, v] * np.pi / 2
    o = np.loadtxt(r / "pr4_lensing_fiducial_correction.dat")[:, 1] * np.pi / 2
    assert np.array_equal(p, q["response"][10:]) and np.array_equal(o, q["offset"][10:])
    assert np.array_equal(np.loadtxt(r / "pr4_bandpowers.dat")[:, 4] * np.pi / 2, q["data"][10:])
    print("The nine PR4 NPIPE responses, offsets and band powers match.", flush=True)


def sensitivity():
    from sky_exact import matrix, binary, vec, sparse, apply, form, A, amx, amin, up, down
    from sky import load

    q = files()[1]
    with np.load(L / "rebuilt.npz") as d:
        R = np.pad(d["response"], [(0, 0), (0, 0), (0, 2)])
        off = d["offset"]
    assert R.shape == q["response"].shape == (19, 5, 3002)
    K = matrix(q["cov"]).inv() * binary(q["hartlap"])
    error = np.max(abs(R[:10] - q["response"][:10]), axis=(0, 2))
    assert error.max() < 5.0e-17
    assert np.max(abs(off[:10] - q["offset"][:10])) < 1.0e-20
    print("Maximum ACT coefficient differences", error, flush=True)

    def operator(mat):
        return sparse(mat.reshape(19, -1))

    combined = operator(q["response"])
    actonly = operator(R)
    d = []
    fileset = sorted(Path("sky").glob("lite-*.npz"))
    assert len(fileset) == 21
    for case in fileset:
        r = load(case)
        v = vec(r["spectrum"][:4].ravel()) + [x * A.pi() / 2 for x in vec(r["spectrum"][4])]
        u = [
            a - binary(b) - binary(c)
            for a, b, c in zip(apply(combined, v), q["offset"], q["data"], strict=True)
        ]
        w = [
            a - binary(b) - binary(c) for a, b, c in zip(apply(actonly, v), off, q["data"], strict=True)
        ]
        a = form(u, K)
        b = form(w[:10] + u[10:], K)
        c = form(w, K)
        d.append((b - a, c - a))
    for j, label in enumerate(
        ["ACT reconstruction with PR4 windows", "ACT v1.2 including its own Planck approximation"]
    ):
        diff = [row[j] for row in d]
        lo = down(amin(*diff), 10)
        hi = up(amx(*diff), 10)
        print(label, "lens score change in units of 1e-10", lo, hi, flush=True)
        if j == 0:
            assert 0 < lo <= hi < 120000
        else:
            assert -4800000000 < lo <= hi < -3850000000


def verified():
    plik()
    act()
    npipe()
    sensitivity()


def check_archive(source):
    with Path(source).open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    print("ACT archive SHA-256", digest, flush=True)
    assert digest == Path("provenance/act/archive.sha256").read_text().strip()
    with tempfile.TemporaryDirectory(dir="tmp") as scratch:
        base = Path(scratch)
        with tarfile.open(source, "r|gz") as stream:
            for member in stream:
                if not member.isfile():
                    continue
                parts = Path(member.name).parts
                assert parts[0] == "v1.2" and ".." not in parts and 2 <= len(parts) <= 4
                if parts[1] != "like_corrs" and not parts[-1].startswith("binning_matrix"):
                    continue
                dest = base.joinpath(*parts[1:])
                dest.parent.mkdir(parents=True, exist_ok=True)
                with dest.open("xb") as f:
                    shutil.copyfileobj(stream.extractfile(member), f)
        rebuild(base)


if __name__ == "__main__":
    verified()
    if len(sys.argv) > 1:
        check_archive(sys.argv[1])
