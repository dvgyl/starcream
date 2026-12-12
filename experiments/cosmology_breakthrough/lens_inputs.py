"""Build small response matrices from published ACT and Planck data."""
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np
from astropy.io import fits

ROOT = Path(__file__).resolve().parent
ACT = "https://raw.githubusercontent.com/Lbalkenhol/candl_data/c4eb8fbc5b0eb259ba487494b3cff918eac5c47a/candl_data/ACT_DR6_Lens_v1/"
PR4 = "https://raw.githubusercontent.com/carronj/planck_PR4_lensing/e08f1dc256f0c442662a708eb22e2cb488408fee/planckpr4lensing/data_pr4/pp_consext8_npipe_smicaed_TiPi_jTP_pre30T_kfilt_rdn0cov_PS1_"
JOINT = "https://raw.githubusercontent.com/qujia7/spt_act_likelihood/cfd88b8ebe24e969d407637fd2ac20a31220ac29/act_dr6_spt_lenslike/data/v1.2/"
manifest = []


def fetch(url):
    # curl uses the system trust store. Set a byte limit before each transfer.
    raw = subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-filesize",
                                   "15000000", "--max-time", "90", url])
    manifest.append(dict(url=url, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
    return io.BytesIO(raw)


def table(url):
    return np.loadtxt(fetch(url))


def main():
    # Column order in the compact tensor is TT, TE, EE, BB, convergence.
    resp = np.zeros((19, 5, 3002))
    w = table(ACT+"windows/kk_window_functions.txt")
    ell = np.arange(2, 2+len(w))
    if np.any((w[:, 0] != ell) & np.any(w[:, 1:] != 0, axis=1)):
        raise ValueError("Unexpected band window indexing")
    resp[:10, 4, ell] = w[:, 1:].T
    for i in range(10):
        t = table(ACT+f"lens_delta_windows_phicmb/window_{i}.txt")
        idx = t[:, 0].astype(int)
        resp[i][:, idx] += t[:, 1:].T
    f = table(ACT+"fAL.txt")
    kk = table(ACT+"fiducial_Cl_kk.txt")
    dl_factor = ell*(ell+1)/(2*np.pi)
    left = w[:, 1:].T * (-2*kk/f)
    for j, name in enumerate(("TT", "TE", "EE", "BB")):
        with fits.open(fetch(ACT+f"dAL_dC_{name}.fits")) as hdus:
            kernel = next(h.data for h in hdus if h.data is not None and h.data.ndim == 2)
            if kernel.shape != (len(ell),len(ell)):
                raise ValueError(f"Unexpected normalization matrix size {kernel.shape}")
            resp[:10, j, ell] += (left @ kernel)/dl_factor
    offset_act = table(ACT+"fiducial_correction.txt")+table(ACT+"norm_corr_fiducial_correction.txt")
    # The native Planck spectra use [L(L+1)]^2 C_phi_phi/(2 pi).
    # The ACT joint covariance uses C_kappa_kappa. Thus D_phi = 2 C_kk/pi.
    for i in range(9):
        p = table(PR4+f"window/window{i+1}.dat")
        resp[10+i, 4, p[:, 0].astype(int)] += p[:, 1]
        p = table(PR4+f"lens_delta_window/window{i+1}.dat")
        idx = p[:, 0].astype(int)
        for col, j in enumerate((0, 2, 1, 4)):
            resp[10+i, j, idx] += p[:, col+1]*(1 if j == 4 else np.pi/2)
    offset_pr4 = table(PR4+"lensing_fiducial_correction.dat")[:, 1]*np.pi/2
    data_act = table(JOINT+"clkk_bandpowers_act.txt")[2:-6]
    data_pr4 = table(JOINT+"clkk_bandpowers_planck.txt")
    if not np.allclose(data_act, table(ACT+"ACT_DR6_kk_bdp.txt"), atol=0, rtol=1e-12):
        raise ValueError("ACT data differ")
    if not np.allclose(data_pr4, table(PR4+"bandpowers.dat")[:, 4]*np.pi/2, atol=0, rtol=2e-5):
        raise ValueError("Planck data differ")
    all_cov = table(JOINT+"covmat_actplanck.txt")
    select = np.r_[2:12,18:27]
    cov = all_cov[np.ix_(select, select)]
    if not np.allclose(cov[:10,:10],table(ACT+"ACT_DR6_kk_cov_lens_and_CMB.txt"),atol=0,rtol=1e-6):
        raise ValueError("ACT covariance differs")
    np.savez_compressed(ROOT/"lens_response.npz", response=resp, offset=np.r_[offset_act, offset_pr4],
                        data=np.r_[data_act,data_pr4], cov=cov, hartlap=(400-19-2)/399)
    (ROOT/"lens_sources.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print("Lensing release bytes read", sum(m["bytes"] for m in manifest))


if __name__ == "__main__":
    main()
