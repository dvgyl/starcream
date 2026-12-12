"""Cosmology exact-rational physical admitters for DESI DR2 and canonical quintessence."""

from .admit import (
    admit_desi_dr2_high_h_arb,
    admit_desi_dr2_canonical_joint,
)
from .cmb_admit import (
    admit_planck_plik_contrast,
    admit_camb_affine_neutrino_response,
)

__all__ = [
    "admit_desi_dr2_high_h_arb",
    "admit_desi_dr2_canonical_joint",
    "admit_planck_plik_contrast",
    "admit_camb_affine_neutrino_response",
]
