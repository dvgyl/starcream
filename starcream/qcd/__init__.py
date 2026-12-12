"""Dense-QCD neutron-star equation-of-state physical admitters and validated TOV interval engine."""

from .admit import admit_qcd_fast, admit_qcd_stellar_tov

__all__ = [
    "admit_qcd_fast",
    "admit_qcd_stellar_tov",
]
