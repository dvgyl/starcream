"""Compute sharp pointwise energy envelopes for every conformal QCD bridge."""
from fractions import Fraction as F
from functools import lru_cache
import json

from starcream.qcd.eos import HIGH, MU_H
from inputs_eos import HERE, rows_to_points


@lru_cache(None)
def bridge(branch, density, scale):
    points, n = rows_to_points(branch, density, "full" if branch.startswith("K-") else "linear")
    p, energy = points[-1]
    if any(end_e - start_e < 3 * (end_p - start_p)
           for (start_p, start_e), (end_p, end_e) in zip(points, points[1:])):
        return None
    mu = (p + energy) / n
    high_n, high_p = HIGH[scale]
    start, end = mu**4 / 4, F(MU_H**4, 4)
    low_slope, high_slope = n / mu**3, high_n / MU_H**3
    rise = high_p - p
    if not low_slope * (end - start) <= rise <= high_slope * (end - start):
        return None
    return p, energy, F(high_p), start, end, low_slope, high_slope


def energy_at_pressure(data, pressure):
    """Return exact lower and upper energies. Above the endpoint only a lower bound is finite."""
    p, energy, high_p, start, end, low_slope, high_slope = data
    rise = high_p - p
    mean_slope = rise / (end - start)
    if pressure < p:
        raise ValueError("The requested pressure is below the low endpoint.")
    if pressure == p:
        return energy, 4 * start * mean_slope - p
    if pressure == high_p:
        return 4 * end * mean_slope - high_p, 4 * end * high_slope - high_p
    if pressure > high_p:
        return 4 * end * high_slope - high_p + 3 * (pressure - high_p), None
    spent = pressure - p
    left = high_p - pressure
    largest_z = min(start + spent / low_slope, end - left / high_slope)
    lower = 4 * largest_z * spent / (largest_z - start) - pressure
    upper = 4 * largest_z * left / (end - largest_z) - pressure
    if lower > upper:
        raise ArithmeticError("The two energy bounds are reversed.")
    return lower, upper


def build():
    cells = []
    for branch in ("soft", "intermediate", "stiff", "K-low", "K-mid", "K-high"):
        for label in range(11, 21):
            density = F(label, 10)
            for scale in (1, 2, 4):
                data = bridge(branch, density, scale)
                samples = []
                if data:
                    p, energy, high_p, start, end, a, b = data
                    average = (high_p - p) / (end - start)
                    for pressure in (p, *[F(v) for v in (30, 100, 270, 800) if v > p], high_p):
                        low, high = energy_at_pressure(data, pressure)
                        # A constant interior slope matches both endpoints with boundary jumps.
                        comparison = 4 * (start + (pressure - p) / average) * average - pressure
                        if not low <= comparison <= high or low < energy + 3 * (pressure - p):
                            raise ArithmeticError("A conformal envelope check failed.")
                        samples.append({"pressure": str(pressure), "energy_range": [str(low), str(high)]})
                cells.append({"branch": branch, "nt_over_nsat": str(density), "X": scale,
                              "thermodynamically_feasible": data is not None, "exact_samples": samples})
    return {
        "scope": "Pointwise extrema over all conformal continuations of each fixed outer curve. Conditions allow one-sided endpoint jumps.",
        "units": "MeV/fm^3 for pressure and energy density",
        "inputs": "Printed Hebeler knots and full Koehn knots. Density is normalized at each matching label.",
        "cells": cells,
    }


if __name__ == "__main__":
    (HERE / "pointwise_envelopes.json").write_text(json.dumps(build(), separators=(",", ":")) + "\n")
