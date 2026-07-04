#!/usr/bin/env python3
"""Evaluate the current EzPC/SecFloat sinpi core as the control group.

This script parses the SecFloat coefficient tables from EzPC, decodes SCI's
packed floating-point constants, and evaluates the reduced-domain sinpi core on
delta in [0, 0.5]. It measures plaintext runtime and protocol-independent proxy
costs for the report table.
"""

from __future__ import annotations

import csv
import math
import re
import statistics
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
COEFFS_H = ROOT / "third_party/EzPC/SCI/src/FloatingPoint/fp-math-coeffs.h"
OUT_CSV = ROOT / "results/tables/secfloat_current_metrics.csv"
OUT_MD = ROOT / "results/tables/secfloat_current_metrics.md"

FP_INTMD_M_BITS = 27
FP_INTMD_E_BITS = 8
FP_INTMD_E_BIAS = (1 << (FP_INTMD_E_BITS - 1)) - 1

SAMPLE_COUNT = 100_001
RUNTIME_REPEATS = 15
REL_EPS = 1e-12


def _extract_vector(name: str, text: str) -> list[int]:
    match = re.search(
        rf"std::vector<uint64_t>\s+{re.escape(name)}\s*=\s*\{{(.*?)\}};",
        text,
        re.S,
    )
    if not match:
        raise ValueError(f"Could not find vector {name}")
    return [int(x, 16) for x in re.findall(r"0x[0-9a-fA-F]+", match.group(1))]


def _extract_matrix(name: str, text: str) -> list[list[int]]:
    match = re.search(
        rf"std::vector<std::vector<uint64_t>>\s+{re.escape(name)}\s*=\s*\{{(.*?)\}};",
        text,
        re.S,
    )
    if not match:
        raise ValueError(f"Could not find matrix {name}")
    rows = []
    for row in re.findall(r"\{([^{}]+)\}", match.group(1)):
        rows.append([int(x, 16) for x in re.findall(r"0x[0-9a-fA-F]+", row)])
    return rows


def decode_sci_fp(coeff: int) -> float:
    """Decode SCI's packed FPArray coefficient into a Python float."""
    m_mask = (1 << (FP_INTMD_M_BITS + 1)) - 1
    e_mask = (1 << (FP_INTMD_E_BITS + 2)) - 1

    mantissa = coeff & m_mask
    coeff >>= FP_INTMD_M_BITS + 1
    exponent = coeff & e_mask
    coeff >>= FP_INTMD_E_BITS + 2
    sign = coeff & 1
    coeff >>= 1
    is_zero = coeff & 1

    if is_zero:
        return 0.0
    value = (mantissa / (1 << FP_INTMD_M_BITS)) * (2.0 ** (exponent - FP_INTMD_E_BIAS))
    return -value if sign else value


def interval_from_knots(idx: int, knots: list[int], pieces: int) -> int:
    """Mirror FPOp::GetCoeffs interval selection for n-1 knots."""
    if len(knots) != pieces - 1:
        raise ValueError("This control script expects n-1 knots")
    for i, knot in enumerate(knots):
        if idx < knot:
            return i
    return pieces - 1


def fp_floor_log2(x: float) -> int:
    return math.floor(math.log2(x))


def mantissa_top_bits(x: float, bits: int) -> int:
    exponent = fp_floor_log2(x)
    normalized = x / (2.0 ** exponent)
    mantissa = int(normalized * (1 << FP_INTMD_M_BITS))
    return (mantissa >> (FP_INTMD_M_BITS - bits)) - (1 << bits)


class SecFloatSinpiCore:
    def __init__(self) -> None:
        text = COEFFS_H.read_text()
        self.knots1 = _extract_vector("sin_knots_bits_1", text)
        self.knots2 = _extract_vector("sin_knots_bits_2", text)
        self.coeffs1 = [[decode_sci_fp(c) for c in row] for row in _extract_matrix("sin_coeffs_1", text)]
        self.coeffs2 = [[decode_sci_fp(c) for c in row] for row in _extract_matrix("sin_coeffs_2", text)]
        if [len(row) for row in self.coeffs1] != [9, 9, 9]:
            raise ValueError("Unexpected sin_coeffs_1 shape")
        if [len(row) for row in self.coeffs2] != [34, 34, 34]:
            raise ValueError("Unexpected sin_coeffs_2 shape")

    def _theta(self, delta: float) -> tuple[float, float, float]:
        if delta == 0.0:
            return self.coeffs1[0][0], self.coeffs1[1][0], self.coeffs1[2][0]
        exponent = fp_floor_log2(delta)
        if delta < 2.0 ** -5:
            idx = (exponent + 14) & 0xF
            piece = interval_from_knots(idx, self.knots1, 9)
            return self.coeffs1[0][piece], self.coeffs1[1][piece], self.coeffs1[2][piece]

        if exponent == -1:
            idx = (1 << 7) - 1
        else:
            idx_hi = ((exponent + 5) & 0x7F) * 32
            idx_lo = mantissa_top_bits(delta, 5)
            idx = (idx_hi + idx_lo) & 0x7F
        piece = interval_from_knots(idx, self.knots2, 34)
        return self.coeffs2[0][piece], self.coeffs2[1][piece], self.coeffs2[2][piece]

    def __call__(self, delta: float) -> float:
        if delta == 0.0:
            return 0.0
        theta0, theta1, theta2 = self._theta(delta)
        delta_sq = delta * delta
        return ((theta2 * delta_sq + theta1) * delta_sq + theta0) * delta


def percentile(values: list[float], pct: float) -> float:
    if not values:
        return math.nan
    ordered = sorted(values)
    pos = (len(ordered) - 1) * pct
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return ordered[lo]
    return ordered[lo] * (hi - pos) + ordered[hi] * (pos - lo)


def format_float(value: float) -> str:
    return f"{value:.8e}"


def write_markdown(row: dict[str, str], fieldnames: list[str]) -> None:
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)
    with OUT_MD.open("w") as f:
        f.write("| " + " | ".join(fieldnames) + " |\n")
        f.write("| " + " | ".join(["---"] * len(fieldnames)) + " |\n")
        f.write("| " + " | ".join(row[name] for name in fieldnames) + " |\n")


def main() -> None:
    model = SecFloatSinpiCore()
    xs = [0.5 * i / (SAMPLE_COUNT - 1) for i in range(SAMPLE_COUNT)]
    refs = [math.sin(math.pi * x) for x in xs]

    runtimes = []
    approx = []
    for _ in range(RUNTIME_REPEATS):
        start = time.perf_counter()
        current = [model(x) for x in xs]
        runtimes.append(time.perf_counter() - start)
        approx = current

    abs_errors = [abs(a - r) for a, r in zip(approx, refs)]
    rel_errors = [err / max(abs(ref), REL_EPS) for err, ref in zip(abs_errors, refs)]

    segments = 9 + 34
    local_degree = 5
    coefficient_count = segments * 3
    selection_index_bits = math.ceil(math.log2(max(9, 34)))
    secure_proxy_cost = f"mul=3; add=2; coeffs={coefficient_count}; segments={segments}; index_bits={selection_index_bits}"

    row = {
        "method": "SecFloatCurrent",
        "degree": str(local_degree),
        "segments": str(segments),
        "coefficient_source": "EzPCHardcoded",
        "max_abs_error": format_float(max(abs_errors)),
        "runtime_seconds_mean": format_float(statistics.mean(runtimes)),
        "secure_proxy_cost": secure_proxy_cost,
        "mean_abs_error": format_float(statistics.mean(abs_errors)),
        "p95_abs_error": format_float(percentile(abs_errors, 0.95)),
        "p99_abs_error": format_float(percentile(abs_errors, 0.99)),
        "max_relative_error_with_eps": format_float(max(rel_errors)),
        "mean_relative_error_with_eps": format_float(statistics.mean(rel_errors)),
        "multiplication_count_proxy": "3",
        "addition_count_proxy": "2",
        "coefficient_table_size": str(coefficient_count),
        "selection_linear_proxy": str(segments),
        "selection_index_bits": str(selection_index_bits),
        "sample_count": str(SAMPLE_COUNT),
        "runtime_repeats": str(RUNTIME_REPEATS),
        "domain": "[0, 0.5]",
    }

    fieldnames = [
        "method",
        "degree",
        "segments",
        "coefficient_source",
        "max_abs_error",
        "runtime_seconds_mean",
        "secure_proxy_cost",
        "mean_abs_error",
        "p95_abs_error",
        "p99_abs_error",
        "max_relative_error_with_eps",
        "mean_relative_error_with_eps",
        "multiplication_count_proxy",
        "addition_count_proxy",
        "coefficient_table_size",
        "selection_linear_proxy",
        "selection_index_bits",
        "sample_count",
        "runtime_repeats",
        "domain",
    ]

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(row)
    write_markdown(row, fieldnames)

    print(f"Wrote {OUT_CSV}")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
