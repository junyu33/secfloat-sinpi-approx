#!/usr/bin/env python3
"""Run Chebyshev plaintext baselines for sinpi(x) on [0, 0.5]."""

from __future__ import annotations

import math
import csv
from dataclasses import dataclass

from run_sinpi_methods import (
    FIELDNAMES,
    Method,
    ROOT,
    SAMPLE_COUNT,
    evaluate_method,
)


OUT_CSV = ROOT / "results/tables/chebyshev_metrics.csv"
OUT_MD = ROOT / "results/tables/chebyshev_metrics.md"


def chebyshev_lobatto_coefficients(degree: int) -> tuple[float, ...]:
    """Interpolate sin(pi*x) in Chebyshev basis without external packages."""
    if degree < 1:
        raise ValueError("degree must be positive")

    values = []
    for j in range(degree + 1):
        t_j = math.cos(math.pi * j / degree)
        x_j = (t_j + 1.0) / 4.0
        values.append(math.sin(math.pi * x_j))

    coeffs = []
    for k in range(degree + 1):
        total = 0.0
        for j, value in enumerate(values):
            weight = 0.5 if j == 0 or j == degree else 1.0
            total += weight * value * math.cos(math.pi * k * j / degree)
        coeff = (2.0 / degree) * total
        if k == 0 or k == degree:
            coeff *= 0.5
        coeffs.append(coeff)
    return tuple(coeffs)


@dataclass(frozen=True)
class ChebyshevSinpiMethod:
    degree: int

    coefficient_source: str = "Chebyshev"
    segments: int = 1
    selection_linear_proxy: int = 1
    selection_index_bits: int = 0

    def __post_init__(self) -> None:
        object.__setattr__(self, "coefficients", chebyshev_lobatto_coefficients(self.degree))

    @property
    def name(self) -> str:
        return f"ChebyshevDegree{self.degree}"

    @property
    def multiplication_count_proxy(self) -> int:
        return self.degree

    @property
    def addition_count_proxy(self) -> int:
        return self.degree

    @property
    def coefficient_table_size(self) -> int:
        return self.degree + 1

    def __call__(self, x: float) -> float:
        t = 4.0 * x - 1.0
        b_next = 0.0
        b_next_next = 0.0
        for coeff in reversed(self.coefficients[1:]):
            b_current = 2.0 * t * b_next - b_next_next + coeff
            b_next_next = b_next
            b_next = b_current
        return t * b_next - b_next_next + self.coefficients[0]


def main() -> None:
    xs = [0.5 * i / (SAMPLE_COUNT - 1) for i in range(SAMPLE_COUNT)]
    refs = [math.sin(math.pi * x) for x in xs]
    methods: list[Method] = [
        ChebyshevSinpiMethod(3),
        ChebyshevSinpiMethod(5),
        ChebyshevSinpiMethod(7),
        ChebyshevSinpiMethod(9),
    ]

    rows = [evaluate_method(method, xs, refs) for method in methods]
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)

    with OUT_MD.open("w") as f:
        f.write("| " + " | ".join(FIELDNAMES) + " |\n")
        f.write("| " + " | ".join(["---"] * len(FIELDNAMES)) + " |\n")
        for row in rows:
            f.write("| " + " | ".join(row[name] for name in FIELDNAMES) + " |\n")

    print(f"Wrote {OUT_CSV}")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
