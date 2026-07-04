#!/usr/bin/env python3
"""Run piecewise least-squares plaintext baselines for sinpi(x)."""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass

from run_sinpi_methods import (
    FIELDNAMES,
    Method,
    ROOT,
    SAMPLE_COUNT,
    evaluate_method,
)


OUT_CSV = ROOT / "results/tables/piecewise_least_squares_metrics.csv"
OUT_MD = ROOT / "results/tables/piecewise_least_squares_metrics.md"
DEGREE = 5
FIT_SAMPLES_PER_SEGMENT = 32


def solve_linear_system(matrix: list[list[float]], vector: list[float]) -> list[float]:
    """Solve Ax=b with Gaussian elimination and partial pivoting."""
    n = len(vector)
    a = [row[:] + [vector[i]] for i, row in enumerate(matrix)]

    for col in range(n):
        pivot = max(range(col, n), key=lambda row: abs(a[row][col]))
        if abs(a[pivot][col]) < 1e-18:
            raise ValueError("singular least-squares normal matrix")
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]

        scale = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= scale

        for row in range(n):
            if row == col:
                continue
            factor = a[row][col]
            if factor == 0.0:
                continue
            for j in range(col, n + 1):
                a[row][j] -= factor * a[col][j]

    return [a[i][n] for i in range(n)]


def local_x(segment: int, segments: int, u: float) -> float:
    left = 0.5 * segment / segments
    right = 0.5 * (segment + 1) / segments
    return 0.5 * (left + right) + 0.5 * (right - left) * u


def fit_segment(segment: int, segments: int, degree: int) -> tuple[float, ...]:
    powers = 2 * degree + 1
    sums = [0.0 for _ in range(powers + 1)]
    rhs = [0.0 for _ in range(degree + 1)]

    for i in range(FIT_SAMPLES_PER_SEGMENT):
        u = -1.0 + 2.0 * (i + 0.5) / FIT_SAMPLES_PER_SEGMENT
        y = math.sin(math.pi * local_x(segment, segments, u))
        u_powers = [1.0]
        for _ in range(powers):
            u_powers.append(u_powers[-1] * u)
        for k in range(powers + 1):
            sums[k] += u_powers[k]
        for k in range(degree + 1):
            rhs[k] += y * u_powers[k]

    normal = []
    for row in range(degree + 1):
        normal.append([sums[row + col] for col in range(degree + 1)])
    return tuple(solve_linear_system(normal, rhs))


@dataclass(frozen=True)
class PiecewiseLeastSquaresSinpiMethod:
    segments: int
    degree: int = DEGREE

    coefficient_source: str = "PiecewiseLeastSquares"

    def __post_init__(self) -> None:
        coeffs = tuple(fit_segment(i, self.segments, self.degree) for i in range(self.segments))
        object.__setattr__(self, "coefficients", coeffs)

    @property
    def name(self) -> str:
        return f"PiecewiseLeastSquaresDegree{self.degree}Segments{self.segments}"

    @property
    def multiplication_count_proxy(self) -> int:
        return self.degree

    @property
    def addition_count_proxy(self) -> int:
        return self.degree

    @property
    def coefficient_table_size(self) -> int:
        return self.segments * (self.degree + 1)

    @property
    def selection_linear_proxy(self) -> int:
        return self.segments

    @property
    def selection_index_bits(self) -> int:
        return math.ceil(math.log2(self.segments))

    def __call__(self, x: float) -> float:
        if x >= 0.5:
            segment = self.segments - 1
        else:
            segment = min(int(x * 2.0 * self.segments), self.segments - 1)
        left = 0.5 * segment / self.segments
        right = 0.5 * (segment + 1) / self.segments
        center = 0.5 * (left + right)
        half_width = 0.5 * (right - left)
        u = (x - center) / half_width

        result = 0.0
        for coeff in reversed(self.coefficients[segment]):
            result = result * u + coeff
        return result


def main() -> None:
    xs = [0.5 * i / (SAMPLE_COUNT - 1) for i in range(SAMPLE_COUNT)]
    refs = [math.sin(math.pi * x) for x in xs]
    methods: list[Method] = [
        PiecewiseLeastSquaresSinpiMethod(8),
        PiecewiseLeastSquaresSinpiMethod(16),
        PiecewiseLeastSquaresSinpiMethod(32),
        PiecewiseLeastSquaresSinpiMethod(43),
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
