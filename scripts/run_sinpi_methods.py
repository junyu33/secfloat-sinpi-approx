#!/usr/bin/env python3
"""Run plaintext sinpi approximation methods for the course report.

This is the main experiment entry point. It keeps `SecFloatCurrent` as the
control group and adds ordinary plaintext comparison methods under the same
domain, reference function, metric schema, and proxy-cost convention.
"""

from __future__ import annotations

import csv
import math
import statistics
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

from run_secfloat_control import SecFloatSinpiCore, format_float, percentile


ROOT = Path(__file__).resolve().parents[1]
OUT_CSV = ROOT / "results/tables/sinpi_method_metrics.csv"
OUT_MD = ROOT / "results/tables/sinpi_method_metrics.md"

SAMPLE_COUNT = 100_001
RUNTIME_REPEATS = 15
REL_EPS = 1e-12
DOMAIN = "[0, 0.5]"


class Method(Protocol):
    name: str
    degree: int
    segments: int
    coefficient_source: str
    multiplication_count_proxy: int
    addition_count_proxy: int
    coefficient_table_size: int
    selection_linear_proxy: int
    selection_index_bits: int

    def __call__(self, x: float) -> float:
        ...


@dataclass(frozen=True)
class SecFloatCurrentMethod:
    core: SecFloatSinpiCore

    name: str = "SecFloatCurrent"
    degree: int = 5
    segments: int = 43
    coefficient_source: str = "EzPCHardcoded"
    multiplication_count_proxy: int = 3
    addition_count_proxy: int = 2
    coefficient_table_size: int = 129
    selection_linear_proxy: int = 43
    selection_index_bits: int = 6

    def __call__(self, x: float) -> float:
        return self.core(x)


@dataclass(frozen=True)
class TaylorSinpiMethod:
    degree: int

    coefficient_source: str = "Taylor"
    segments: int = 1
    selection_linear_proxy: int = 1
    selection_index_bits: int = 0

    @property
    def name(self) -> str:
        return f"TaylorDegree{self.degree}"

    @property
    def nonzero_terms(self) -> int:
        return (self.degree + 1) // 2

    @property
    def multiplication_count_proxy(self) -> int:
        return self.nonzero_terms

    @property
    def addition_count_proxy(self) -> int:
        return self.nonzero_terms - 1

    @property
    def coefficient_table_size(self) -> int:
        return self.nonzero_terms

    def __call__(self, x: float) -> float:
        z = math.pi * x
        total = 0.0
        sign = 1.0
        for power in range(1, self.degree + 1, 2):
            total += sign * (z**power) / math.factorial(power)
            sign *= -1.0
        return total


FIELDNAMES = [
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


def secure_proxy_cost(method: Method) -> str:
    return (
        f"mul={method.multiplication_count_proxy}; "
        f"add={method.addition_count_proxy}; "
        f"coeffs={method.coefficient_table_size}; "
        f"segments={method.segments}; "
        f"index_bits={method.selection_index_bits}"
    )


def evaluate_method(method: Method, xs: list[float], refs: list[float]) -> dict[str, str]:
    runtimes = []
    approx = []
    for _ in range(RUNTIME_REPEATS):
        start = time.perf_counter()
        current = [method(x) for x in xs]
        runtimes.append(time.perf_counter() - start)
        approx = current

    abs_errors = [abs(a - r) for a, r in zip(approx, refs)]
    rel_errors = [err / max(abs(ref), REL_EPS) for err, ref in zip(abs_errors, refs)]

    return {
        "method": method.name,
        "degree": str(method.degree),
        "segments": str(method.segments),
        "coefficient_source": method.coefficient_source,
        "max_abs_error": format_float(max(abs_errors)),
        "runtime_seconds_mean": format_float(statistics.mean(runtimes)),
        "secure_proxy_cost": secure_proxy_cost(method),
        "mean_abs_error": format_float(statistics.mean(abs_errors)),
        "p95_abs_error": format_float(percentile(abs_errors, 0.95)),
        "p99_abs_error": format_float(percentile(abs_errors, 0.99)),
        "max_relative_error_with_eps": format_float(max(rel_errors)),
        "mean_relative_error_with_eps": format_float(statistics.mean(rel_errors)),
        "multiplication_count_proxy": str(method.multiplication_count_proxy),
        "addition_count_proxy": str(method.addition_count_proxy),
        "coefficient_table_size": str(method.coefficient_table_size),
        "selection_linear_proxy": str(method.selection_linear_proxy),
        "selection_index_bits": str(method.selection_index_bits),
        "sample_count": str(SAMPLE_COUNT),
        "runtime_repeats": str(RUNTIME_REPEATS),
        "domain": DOMAIN,
    }


def write_outputs(rows: list[dict[str, str]]) -> None:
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


def main() -> None:
    xs = [0.5 * i / (SAMPLE_COUNT - 1) for i in range(SAMPLE_COUNT)]
    refs = [math.sin(math.pi * x) for x in xs]
    methods: list[Method] = [
        SecFloatCurrentMethod(SecFloatSinpiCore()),
        TaylorSinpiMethod(3),
        TaylorSinpiMethod(5),
        TaylorSinpiMethod(7),
        TaylorSinpiMethod(9),
    ]

    rows = [evaluate_method(method, xs, refs) for method in methods]
    write_outputs(rows)

    print(f"Wrote {OUT_CSV}")
    print(f"Wrote {OUT_MD}")


if __name__ == "__main__":
    main()
