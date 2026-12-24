r"""A-priori time budgets (seconds) for scope K: the per-class K3 Type II checks of issue #83.

Scope: tests/test_oracle_k3_type_ii_classes.py.

Runner: GitHub ubuntu-latest, 4 vCPU, 16 GB. Every budget is the derived maximum work of the node. The
operation counts are derived in references/complexity/boundary-components.md, section "K3 Type II
per-class checks (#83)"; each basis string names that section. The unit costs are the measured primitives
of ci/test_budget_models/unit_costs.json. An invariant of the input (the number of decoded integers of the
record, the largest coordinate of a plane) is read from tests/specimens/k3_type_ii_planes.json, which
needs no execution of the node. No budget uses a measured duration.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MODULE = "tests/test_oracle_k3_type_ii_classes.py"
SECTION = "boundary-components.md#k3-type-ii-per-class-checks-83"

_UNITS = json.loads((Path(__file__).resolve().parent / "unit_costs.json").read_text())["seconds_per_call"]
DOT = _UNITS["zz_dot_12"]  # one compiled integer dot product of length <= 12
RANK = _UNITS["qq_rank_18"]  # largest measured exact rank; bounds the 2 x 21 elimination

RANK_OF_LAMBDA = 21
MINORS = math.comb(RANK_OF_LAMBDA, 2)  # 210 minors of order 2 of a 2 x 21 matrix
PHI = (1 + math.sqrt(5)) / 2


def euclid_division_steps(bound: int) -> int:
    """Knuth, TAOCP vol. 2, 4.5.3, Corollary L: at most ceil(log_phi(sqrt(5) N)) - 2 steps for 0 <= u, v < N."""
    return max(1, math.ceil(math.log(math.sqrt(5) * bound, PHI)) - 2)


def plane_node_seconds(decoded: int, largest_coordinate: int) -> tuple[float, int]:
    steps = euclid_division_steps(2 * largest_coordinate**2 + 1)
    decode = decoded * DOT
    gram_comparison = RANK_OF_LAMBDA * 2 * DOT
    pairings = 3 * (RANK_OF_LAMBDA + 1) * 2 * DOT
    minors = MINORS * DOT
    minors_gcd = (MINORS - 1) * steps * DOT
    return decode + gram_comparison + pairings + RANK + minors + minors_gcd, steps


def estimates() -> dict[str, tuple[float, str]]:
    record = json.loads((ROOT / "tests/specimens/k3_type_ii_planes.json").read_text())["degrees"]
    decoded = sum(
        sum(len(row) for row in entry["gram"]) + sum(len(row) for plane in entry["planes"] for row in plane)
        for entry in record.values()
    )
    out = {}
    for degree in sorted(record, key=int):
        for index, plane in enumerate(record[degree]["planes"]):
            largest = max(abs(entry) for row in plane for entry in row)
            seconds, steps = plane_node_seconds(decoded, largest)
            node = f"{MODULE}::test_recorded_plane_is_primitive_isotropic[degree_{degree}-class_{index}]"
            reason = (
                f"{SECTION} plane node: {decoded} decoded integers, Gram comparison, 3 pairings in rank 21, "
                f"rank of 2 x 21, {MINORS} minors, gcd in <= {steps} division steps each (largest coordinate {largest})"
            )
            out[node] = (seconds, reason)
    return out
