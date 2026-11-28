"""Independently replay rational CRT leaves over the complete child cube."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, metrics
from scripts.compress_catalog_affine_ports import digest
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay(path):
    data = json.loads(path.read_bytes())
    m = data["modulus"]
    for profile in data["profiles"]:
        for trial in profile["trials"]:
            point = trial.get("rational_route_certificate")
            if point is None:
                continue
            child = point["child_numerator_model"]
            denom = point["coefficient_denominator"]
            n = child["variables"]
            q = child["coefficients"]
            peak = max(map(abs, q))
            if (child["modulus"] != m or child["target"] != 1 or child["auxiliary_bits"] or n > 25
                    or peak > data["cap"]*denom or denom < 1
                    or any(type(v) is not int for v in q) or sum(map(abs, q)) >= 2**52):
                raise ValueError("invalid rational route scope or exact arithmetic envelope")
            oracle = GrayHalfCubeOracle(dict(child, width=n))
            bad, audit = oracle.scan(q, exact=True, deadline=time.monotonic()+35)
            if (bad or audit["status"] != "verified" or audit["assignments"] != 1 << n
                    or audit["minimum_invalid_energy"] < denom
                    or audit["all_zero_words"] != point["verification"]["all_zero_words"]):
                raise ValueError("independent rational child-cube replay disagreed")
            zeros = set()
            for word in audit["all_zero_words"]:
                a, b = ((child[side+"_offset"]+sum(v*(word>>i&1) for i, v in
                         enumerate(child[side+"_weights"]))) % m for side in ("left", "right"))
                if a*b % m != 1:
                    raise ValueError("invalid decoded inverse row")
                zeros.add(a)
            if len(zeros) != m-1:
                raise ValueError("not every unit inverse pair is covered")
            metric = metrics(child)
            yield dict(modulus=m, copies=len(profile["axes"]), axes=profile["axes"],
                       variables=n, evaluated_rows=audit["assignments"], covered_pairs=len(zeros),
                       normalized_peak=str(Fraction(peak, denom)),
                       normalized_gap=str(Fraction(int(audit["minimum_invalid_energy"]), denom)),
                       max_ising_h=metric["maxh"]/denom, max_ising_J=metric["maxJ"]/denom,
                       native_couplers=metric["quadratic_terms"],
                       fingerprint=inverse_leaf_fingerprint(child), denominator=denom,
                       source=path.as_posix(), source_sha256=digest(path))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("sources", nargs="+", type=Path)
    a = p.parse_args()
    if a.output.exists() or len(a.sources) > 6:
        p.error("fresh receipt and at most six bounded artifacts required")
    rows = []
    for path in a.sources:
        for row in replay(path):
            rows.append(row)
            print(row["modulus"], row["variables"], row["normalized_peak"], row["normalized_gap"],
                  row["evaluated_rows"], flush=True)
    atomic_json(a.output, dict(status="complete", cases=rows, catalog_mutated=False))


if __name__ == "__main__":
    main()
