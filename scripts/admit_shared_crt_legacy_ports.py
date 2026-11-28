"""Admit compatible verified legacy unit leaves into the shared CRT catalog."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, quotient_candidate, shared_leaf_rank,
)
from scripts.admit_real_coordinate_gains import audit
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def variants(m, entry):
    left, right = tuple(entry[2]), tuple(entry[3])
    n = len(left) + len(right)
    if entry[7] or not 1 <= n <= 20:
        raise ValueError("bounded zero-auxiliary legacy source required")
    # The identity view is useful if an alias quotient introduces a
    # higher diagonal/constant without any reduction in variable count.
    yield dict(
        modulus=m, target=1, variables=n, auxiliary_bits=0,
        left_offset=0, right_offset=0,
        left_weights=(*left, *([0] * len(right))),
        right_weights=(*([0] * len(left)), *right),
        coefficients=tuple(entry[6]), source_variables=n,
        source_left_basis=left, source_right_basis=right,
        aliases=tuple((i, 0, 1) for i in range(n)),
        interface="two_overlapping_linear_residue_decoders",
        legacy_disjoint_radix_entry=False, uniform_linear_recurrence_proved=False,
        construction_type="exact_identity_port_of_verified_legacy_unit_leaf",
    )
    quotient = quotient_candidate(m, entry)
    if not quotient["auxiliary_bits"]:
        yield dict(quotient, construction_type="exact_zero_word_alias_port_of_legacy_unit_leaf")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--moduli", nargs="+", type=int, default=(41, 53))
    p.add_argument("--cap", type=int, default=64)
    p.add_argument("--legacy-source", type=Path, default=DEFAULT_MODULAR_CACHE)
    p.add_argument("--variant", action="store_true",
                   help="append a non-dominated lower-coefficient alternative")
    p.add_argument("--commit", action="store_true")
    a = p.parse_args()
    if a.output.exists() or not a.output.parent.is_dir():
        p.error("use a fresh receipt in an existing experiment directory")
    shared_raw = SHARED_CATALOG.read_bytes()
    legacy_raw = a.legacy_source.read_bytes()
    legacy, payload = load_modular_cache(a.legacy_source), json.loads(shared_raw)
    entries = payload["entries"]
    added = []
    for m in sorted(set(a.moduli)):
        current = [point for point in entries if point["modulus"] == m]
        if bool(current) != a.variant:
            raise ValueError("use variant mode only for a modulus with a current default")
        option = min((v for v in variants(m, legacy[m, 1, False])
                      if metrics(v)["maxQ"] <= a.cap), key=shared_leaf_rank)
        if a.variant:
            peers = (*current, *(e for e in payload.get("coefficient_frontier_variants", ())
                                 if e["modulus"] == m))
            if (option["variables"] > 4 * (m-1).bit_length()
                    or not any(metrics(option)["maxQ"] < metrics(e)["maxQ"] for e in current)
                    or any(shared_leaf_rank(e) <= shared_leaf_rank(option)
                           and metrics(e)["maxQ"] <= metrics(option)["maxQ"] for e in peers)):
                raise ValueError("no compact nondominated lower-coefficient variant")
        option["verification"], option["independent_scalar_audit"] = audit(option)
        option.update(metrics=metrics(option), source_catalog_sha256=sha(legacy_raw),
                      source_catalog=a.legacy_source.as_posix(),
                      source_scope="legacy zero-auxiliary unit certificate")
        added.append(option)
        print("REVERIFIED_PORT", m, option["variables"], option["metrics"],
              option["verification"]["unit_pairs"], flush=True)
    if a.variant:
        frontier = payload.setdefault("coefficient_frontier_variants", [])
        frontier.extend(added)
        frontier.sort(key=lambda e: (e["modulus"], shared_leaf_rank(e)))
    else:
        entries.extend(added)
        entries.sort(key=lambda leaf: leaf["modulus"])
    text = shared_summary(payload)
    atomic_json(a.output.parent / "staged_port_catalog.json", payload)
    atomic_text(a.output.parent / "staged_port_catalog.txt", text)
    receipt = dict(status="staged", published=False, variant=a.variant, before_sha256=sha(shared_raw),
                   legacy_source_sha256=sha(legacy_raw),
                   added=[dict(modulus=v["modulus"], fingerprint=inverse_leaf_fingerprint(v),
                               metrics=v["metrics"], variables=v["variables"],
                               variables_of_previous_entries_unchanged=True) for v in added])
    if a.commit:
        if SHARED_CATALOG.read_bytes() != shared_raw or a.legacy_source.read_bytes() != legacy_raw:
            raise ValueError("an input changed during verification")
        atomic_text(a.output.parent / "before_port_catalog.json", shared_raw.decode("utf-8"))
        atomic_text(a.output.parent / "before_port_catalog.txt",
                    SHARED_CATALOG.with_suffix(".txt").read_text(encoding="utf-8"))
        atomic_json(SHARED_CATALOG, payload)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), text)
        receipt.update(status="published", published=True, after_sha256=sha(SHARED_CATALOG.read_bytes()))
    atomic_json(a.output, receipt)


if __name__ == "__main__":
    main()
