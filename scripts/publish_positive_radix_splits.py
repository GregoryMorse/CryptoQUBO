"""Independently audit sparse two-view capped leaves and publish optional variants."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.positive_radix_split_certificate import verify
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, inverse_leaf_fingerprint, metrics, shared_leaf_rank,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_positive_radix_split import portfolio
from scripts.promote_round244_1024 import shared_summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("report", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--commit", action="store_true")
    p.add_argument("--receipt-only", action="store_true",
                   help="retain complete added leaves in the receipt, without catalog copies")
    a = p.parse_args()
    raw = SHARED_CATALOG.read_bytes()
    payload = json.loads(raw)
    data = json.loads(a.report.read_bytes())
    if a.output.exists() or data["status"] != "finished_bounded_split_search" or data["method"] != "parallel":
        raise ValueError("fresh output and terminal parallel search required")
    if a.receipt_only and not a.commit:
        raise ValueError("staging requires catalog copies")
    fields = ("modulus", "target", "variables", "auxiliary_bits", "left_offset",
              "right_offset", "left_weights", "right_weights", "coefficients")
    rows = data["records"]
    variants = payload.setdefault("coefficient_frontier_variants", [])
    added = []
    for m in sorted({r["modulus"] for r in rows}):
        valid = [r for r in rows if r["modulus"] == m and r["candidate"]]
        if not valid:
            continue
        selected = min(valid, key=lambda r: shared_leaf_rank(r["candidate"]))
        child = selected["candidate"]
        if (child["auxiliary_bits"] or child["variables"] > 4 * (m - 1).bit_length()
                or metrics(child)["maxQ"] > data["cap"]):
            raise ValueError("bounded zero-hidden-auxiliary variant required")
        if any(leaf["modulus"] == m and metrics(leaf)["maxQ"] <= metrics(child)["maxQ"]
               and shared_leaf_rank(leaf) <= shared_leaf_rank(child)
               for leaf in [*payload["entries"], *variants]):
            continue
        source = dict(portfolio(m, include_variants=data.get("include_variants", False)))[selected["source"]]
        parent = {k: source[k] for k in fields}
        if inverse_leaf_fingerprint(parent) != child["source_parent_fingerprint"]:
            raise ValueError("exact source fingerprint changed")
        child["positive_radix_split"] = {
            "parent": parent, "parent_fingerprint": inverse_leaf_fingerprint(parent),
            "axes": [s["axis"] for s in child["positive_radix_split_stages"]],
            "complement_word": child["selected_complement_gauge_word"],
        }
        deadline = time.monotonic() + 40
        child["compositional_audit"] = proof = verify(child, deadline=deadline)
        oracle = GrayHalfCubeOracle(dict(child, width=child["variables"]))
        bad, full = oracle.scan(child["coefficients"], exact=True, deadline=deadline)
        if (bad != [] or full["status"] != "verified"
                or full["all_zero_words"] != proof["all_zero_words"]
                or full["assignments"] != 1 << child["variables"]):
            raise ValueError("independent whole-cube verification disagreement")
        child["independent_audit"] = full
        child["verification"] = proof
        child["source_campaign"] = a.report.as_posix()
        child["source_campaign_sha256"] = hashlib.sha256(a.report.read_bytes()).hexdigest()
        child["coefficient_tradeoff_not_hardware_fit"] = True
        variants.append(child)
        added.append(child)
        print("AUDITED", m, child["variables"], child["metrics"], full["assignments"], flush=True)
    if not added:
        raise ValueError("no newly eligible capped variants")
    variants.sort(key=lambda entry: (entry["modulus"], shared_leaf_rank(entry)))
    text = shared_summary(payload)
    target = a.output.parent
    if not a.receipt_only:
        atomic_json(target / "staged_shared_catalog.json", payload)
        atomic_text(target / "staged_shared_catalog.txt", text)
    receipt = dict(status="staged", published=False, added=added,
                   before_sha256=hashlib.sha256(raw).hexdigest(),
                   default_entries_unchanged=True)
    if a.commit:
        if SHARED_CATALOG.read_bytes() != raw:
            raise ValueError("live shared catalog changed during verification")
        if not a.receipt_only:
            atomic_text(target / "before_shared_catalog.json", raw.decode("utf-8"))
            atomic_text(target / "before_shared_catalog.txt",
                        SHARED_CATALOG.with_suffix(".txt").read_text(encoding="utf-8"))
        atomic_json(SHARED_CATALOG, payload)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"), text)
        receipt.update(status="published", published=True,
                       after_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(a.output, receipt)


if __name__ == "__main__":
    main()
