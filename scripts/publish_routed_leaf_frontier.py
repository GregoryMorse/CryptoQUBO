"""Publish only independently verified integer routed improvements."""

import argparse
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from compiler.positive_radix_split_certificate import verify as verify_split
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, SHARED_MAXQ2_CATALOG, complement_shared_leaf, compile_shared_inverse_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf,
)
from scripts.compress_catalog_affine_ports import digest
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.gray_half_cube_oracle import GrayHalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def eligible(case, source, stamp):
    leaf = case.get("candidate")
    if not isinstance(leaf, dict) or case["status"] != "verified" or case["source_shared_sha256"] != stamp:
        raise ValueError("current, verified integer route receipt required")
    m = source["modulus"]
    proof = leaf.get("positive_radix_split")
    count = case["copies"]
    axes = tuple(proof["axes"]) if proof is not None else ()
    candidates = [p for p in case["profiles"] if tuple(p["axes"]) == axes]
    if (leaf["modulus"] != m or case["modulus"] != m or leaf["target"] != 1 or leaf["auxiliary_bits"]
            or not 0 <= count <= 8 or count != len(axes) or not candidates
            or (proof is not None and proof["complement_word"] != 0)
            or leaf["variables"] != source["variables"]+count or leaf["variables"] > 25
            or case["parent_fingerprint"] != inverse_leaf_fingerprint(source)
            or any(type(x) is not int for x in leaf["coefficients"]) or metrics(leaf)["maxQ"] > case["cap"]):
        raise ValueError("routed certificate escaped its declared scope")
    parent = proof["parent"] if proof is not None else leaf
    fields = ("left_weights", "right_weights", "left_offset", "right_offset")
    for row in candidates:
        gauge = row["gauge"]
        native = complement_shared_leaf(source, gauge)
        if all(list(native[k]) == list(parent[k]) if k.endswith("_weights")
               else native[k] == parent[k] for k in fields):
            return leaf
    raise ValueError("refitted parent did not preserve its gauged affine decoders")


def choose(choices, modulus, cap):
    candidates = [e for e in choices if e["modulus"] == modulus and metrics(e)["maxQ"] <= cap]
    return min(candidates, key=shared_leaf_rank, default=None)


def publish(paths, output, *, admit_legacy=()):
    stamp = digest(SHARED_CATALOG)
    live = json.loads(SHARED_CATALOG.read_bytes())
    strict = json.loads(SHARED_MAXQ2_CATALOG.read_bytes())
    frontier = live["coefficient_frontier_variants"]
    old = [*live["entries"], *frontier, *strict["entries"], *strict.get("coefficient_frontier_variants", ())]
    text_path = SHARED_CATALOG.with_suffix(".txt")
    protect = {p: digest(p) for p in SHARED_CATALOG.parent.glob("qubo_mod_n_eq_k*")
               if p.is_file() and p not in (SHARED_CATALOG, text_path)}
    sources = {}
    new_legacy = set()
    original_moduli = {e['modulus'] for e in live['entries']}
    proposals = {}
    for path in paths:
        case = json.loads(path.read_bytes())
        m = case["modulus"]
        if m not in (41,43,47,53,59,61,67,71,73,79):
            raise ValueError("bounded prime source required")
        if m not in sources:
            if m in original_moduli:
                sources[m] = compile_shared_inverse_leaf(m)
            elif m in admit_legacy:
                from scripts.search_adaptive_inverse_section import legacy
                sources[m] = legacy(m)
                new_legacy.add(m)
            else:
                raise ValueError('legacy-only source requires explicit admission and review')
        if m in new_legacy:
            from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache
            if case.get('legacy_source_sha256')!=protect.get(DEFAULT_MODULAR_CACHE) or case.get('copies')!=0:
                raise ValueError('source-bound native legacy refit required')
        leaf = eligible(case, sources[m], stamp)
        if m in new_legacy:
            original = load_modular_cache()[m,1,False]
            if (leaf['variables']!=len(original[2])+len(original[3]) or
                    metrics(leaf)['maxQ']>=max(map(abs,original[6]))):
                raise ValueError('legacy bridge must strictly improve published coefficients at the same width')
        cap = metrics(leaf)["maxQ"]
        current = choose(old, m, cap)
        if current is None or shared_leaf_rank(leaf) < shared_leaf_rank(current):
            proposals[inverse_leaf_fingerprint(leaf)] = (leaf, path)
    choices = [*old, *(leaf for leaf, _ in proposals.values())]
    defaults = {e["modulus"]: e for e in live["entries"]}
    adapters = live.setdefault("adapter_frontier_variants", [])
    admitted = []
    for fingerprint, (leaf, path) in proposals.items():
        m, cap, n = leaf["modulus"], metrics(leaf)["maxQ"], leaf["variables"]
        if inverse_leaf_fingerprint(choose(choices, m, cap)) != fingerprint:
            continue
        deadline = time.monotonic()+35
        native = "positive_radix_split" not in leaf
        certificate = (verify_shared_leaf if native else verify_split)(leaf, deadline=deadline)
        oracle = GrayHalfCubeOracle(dict(leaf, width=n))
        bad, audit = oracle.scan(leaf["coefficients"], exact=True, deadline=deadline)
        if (bad or audit["status"] != "verified" or audit["assignments"] != 1 << n or
                audit["all_zero_words"] != certificate["all_zero_words"] or
                certificate["unit_pairs"] != m-1 or audit["minimum_invalid_energy"] < 1):
            raise ValueError("independent integer replay failed")
        better_default = native and (m not in defaults or shared_leaf_rank(leaf) < shared_leaf_rank(defaults[m]))
        leaf.update(verification=certificate, independent_audit=audit, metrics=metrics(leaf),
                    coefficient_tradeoff_not_hardware_fit=True,
                    source_campaign=path.resolve().relative_to(ROOT).as_posix(), source_campaign_sha256=digest(path))
        if better_default:
            if m in defaults:
                previous = defaults[m]
                stamp0 = inverse_leaf_fingerprint(previous)
                if not any(inverse_leaf_fingerprint(entry) == stamp0 for entry in adapters):
                    adapters.append(dict(previous, former_native_default=True))
            defaults[m] = leaf
        else:
            leaf.update(coefficient_frontier_variant=True, selected_by_explicit_coefficient_cap_only=True)
            frontier.append(leaf)
        before = choose(old, m, cap)
        admitted.append(dict(modulus=m, coefficient_cap=cap, fingerprint=fingerprint,
                             before_rank=shared_leaf_rank(before) if before else None,
                             new_rank=shared_leaf_rank(leaf), cube_rows=audit["assignments"],
                             native_default_replaced=better_default and m in original_moduli,
                             native_default_added=better_default and m not in original_moduli,
                             unit_pairs=certificate["unit_pairs"]))
        print("AUDITED", admitted[-1], flush=True)
    if not admitted:
        raise ValueError("no verified routed points improve active lookup")
    live["entries"] = [defaults[e["modulus"]] for e in live["entries"]]
    for m in sorted(defaults.keys()-original_moduli):
        index = next((i for i,e in enumerate(live['entries']) if e['modulus']>m),len(live['entries']))
        live['entries'].insert(index,defaults[m])
    frontier.sort(key=lambda e: (e["modulus"], shared_leaf_rank(e)))
    txt = shared_summary(live)
    if digest(SHARED_CATALOG) != stamp or any(digest(p) != q for p, q in protect.items()):
        raise ValueError("catalog changed during audit")
    atomic_json(SHARED_CATALOG, live)
    atomic_text(text_path, txt)
    for row in admitted:
        m, cap = row["modulus"], row["coefficient_cap"]
        if (inverse_leaf_fingerprint(compile_shared_inverse_leaf(m, coefficient_cap=cap)) != row["fingerprint"] or
                inverse_leaf_fingerprint(compile_shared_inverse_leaf(m)) != inverse_leaf_fingerprint(defaults[m])):
            raise AssertionError("integer catalog lookup replay did not match publication")
    if any(digest(p) != q for p, q in protect.items()):
        raise AssertionError("a protected catalog changed")
    atomic_json(output, dict(status="verified_routed_frontier_published", before_sha256=stamp,
                             after_sha256=digest(SHARED_CATALOG), entries=admitted,
                             unchanged={p.name:q for p, q in protect.items()}))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("sources", nargs="+", type=Path)
    p.add_argument('--admit-legacy-71',action='store_true',help='verify and add a strictly improved modulus-71 legacy leaf')
    p.add_argument('--admit-legacy-primes',nargs='+',type=int,choices=(71,73,79),default=(),
                   help='verify and add strictly improved native legacy leaves at the specified primes')
    a = p.parse_args()
    if a.output.exists() or len(a.sources) > 8:
        p.error("fresh receipt and bounded integer candidate menu required")
    publish(a.sources,a.output,admit_legacy=set(a.admit_legacy_primes)|({71} if a.admit_legacy_71 else set()))


if __name__ == "__main__":
    main()
