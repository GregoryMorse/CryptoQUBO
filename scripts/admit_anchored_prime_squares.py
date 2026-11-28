"""Independently audit and promote exact selector-free prime-square leaves."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.anchored_prime_square import construct
from compiler.prime_square_parent_lift import PARENT_FIELDS
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG, compile_shared_inverse_leaf, compile_shared_inverse_variant, complement_shared_leaf,
    inverse_leaf_fingerprint, metrics, shared_leaf_rank, verify_shared_leaf_certificate,
)
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.promote_round244_1024 import shared_summary


def component_cube_audit(coefficients, width, boundary_width, *, deadline=None):
    """Exact full-cube minimization using independent conditional components.

    The supplied boundary is merely a partition hint. Components and
    their conditional polynomials are read from the candidate's actual
    coefficients, not from the compiler's digit-bank description.
    """
    if not 0<=boundary_width<=15 or not boundary_width<width<=100:
        raise ValueError("unsupported audit partition")
    if any(type(v) is not int for v in coefficients):
        raise ValueError("exact integer coefficients required")
    off,h,edges = _zero_auxiliary_terms(coefficients,width)
    live = [(i,j,c) for (i,j),c in edges.items() if c]
    rest = set(range(boundary_width,width))
    links = defaultdict(set)
    for i,j,_ in live:
        if i in rest and j in rest:
            links[i].add(j)
            links[j].add(i)
    parts = []
    unseen = rest.copy()
    while unseen:
        seen = {min(unseen)}
        stack = list(seen)
        while stack:
            k = stack.pop()
            delta = links[k]-seen
            stack.extend(delta)
            seen.update(delta)
        unseen.difference_update(seen)
        if len(seen)>8:
            raise ValueError("component audit exceeded exact component-width limit")
        parts.append(tuple(sorted(seen)))
    inside = [(i,j,c) for i,j,c in live if j<boundary_width]
    base = []
    for part in parts:
        indices = set(part)
        internal = [(i,j,c) for i,j,c in live if i in indices and j in indices]
        crossing = [(i,j,c) for i,j,c in live if i<boundary_width and j in indices]
        forms = []
        for b in product((0,1),repeat=len(part)):
            row = dict(zip(part,b))
            bias = defaultdict(int)
            for i,j,c in crossing:
                bias[i] += c*row[j]
            delta = sum(h[i]*b for i,b in row.items())+sum(c*row[i]*row[j] for i,j,c in internal)
            code = sum(b<<i for i,b in row.items())
            forms.append((code,delta,tuple((i,c) for i,c in bias.items() if c)))
        base.append(forms)
    gap, words = None,[]
    for anchor in range(1<<boundary_width):
        if deadline is not None and time.monotonic()>=deadline:
            raise TimeoutError("exact component cube scan unfinished")
        b = [anchor>>i&1 for i in range(boundary_width)]
        total = off+sum(v*w for v,w in zip(b,h))+sum(c*b[i]*b[j] for i,j,c in inside)
        zeros,excited = [],[]
        for forms in base:
            values = [(delta+sum(c*b[i] for i,c in shift),code) for code,delta,shift in forms]
            low = min(v for v,_ in values)
            total += low
            zeros.append([w for v,w in values if v==low])
            excited.extend(v-low for v,_ in values if v>low)
        if total<0:
            raise ValueError("negative energy in independently conditioned cube")
        diff = total if total>0 else min(excited,default=None)
        if total==0:
            if len(words)+prod(map(len,zeros))>16384:
                raise ValueError("zero graph exceeded component oracle memory guard")
            words.extend(anchor+sum(w) for w in product(*zeros))
        if diff is not None:
            gap = diff if gap is None else min(gap,diff)
    if not words or gap is None or gap<1:
        raise ValueError("degenerate or empty component zero graph")
    return dict(status="verified",assignments=1<<width,boundary_width=boundary_width,
                component_sizes=list(map(len,parts)),conditional_branches=1<<boundary_width,
                minimum_energy=0,minimum_invalid_energy=gap,all_zero_words=sorted(words))


def candidate_parents(data):
    if isinstance(data,dict):
        if all(k in data for k in PARENT_FIELDS):
            yield data
        for v in data.values():
            yield from candidate_parents(v)
    elif isinstance(data,list):
        for v in data:
            yield from candidate_parents(v)


def polish_parent_orientation(parent, point):
    """Search the small parent complement orbit without altering the bank graph."""
    d = parent["variables"]
    if d>9:
        return point,0
    rank,mask = min((shared_leaf_rank(complement_shared_leaf(point,v)),v)
                    for v in range(1<<d))
    if not mask:
        return point,0
    proof = point["prime_square_parent"]
    support = proof["active_columns"]
    anchor = proof["anchor"]^sum((mask>>j&1)<<i for i,j in enumerate(support))
    result = construct(complement_shared_leaf(parent,mask),support,anchor)
    if shared_leaf_rank(result)!=rank:
        raise ValueError("parent complement did not replay the anticipated rank")
    return result,mask


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",type=Path)
    cli.add_argument("--primes",nargs="+",type=int,choices=(7,11,13,17,19,23,29,31),required=True)
    cli.add_argument("--parent-archive",action="append",type=Path,default=[])
    cli.add_argument("--parent-fingerprint",action="append",default=[],
                     help="replay only these exact parents after an archive screen")
    cli.add_argument("--commit",action="store_true")
    cli.add_argument("--compact-only",action="store_true",help="search only bank widths fitting the current size cutoff")
    a = cli.parse_args()
    if a.output.exists() or len(set(a.primes))!=len(a.primes):
        cli.error("fresh output and distinct primes required")
    raw = SHARED_CATALOG.read_bytes()
    bank = json.loads(raw)
    catalog = {e["modulus"]:e for e in bank["entries"]}
    portfolio = bank.setdefault("adapter_frontier_variants",[])
    coeff_frontier = bank.setdefault("coefficient_frontier_variants",[])
    old_ids = {inverse_leaf_fingerprint(z) for z in (*portfolio,*coeff_frontier)}
    parent_bank = defaultdict(dict)
    for p in a.primes:
        e = compile_shared_inverse_leaf(p)
        parent_bank[p][inverse_leaf_fingerprint(e)] = e
    for path in a.parent_archive:
        for e in candidate_parents(json.loads(path.read_bytes())):
            p = e["modulus"]
            if p in a.primes and e["target"]==1 and not e["auxiliary_bits"]:
                parent_bank[p].setdefault(inverse_leaf_fingerprint(e),e)
    if a.parent_fingerprint:
        wanted = set(a.parent_fingerprint)
        available = set().union(*(set(rows) for rows in parent_bank.values()))
        if not wanted<=available:
            raise ValueError("requested parent fingerprint is not in the checked archive")
        parent_bank = {p:{k:v for k,v in bank.items() if k in wanted}
                       for p,bank in parent_bank.items()}
    results,staged = [],[]
    for p in a.primes:
        best,key,orientation = None,None,None
        probes = []
        for k,parent in parent_bank[p].items():
            budget = (4*(p*p-1).bit_length()-parent["variables"])//(p-1).bit_length()
            if a.compact_only and budget<1:
                probes.append(dict(parent=k,status="over_budget_before_search"))
                continue
            try:
                leaf = construct(parent,max_bank_width=min(8,budget) if a.compact_only else 8)
            except ValueError as exc:
                probes.append(dict(parent=k,status="unsupported",reason=str(exc)))
                continue
            raw_rank = shared_leaf_rank(leaf)
            leaf,mask = polish_parent_orientation(parent,leaf)
            probes.append(dict(parent=k,status="constructed",rank=shared_leaf_rank(leaf),
                               before_orientation_rank=raw_rank,parent_complement_word=mask))
            if best is None or shared_leaf_rank(leaf)<shared_leaf_rank(best):
                best,key,orientation = leaf,k,mask
        if best is None:
            results.append(dict(prime=p,status="no_constructed_leaf",parent_probes=probes))
            continue
        n,m = best["variables"],best["modulus"]
        proof = verify_shared_leaf_certificate(best)
        audit = component_cube_audit(best["coefficients"],n,best["prime_square_parent"]["parent"]["variables"],
                                     deadline=time.monotonic()+45)
        if audit["all_zero_words"]!=proof["all_zero_words"] or audit["assignments"]!=1<<n or not audit["minimum_invalid_energy"]:
            raise ValueError("independent conditional entire-cube scan disagreed")
        best.update(verification=proof,independent_component_cube_audit=audit,metrics=metrics(best),
                    construction_parent_fingerprint=key,parent_complement_word=orientation,
                    source="compiler/anchored_prime_square.py")
        old = catalog.get(m)
        eligible = (n<=4*(m-1).bit_length() and metrics(best)["maxQ"]<=16
                    and (old is None or shared_leaf_rank(best)<shared_leaf_rank(old)))
        if eligible:
            catalog[m] = best
            if old is not None:
                compile_shared_inverse_variant(old)
                f = inverse_leaf_fingerprint(old)
                if f not in old_ids:
                    old_ids.add(f)
                    preserved = dict(old,adapter_frontier_note="prior square decoder; verify assembled cost")
                    if metrics(old)["maxQ"]<metrics(best)["maxQ"]:
                        coeff_frontier.append(preserved)
                    else:
                        portfolio.append(preserved)
        else:
            staged.append(best)
        results.append(dict(modulus=m,eligible=eligible,prior_metrics=metrics(old) if old else None,
                            new_metrics=metrics(best),variables=n,unit_pairs=proof["unit_pairs"],
                            fingerprint=inverse_leaf_fingerprint(best),parent=key,parent_probes=probes,
                            parent_complement_word=orientation,
                            independent_component_cube_audit={k:v for k,v in audit.items()
                                                               if k!="all_zero_words"}))
        print(m,n,metrics(best)["maxQ"],audit["component_sizes"],eligible,flush=True)
    bank["entries"] = [catalog[m] for m in sorted(catalog)]
    receipt = dict(published=False,before_sha256=sha256(raw).hexdigest(),records=results)
    if staged:
        atomic_json(a.output.parent/"verified_outside_anchor_catalog.json",staged)
    if a.commit:
        if not any(r.get("eligible") for r in results) or SHARED_CATALOG.read_bytes()!=raw:
            raise ValueError("nothing eligible or live catalog changed during exact audit")
        atomic_text(a.output.parent/"before_anchored_catalog.json",raw.decode("utf-8"))
        rendered = shared_summary(bank)
        atomic_json(SHARED_CATALOG,bank)
        atomic_text(SHARED_CATALOG.with_suffix(".txt"),rendered)
        receipt.update(published=True,after_sha256=sha256(SHARED_CATALOG.read_bytes()).hexdigest())
    atomic_json(a.output,receipt)


if __name__=="__main__":
    main()
