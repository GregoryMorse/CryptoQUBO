"""Exact lower bounds for disjoint mixed-multiplier bank widths."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from math import ceil, gcd, lcm
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.modular_boolean_dictionary import nullspace_mod_prime
from compiler.prime_square_parent_lift import PARENT_FIELDS, _parent_chart
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint, shared_inverse_portfolio
from scripts.admit_anchored_prime_squares import candidate_parents
from scripts.polish_streaming_fixed_leaf import atomic_json


def capacity_bound(parent, *, cutoff_only=False):
    """Count optimistic active roots per bank; never require a common anchor.

    Each bank contributes zero or one nonzero projective direction at any
    given parent word. Different banks may use unrelated supports and
    directions. A support of size s is charged just s bits, even if
    it actually needs an explicit selector or a larger local encoding.
    """
    p,d,words,rows,_,_,x,y = _parent_chart({k:parent[k] for k in PARENT_FIELDS},None)
    if not 5<=p<=127 or d>11:
        raise ValueError("bounded mixed-bank census requires a small odd-prime chart")
    need = (p-1).bit_length()
    budget = 4*(p*p-1).bit_length()
    limit = min(d,max(0,(budget-d)//need)) if cutoff_only else d
    masks = {}
    best_activity = {}
    for size in range(limit+1):
        best_activity[size] = 0
        for support in combinations(range(d),size):
            D = rows[:,[0,*(i+1 for i in support)]]
            k = D.shape[1]
            N = nullspace_mod_prime(np.column_stack((-y[:,None]*D,x[:,None]*D)),p)
            active = (D@N[:,:k].T % p).any(axis=1)
            code = sum(int(q)<<j for j,q in enumerate(active))
            if code:
                masks.setdefault(code,size)
                best_activity[size] = max(best_activity[size],code.bit_count())
    if limit<d:
        # Charge every unsearched larger support optimistically: it
        # covers *all* roots and costs just the first unsearched size.
        masks.setdefault((1<<len(words))-1,limit+1)
    if not masks or min(masks.values())==0:
        raise ValueError("unsupported zero-cost or empty direction bank")
    # For every direction on this support, the actual active set is a
    # subset of this optimistic mask. Nonnegative dual weights suffice.
    matrix = np.array([[w>>i&1 for i in range(len(words))] for w in masks],dtype=np.int64)
    costs = np.array(list(masks.values()),dtype=np.int64)
    uniform = min(Fraction(c,w.bit_count()) for w,c in masks.items())
    lp = None
    if not cutoff_only or d+ceil(need*len(words)*uniform)<=budget:
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="Unrecognized options detected.*")
            lp = linprog(-np.ones(len(words)),A_ub=matrix,b_ub=costs,
                         bounds=(0,None),method="highs",options={"threads":1,"time_limit":5})
    # A usable result never relies on the numerical solver's feasibility
    # tolerance: round the proposed weights, then scale them downward
    # until every exact mask inequality holds.
    if lp is not None and lp.success:
        frac = [max(Fraction(0),Fraction(float(v)).limit_denominator(5000)) for v in lp.x]
    else:
        frac = [uniform]*len(words)
    factor = max(Fraction(1),*(sum(v for i,v in enumerate(frac) if w>>i&1)/c for w,c in masks.items()))
    frac = [v/factor for v in frac]
    den = lcm(*(v.denominator for v in frac))
    vals = [int(v*den) for v in frac]
    e = gcd(den,*vals)
    den,vals = den//e,[v//e for v in vals]
    if any(sum(v for i,v in enumerate(vals) if w>>i&1)>c*den for w,c in masks.items()):
        raise AssertionError("invalid exact mixed-bank dual")
    low = d+ceil(Fraction(need*sum(vals),den))
    return dict(prime=p,parent=inverse_leaf_fingerprint(parent),root_variables=d,
                budget=budget,banks_required_per_root=need,lower_bound=low,
                rules_out_budget_in_this_template=low>budget,root_words=words,
                support_limit=limit,larger_supports_charged_as_all_active=limit<d,
                max_active_roots_by_support=best_activity,
                dual=dict(denominator=den,nonnegative_weights=vals),
                optimistic_masks=sorted(masks.items()))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",type=Path)
    cli.add_argument("--primes",type=int,nargs="+",choices=(7,11,23,29,31),required=True)
    cli.add_argument("--parent-archive",type=Path,action="append",default=[])
    cli.add_argument("--cutoff-only",action="store_true",
                     help="optimistically count supports beyond the cutoff-relevant size")
    a = cli.parse_args()
    if a.output.exists():
        cli.error("fresh output required")
    pool = shared_inverse_portfolio(include_adapter_variants=True)
    records = []
    for archive in a.parent_archive:
        for r in candidate_parents(json.loads(archive.read_bytes())):
            if r["modulus"] in a.primes and r["target"]==1 and not r["auxiliary_bits"]:
                pool[r["modulus"]].setdefault(inverse_leaf_fingerprint(r),r)
    for p in a.primes:
        for row in pool[p].values():
            try:
                record = capacity_bound(row,cutoff_only=a.cutoff_only)
            except ValueError as e:
                record = dict(prime=p,parent=inverse_leaf_fingerprint(row),unsupported=str(e))
            records.append(record)
            print(p,record["parent"][:12],record.get("lower_bound"),record.get("rules_out_budget_in_this_template"),
                  flush=True)
    atomic_json(a.output,dict(records=records))


if __name__=="__main__":
    main()
