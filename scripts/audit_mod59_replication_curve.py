"""Exact width lower envelope for copy splits of one fixed mod-59 energy."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def unavoidable_peak(n,edges,k):
    """Exact smallest largest uncovered coupling over all k-endpoint sets."""
    ranked = sorted([(abs(v),(1<<i)|(1<<j)) for (i,j),v in edges.items() if v],reverse=True)
    best,witness = None,None
    checked = 0
    for axes in combinations(range(n),k):
        mask = sum(1<<i for i in axes)
        q = next((v for v,edge in ranked if not edge&mask),0)
        checked += 1
        if best is None or q<best:
            best,witness = q,axes
    return dict(split_ports=k,best_possible_unsplit_peak=best,witness=witness,subsets_checked=checked)


def run():
    db = json.loads(SHARED_CATALOG.read_bytes())
    portfolio = [e for e in (*db['entries'],*db['coefficient_frontier_variants']) if e['modulus']==59]
    parent = next(e for e in portfolio if e['variables']==18 and metrics(e)['maxQ']==98)
    n = parent['variables']
    stamp = inverse_leaf_fingerprint(parent)
    fixed = [parent,*[e for e in portfolio if e.get('positive_radix_split',{}).get('parent_fingerprint')==stamp]]
    E = _zero_auxiliary_terms(parent['coefficients'],n)[2]
    cert = [unavoidable_peak(n,E,k) for k in range(6)]
    intervals = []
    for cap in range(60,99):
        lower = next((g['split_ports'] for g in cert if g['best_possible_unsplit_peak']<=cap),None)
        row = min((e for e in fixed if metrics(e)['maxQ']<=cap),key=shared_leaf_rank,default=None)
        if lower is None or row is None or row['variables']!=n+lower:
            raise ValueError('split width is not closed at cap %s' % cap)
        fingerprint = inverse_leaf_fingerprint(row)
        if intervals and fingerprint==intervals[-1]['fingerprint']:
            intervals[-1]['to_cap'] = cap
        else:
            intervals.append(dict(from_cap=cap,to_cap=cap,variables=row['variables'],
                                  lower_bound=n+lower,maxQ=metrics(row)['maxQ'],fingerprint=fingerprint))
    return dict(parent_fingerprint=stamp,minimum_uncovered_coupling_by_split_count=cert,
                intervals=intervals,scope='Energy-faithful per-bit copy splits with coefficients between unsplit ports unchanged in magnitude. All Boolean gauges allowed. Not a lower bound for a different quadratic energy, decoder, or inverse chart.')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a = p.parse_args()
    if a.output.exists():
        p.error('fresh exact curve receipt required')
    data = run()
    atomic_json(a.output,data)
    print(data['minimum_uncovered_coupling_by_split_count'],data['intervals'],flush=True)


if __name__=='__main__':
    main()
