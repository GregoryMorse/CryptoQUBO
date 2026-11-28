"""Independently reconstruct the valid words, verify cuts, and replay exact UNSAT."""
from collections import defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path
import argparse,json,sys
import gzip

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog


def independent_labels(record):
    m=record['modulus'];d=record.get('decoder',record);n=record['variables']
    if n>18 or any(len(d[s+'_weights'])!=n for s in ('left','right')):
        raise ValueError('limited complete replay required')
    pair=[]
    for s in ('left','right'):
        values=np.array([d[s+'_offset']],dtype=np.int64)
        for a in d[s+'_weights']:values=np.concatenate((values,(values+a)%m))
        pair.append(values%m)
    a,b=pair
    return np.where(a*b%m==1,a,-1)


def verify_compact_trades(clauses,labels):
    for k in range(0,len(clauses),8192):
        W=np.asarray(clauses[k:k+8192],dtype=np.int64)
        x,y,u,v=W.T;d=x^y;e=x^u;a=d&e;b=d^a;c=e^a
        good=(a!=0)&(b!=0)&(c!=0)&((x^d^e)==v)&np.all(labels[W]>=0,axis=1)
        good&=(labels[x^a]<0)|(labels[x^b]<0)|(labels[x^c]<0)|(labels[x^a^b^c]<0)
        if not np.all(good):raise ValueError('invalid disjoint-support parity identity')


def verify_explicit_trade(proof,labels,n):
    y={int(w):v for w,v in proof['certificate'].items()};size=len(labels)
    if not y or any(not 0<=w<size or type(v)is not int or not v for w,v in y.items()):
        raise ValueError('invalid sparse integer moment coefficients')
    negative=tuple(sorted(w for w,v in y.items() if v<0))
    if set(negative)!=set(proof['required_zero_points']) or any(labels[w]<0 for w in negative):
        raise ValueError('the negative support was not a valid zero premise')
    if not any(v>0 and labels[w]<0 for w,v in y.items()):raise ValueError('no invalid word was forced to zero')
    for degree in range(3):
        for axes in combinations(range(n),degree):
            mask=sum(1<<j for j in axes)
            if sum(v for w,v in y.items() if w&mask==mask):raise ValueError('nonzero quadratic moment')
    return negative


def run(path,max_variables):
    from pysat.solvers import Cadical153
    validate_current_catalog()
    if path.suffix=='.gz':
        with gzip.open(path,'rt',encoding='utf-8') as source:data=json.load(source)
    else:data=json.loads(path.read_bytes())
    if data['source_catalog_sha256']!=EXPECTED:raise ValueError('different certificate epoch')
    summary=defaultdict(int)
    for r in data['records']:
        if r['status']=='duplicate_decoder' or r['variables']>max_variables:continue
        labels=independent_labels(r);n=r['variables'];m=r['modulus'];groups=defaultdict(list)
        for w in np.flatnonzero(labels>=0):groups[int(labels[w])].append(int(w))
        if len(groups)!=sum(gcd(a,m)==1 for a in range(1,m)):
            raise ValueError('the projected decoder does not cover the units')
        compact=r.get('seed_parity_clauses',());verify_compact_trades(compact,labels)
        other=[verify_explicit_trade(p,labels,n) for p in r['exact_conflicts']]
        summary['exact_compact_cuts']+=len(compact);summary['exact_explicit_cuts']+=len(other)
        if r['status']!='exact_infeasible_every_witness_chart_for_this_decoder':continue
        with Cadical153() as solver:
            # Use only at-least-one coverage. Negative learned clauses can
            # always be satisfied on singleton representatives if satisfiable.
            for words in groups.values():solver.add_clause([w+1 for w in words])
            for bank in (compact,other):
                for cut in bank:solver.add_clause([-(w+1) for w in cut])
            solver.conf_budget(200000)
            if solver.solve_limited() is not False:raise ValueError('independent master did not replay exact UNSAT')
        summary['exact_decoders_excluded']+=1
    print('INDEPENDENT_WITNESS_REPLAY',path.name,dict(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('paths',nargs='+',type=Path)
    p.add_argument('--max-variables',type=int,default=14);a=p.parse_args()
    for path in a.paths:run(path,a.max_variables)
