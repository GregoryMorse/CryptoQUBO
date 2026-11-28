"""Search the catalog for exact energy-preserving compression of equal triples."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.popcount_relation_cell import absorb_unused_by_free_high_orbit
from compiler.three_count_fiber import exact_count_fiber
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output,moduli,seconds):
    validate_current_catalog()
    if output.exists() or not 1<=seconds<=70:raise ValueError('fresh bounded count compression required')
    deadline=time.monotonic()+seconds
    data=json.loads(SHARED_CATALOG.read_bytes());records=[];results=[];large=[];complete=True
    for p in [*data['entries'],*data['coefficient_frontier_variants']]:
        if p['modulus'] not in moduli:continue
        if time.monotonic()>=deadline:complete=False;break
        groups=defaultdict(list);counts=Counter();possibles=[];n=p['variables'];m=p['modulus']
        for i,pair in enumerate(zip(p['left_weights'],p['right_weights'])):
            if pair!=(0,0):groups[pair].append(i)
        for axes in (t for g in groups.values() for t in combinations(g,3)):
            if time.monotonic()>=deadline:complete=False;break
            row=exact_count_fiber(p,axes);counts[row['status']]+=1;possibles.extend(row['candidates'])
        # Only a candidate beating its modulus's published default could
        # require the expensive second (scalar) audit.
        baseline=next(e for e in data['entries'] if e['modulus']==m)
        for point in sorted(possibles,key=shared_leaf_rank):
            if time.monotonic()>=deadline:complete=False;break
            if point['variables']>=baseline['variables']:continue
            point['source_parent_fingerprint']=inverse_leaf_fingerprint(p)
            if n>21:
                large.append(dict(modulus=m,variables=n-1,axes=point['count_fiber']['old_axes'],
                                  note='exact local identity; separate large typed admission required'))
                break
            point['verification'],point['independent_scalar_audit']=audit(point)
            if point['auxiliary_bits'] and m&(m-1)==0:
                point=absorb_unused_by_free_high_orbit(point);point['verification'],point['independent_scalar_audit']=audit(point)
            if not point['auxiliary_bits'] and shared_leaf_rank(point)<shared_leaf_rank(baseline):
                path=output.parent/f'count_fiber_m{m}_{inverse_leaf_fingerprint(point)[:8]}.json';atomic_json(path,point)
                results.append(dict(modulus=m,variables=point['variables'],path=path.name,metrics=metrics(point)))
                break
        records.append(dict(modulus=m,variables=n,parent=inverse_leaf_fingerprint(p),counts=counts,quadratic_code_count=len(possibles)))
        print('THREE_COUNT',m,n,dict(counts),len(possibles),flush=True)
        if results:complete=False;break
    validate_current_catalog()
    atomic_json(output,dict(status='completed_bounded_run',complete=complete,source_catalog_sha256=EXPECTED,
                records=records,verified_candidates=results,large_requires_admission=large))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[43,49,59,61,1024,2048,4096,8192,16384,32768])
    p.add_argument('--seconds',type=float,default=38);a=p.parse_args();run(a.output.resolve(),a.moduli,a.seconds)
