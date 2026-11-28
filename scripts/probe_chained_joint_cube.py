"""Follow two successive joint affine recodings before trying unit energies."""

import argparse
from collections import Counter,defaultdict,deque
from itertools import combinations,islice
import json
from pathlib import Path
import sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.joint_subset_sum_cube import encoded_points,project_block,recover_cube,two_hole_completions
from compiler.quotient_pin_sections import feasibility_key
from compiler.quotient_witness_separator import search
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def expand(leaf,zeros,deadline,stats):
    """Arithmetic only; return changed affine decoder and all projected seeds."""
    m,n=leaf['modulus'],leaf['variables']
    for k in (3,4,5):
        for axes in combinations(range(n),k):
            if time.monotonic()>=deadline:stats['deadline']+=1;return
            pairs=[(leaf['left_weights'][i],leaf['right_weights'][i]) for i in axes]
            table=encoded_points((0,0),pairs,m);C=set();size=1<<(k-1)
            for word in zeros:
                mask=sum((word>>i&1)<<at for at,i in enumerate(axes));C.add(table[mask])
                if len(C)>size:break
            if len(C)==size:
                c=recover_cube(C,k-1,m);choices=() if c is None else (c,)
            elif k>=4 and len(C)==size-2:
                choices=list(islice(two_hole_completions(C,k-1,m),3))
                if len(choices)>2:stats['template_cap']+=1;choices=choices[:2]
            else:continue
            for origin,W in choices:
                child,witnesses=project_block(leaf,zeros,axes,origin,W)
                stats['successful_recodings']+=1
                yield child,witnesses,dict(block=list(axes),origin=origin,weights=W,unused=size-len(C))


def balanced(portfolios):
    Q={m:deque(sorted(records,key=lambda r:(r[0]['variables'],sum(x['unused'] for x in r[2]),
                         len(r[1]),r[2][0]['block']))) for m,records in portfolios.items()}
    while any(Q.values()):
        for m,q in sorted(Q.items()):
            if q:yield m,q.popleft()


def run(output,seconds):
    if output.exists() or not 20<=seconds<=230:raise ValueError('fresh bounded chain experiment required')
    validate_current_catalog();start=time.monotonic();end=start+seconds
    parents={m:compile_shared_inverse_leaf(m) for m in (59,61)}
    first={}; second={}; geometry={}; all_seen=set()
    for m,leaf in sorted(parents.items()):
        f={};stats=Counter();deadline=time.monotonic()+min(7,seconds*.07)
        for child,words,step in expand(leaf,leaf['verification']['all_zero_words'],deadline,stats):
            k=feasibility_key(child)
            if k not in f:f[k]=(child,words,[step])
        first[m]=list(f.values());geometry[str(m)]=dict(first=dict(stats),first_distinct=len(f))
        all_seen.update(f)
    for m,queue in sorted(first.items()):
        # Reserve time for each prime. Spread a bounded sample across arities
        # and missing-port cases, before sorting by total width for energy.
        groups=defaultdict(deque)
        for case in queue:
            step=case[2][0];groups[(step['unused'],len(step['block']))].append(case)
        cases=[]
        while any(groups.values()) and len(cases)<18:
            for _,q in sorted(groups.items()):
                if q:cases.append(q.popleft())
        stats=Counter();sub=[];deadline=time.monotonic()+min(24,seconds*.16)
        for child,words,steps in cases:
            if time.monotonic()>=deadline or len(sub)>=80:break
            stats['seed_profiles_examined']+=1
            for grandchild,again,step in expand(child,words,min(deadline,time.monotonic()+1.8),stats):
                k=feasibility_key(grandchild)
                if k in all_seen:continue
                all_seen.add(k);sub.append((grandchild,again,[*steps,step]))
                if len(sub)>=80:break
        second[m]=sub;geometry[str(m)].update(second=dict(stats),second_distinct=len(sub))
        print('CUBE_DEPTH2',m,geometry[str(m)],flush=True)
    report=dict(source_catalog_sha256=EXPECTED,status='running',geometry=geometry,
                scheduling='alternating primes; smaller width first within each prime',records=[],verified_candidates=[])
    atomic_json(output,report)
    won=set()
    for m,(child,words,steps) in balanced({m:[*second[m],*first[m]] for m in parents}):
        if time.monotonic()>=end:break
        if m in won:continue
        r=search(child,words,seconds=min(4.2,max(.05,end-time.monotonic())),max_charts=220,
                 seed_limit=6500,try_seed_first=True,defer_unknown=7)
        report['records'].append(dict(child,operations=steps,**r))
        print('CHAIN_CUBE_ENERGY',m,child['variables'],len(steps),r['status'],r.get('charts'),flush=True)
        if r['status']=='integer_verified_separator':
            child.update(coefficients=list(r['coefficients']),construction_type='successive_joint_subset_sum_recodes',
                         joint_recode_chain=steps)
            child['verification'],child['independent_scalar_audit']=audit(child)
            if shared_leaf_rank(child)<shared_leaf_rank(parents[m]):
                path=output.parent/f'verified_chain_cube_m{m}.json';atomic_json(path,child)
                report['verified_candidates'].append(dict(path=path.name,modulus=m,metrics=metrics(child)))
                won.add(m)
        atomic_json(output,report)
    report.update(status='completed_bounded_run',seconds=time.monotonic()-start)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=160);a=p.parse_args();run(a.output,a.seconds)
