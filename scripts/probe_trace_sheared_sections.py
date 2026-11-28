"""Change pinned decoder weights by exact trace shears, then try separators."""
from collections import Counter,defaultdict,deque
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.quotient_pin_sections import feasibility_key
from compiler.quotient_witness_separator import search,word_labels
from compiler.trace_preserving_shear import covering_deltas,prepare,shear
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,seconds,per_case,per_modulus,*,census_only=False,max_arity=2):
    if output.exists() or not 1<=seconds<=160 or not .1<=per_case<=8 or not 1<=per_modulus<=6 or max_arity not in (1,2):
        raise ValueError('fresh bounded narrow shear scope required')
    validate_current_catalog();data=json.loads(source.read_bytes())
    if data['source_catalog_sha256']!=EXPECTED or not data['complete_arithmetic_census']:
        raise ValueError('terminal current affine decoder census required')
    start=time.monotonic();deadline=start+seconds
    parent_counts=Counter();parents=[];keys=('modulus','variables','target','left_weights','right_weights','left_offset','right_offset')
    for r in data['records']:
        m=r['modulus']
        if parent_counts[m]>=per_modulus:continue
        parent_counts[m]+=1;parents.append((dict((k,r[k]) for k in keys),r.get('exact_conflicts',())))
    seen={feasibility_key(p) for p,_ in parents};changed=[];counts=Counter();scopes=[];complete=True
    for arity in range(1,max_arity+1):
        for row,(parent,old) in enumerate(parents):
            geom=prepare(parent);n=parent['variables'];m=parent['modulus']
            for axes in combinations(range(n),arity):
                if time.monotonic()>=start+seconds*(1 if census_only else .4):complete=False;break
                for flips in range(1<<arity):
                    results=covering_deltas(geom,axes,flips);counts[f'checked_m{m}_arity{arity}']+=1
                    nonzero=[d for d in results if all(d)];counts[f'covering_m{m}_arity{arity}']+=len(nonzero)
                    # Count every arithmetic candidate in the visited scope,
                    # but retain only a small spread from each literal set.
                    if len(nonzero)>3:
                        nonzero=[nonzero[i] for i in sorted({0,len(nonzero)//2,len(nonzero)-1})]
                    for rank,deltas in enumerate(nonzero):
                        child=shear(parent,axes,flips,deltas);key=feasibility_key(child)
                        if key in seen or child['auxiliary_bits']:continue
                        seen.add(key);changed.append((child,old,row,axes,flips,deltas,rank));counts[f'retained_m{m}_arity{arity}']+=1
                scopes.append((row,axes))
            if not complete:break
        if not complete:break
    report=dict(status='census_only' if census_only else 'running',source_catalog_sha256=EXPECTED,
                parents=len(parents),scope_counts=counts,complete_arithmetic_on_selected_parents=complete,
                scoped_ports=len(scopes),retained_distinct_changed_decoders=len(changed),records=[],verified_candidates=[])
    atomic_json(output,report);print('TRACE_SHEAR_CENSUS',dict(counts),len(changed),complete,flush=True)
    if census_only:return
    queues=defaultdict(deque)
    for case in sorted(changed,key=lambda x:(len(x[3]),x[6],x[4],x[3],x[2])):queues[case[0]['modulus']].append(case)
    while any(queues.values()) and time.monotonic()<deadline:
        for m,queue in sorted(queues.items()):
            if not queue or time.monotonic()>=deadline:continue
            child,old,row,axes,flips,deltas,_=queue.popleft()
            labels=word_labels(child);words=np.flatnonzero(labels>=0)
            _,index=np.unique(labels[words],return_index=True);seed=words[index]
            a=search(child,seed,seconds=min(per_case,max(.05,deadline-time.monotonic())),max_charts=200,
                     seed_limit=20000,defer_unknown=6,prior_duals=old)
            r=dict(child,parent_index=row,shear_axes=list(axes),flips=flips,deltas=list(deltas),**a)
            report['records'].append(r);print('TRACE_SHEAR',m,axes,flips,deltas,a['status'],a.get('charts'),flush=True)
            if a['status']=='integer_verified_separator':
                child.update(coefficients=list(a['coefficients']),construction_type='trace_preserving_sheared_affine_section',
                             trace_shear=dict(parent=parents[row][0],axes=list(axes),flip_mask=flips,deltas=list(deltas)))
                child['verification'],child['independent_scalar_audit']=audit(child)
                if shared_leaf_rank(child)<shared_leaf_rank(compile_shared_inverse_leaf(m)):
                    path=output.parent/f'verified_trace_shear_m{m}.json';atomic_json(path,child)
                    report['verified_candidates'].append(dict(path=path.name,modulus=m,variables=child['variables'],metrics=metrics(child)))
                    queue.clear()
            atomic_json(output,report)
        if report['verified_candidates']:break
    validate_current_catalog();report.update(status='completed_bounded_run',seconds=time.monotonic()-start);atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=70)
    p.add_argument('--per-case',type=float,default=3);p.add_argument('--per-modulus',type=int,default=2)
    p.add_argument('--census-only',action='store_true');p.add_argument('--max-arity',type=int,choices=(1,2),default=2)
    a=p.parse_args();run(a.source.resolve(),a.output.resolve(),a.seconds,a.per_case,a.per_modulus,
                         census_only=a.census_only,max_arity=a.max_arity)
