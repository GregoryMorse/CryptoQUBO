"""Try exact joint affine block compressors and entirely new separators."""

from collections import Counter,defaultdict,deque
from itertools import combinations
from pathlib import Path
import argparse,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.joint_subset_sum_cube import encoded_points,exact_fiber_energy,project_block,recover_cube,two_hole_completions
from compiler.quotient_pin_sections import feasibility_key
from compiler.quotient_witness_separator import search
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,
    metrics,shared_leaf_rank,verify_shared_leaf)
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(moduli,output,seconds,per_case,max_arity,holes=0):
    if output.exists() or not 1<=seconds<=240 or not .2<=per_case<=8 or max_arity not in (4,5,6):
        raise ValueError('fresh bounded joint-cube experiment required')
    validate_current_catalog();data=json.loads(SHARED_CATALOG.read_bytes())
    parents={}; seen=set(); possible=[]; report=dict(source_catalog_sha256=EXPECTED,status='running',holes=holes,
        profile_rows=[],distinct_decoders=0,records=[],verified_candidates=[])
    started=time.monotonic(); stop=started+seconds
    population=[leaf for leaf in (*data['entries'],*data.get('coefficient_frontier_variants',()))
                if leaf['modulus'] in moduli and leaf['modulus']%2 and 4<=leaf['variables']<=18]
    for leaf in population:
        m,n=leaf['modulus'],leaf['variables']
        if time.monotonic()>started+seconds*.5:break
        if m not in parents:parents[m]=compile_shared_inverse_leaf(m)
        zeros=verify_shared_leaf(leaf)['all_zero_words']
        stats=Counter();before=len(possible);completed=True
        for k in range(3,min(n,max_arity)+1):
            if k==3 and holes:continue
            for axes in combinations(range(n),k):
                if time.monotonic()>started+seconds*.5:completed=False;break
                weights=[(leaf['left_weights'][i],leaf['right_weights'][i]) for i in axes]
                table=encoded_points((0,0),weights,m)
                S=set()
                for word in zeros:
                    idx=sum((word>>i&1)<<j for j,i in enumerate(axes));S.add(table[idx])
                    if len(S)>(1<<(k-1))-holes:break
                if len(S)!=(1<<(k-1))-holes:continue
                stats[f'matched_support_k{k}']+=1
                if holes==0:
                    found=recover_cube(S,k-1,m);completions=() if found is None else (found,)
                else:
                    from itertools import islice
                    completions=list(islice(two_hole_completions(S,k-1,m),5))
                    if len(completions)>4:stats['block_template_cap']+=1;completions=completions[:4]
                if completions:stats[f'cube_k{k}']+=1
                for origin,W in completions:
                    child,selected=project_block(leaf,zeros,axes,origin,W)
                    key=feasibility_key(child)
                    if key in seen:continue
                    seen.add(key)
                    possible.append((child,selected,leaf,axes,origin,W,set(encoded_points(origin,W,m))<=set(table)))
            if not completed:break
        row=dict(modulus=m,source_variables=n,source_sha256=inverse_leaf_fingerprint(leaf),
                 distinct_decoders=len(possible)-before,stats=stats,arithmetic_scope_complete=completed)
        report['profile_rows'].append(row);print('CUBE_RECODE',m,n,dict(stats),row['distinct_decoders'],completed,flush=True)
    report.update(distinct_decoders=len(possible),full_arithmetic_scope=len(report['profile_rows'])==len(population)
                  and all(r['arithmetic_scope_complete'] for r in report['profile_rows']))
    atomic_json(output,report)
    tiers=defaultdict(lambda:defaultdict(deque))
    for item in sorted(possible,key=lambda x:(x[0]['variables'],len(x[1]),len(x[3]),x[3])):
        tiers[item[0]['variables']][item[0]['modulus']].append(item)
    wins=set()
    for width, tier in sorted(tiers.items()):
        while any(tier.values()) and time.monotonic()<stop:
            for m,queue in sorted(tier.items()):
                if m in wins:queue.clear()
                if not queue or time.monotonic()>=stop:continue
                child,selected,leaf,axes,origin,W,all_fibers=queue.popleft()
                e=exact_fiber_energy(leaf,axes,origin,W) if all_fibers else dict(status='artificial_completion_without_inherited_energy')
                if e['status']=='exact_quadratic_fiber_minimum':
                    result=dict(status='integer_verified_separator',coefficients=e['coefficients'],charts=0,exact_conflicts=[])
                else:
                    result=search(child,selected,seconds=min(per_case,max(.05,stop-time.monotonic())),max_charts=200,
                                  seed_limit=16000,defer_unknown=5)
                record=dict(child,block=list(axes),replacement_origin=origin,replacement_weights=W,
                            exact_fiber_minimum={k:v for k,v in e.items() if k!='coefficients'},**result)
                report['records'].append(record)
                print('CUBE_ENERGY',m,width,axes,e['status'],result['status'],result.get('charts'),flush=True)
                if result['status']=='integer_verified_separator':
                    child.update(coefficients=list(result['coefficients']),construction_type='joint_subset_sum_cube_recode',
                                 joint_subset_sum_recoding=dict(axes=axes,origin=origin,weights=W,source_sha256=inverse_leaf_fingerprint(leaf)))
                    child['verification'],child['independent_scalar_audit']=audit(child)
                    if shared_leaf_rank(child)<shared_leaf_rank(parents[m]):
                        path=output.parent/f'verified_cube_recode_m{m}.json';atomic_json(path,child)
                        report['verified_candidates'].append(dict(path=path.name,modulus=m,metrics=metrics(child)))
                        wins.add(m);queue.clear()
                atomic_json(output,report)
    report.update(status='bounded_run_completed',seconds=time.monotonic()-started)
    validate_current_catalog();atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--moduli',type=int,nargs='+',required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=115)
    p.add_argument('--per-case',type=float,default=4);p.add_argument('--max-arity',type=int,default=5)
    p.add_argument('--holes',type=int,choices=(0,2),default=0)
    a=p.parse_args();run(set(a.moduli),a.output,a.seconds,a.per_case,a.max_arity,a.holes)
