"""Follow actual newly constructed parents, never substitute catalog winners.

A nonminimal256parent can retain a useful orientation state missing from the
minimum-size256catalog chart. Test that genuine branch before rejecting the
two-state architecture. Each successful stage has a full conditional proof;
finite LP-assisted continuation is not a solver-free/all-width compiler.
"""
from pathlib import Path
import argparse
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_canonical_monotone_pair_lift import run as lift
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(sources,output,*,seconds=150):
    if not 1<=seconds<=180:raise ValueError('finite constructive chain budget required')
    start=time.monotonic();deadline=start+seconds;bundle=json.loads(sources.read_text())
    source=next(s for s in bundle['sources'] if s['modulus']==128)
    result=dict(format='cryptoqubo.retained-canonical-monotone-pair-chain.v1',root_source=source,
        steps=[],status='running',catalog_parents_substituted_after_root=False,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,solver_free_claimed=False)
    while source['modulus']<8192:
        remaining=deadline-time.monotonic()
        if remaining<1:result['status']='deadline';break
        parent=source['modulus'];source_path=output.parent/f'parent_{parent}.json'
        atomic_json(source_path,dict(sources=[source]))
        attempts=[]
        try:
            candidate=lift(source_path,parent,output.parent/f'lift_{2*parent}_canonical.json',
                seconds=min(30,remaining),phase_order=2)
            attempts.append(candidate)
            if not candidate.get('compiled') and deadline-time.monotonic()>1:
                candidate=lift(source_path,parent,output.parent/f'lift_{2*parent}_context.json',
                    seconds=min(50,deadline-time.monotonic()),phase_order=2,nonflip_contexts=True)
                attempts.append(candidate)
        except (ValueError,TimeoutError) as error:
            result['steps'].append(dict(parent_modulus=parent,status='stopped_safe_constructor_guard',error=str(error)))
            result['status']='stopped_safe_constructor_guard';break
        step=dict(parent_modulus=parent,modulus=2*parent,attempts=attempts,
            status='verified_constructed_finite_lift' if candidate.get('compiled') else 'no_constructed_lift')
        result['steps'].append(step)
        if not candidate.get('compiled'):result['status']='no_constructed_next_lift';break
        source=candidate['compiled']['shared_leaf'];actual=candidate['compiled']['disjoint_leaf']
        step.update(disjoint_variables=actual['existing_variables'],maxQ=actual['max_abs_coefficient'])
        result['seconds']=time.monotonic()-start;atomic_json(output,result)
        print(dict(modulus=source['modulus'],variables=actual['existing_variables'],maxQ=actual['max_abs_coefficient']),flush=True)
    else:result['status']='all_requested_finite_lifts_verified'
    result['seconds']=time.monotonic()-start;atomic_json(output,result)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=150)
    a=p.parse_args();run(a.sources,a.output,seconds=a.seconds)
