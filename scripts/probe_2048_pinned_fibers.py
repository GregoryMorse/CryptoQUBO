"""Find common arithmetic sections before attempting any smaller separator."""
from collections import Counter,defaultdict,deque
from pathlib import Path
import argparse,json,sys,time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.quotient_pin_sections import common_sections,feasibility_key,shrink
from compiler.quotient_witness_separator import search,word_labels
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,metrics,shared_leaf_rank
from scripts.admit_real_coordinate_gains import audit
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def scheduled(portfolio,balanced):
    if not balanced:
        yield from sorted(portfolio,key=lambda a:a[:2]);return
    tiers=defaultdict(lambda:defaultdict(deque))
    for item in sorted(portfolio,key=lambda a:a[:2]):tiers[item[0]][item[2]['modulus']].append(item)
    for width in sorted(tiers):
        queues=tiers[width];moduli=sorted(queues)
        while any(queues.values()):
            for m in moduli:
                if queues[m]:yield queues[m].popleft()


def run(source,output,seconds,per_case,direct_moduli=(),*,balanced=False,defer_unknown=0,max_width=18,max_charts=160):
    if output.exists() or not 1<=seconds<=150 or not .1<=per_case<=10:raise ValueError('bounded fresh pin probe required')
    validate_current_catalog();start=time.monotonic();deadline=start+seconds
    portfolio=[];seen=set();counts=Counter();complete=True;parents={}
    if source is not None:
        data=json.loads(source.read_bytes())
        if data['source_catalog_sha256']!=EXPECTED or data['status']!='complete':raise ValueError('terminal same-epoch decoder source required')
        decoders=[r for r in data['records'] if r['modulus']==2048 and r['status']!='duplicate_decoder']
    else:
        decoders=[]
        for m in direct_moduli:
            p=parents[m]=compile_shared_inverse_leaf(m)
            decoders.append(dict(modulus=m,variables=p['variables'],direction=None,pivot=None,
                decoder={k:p[k] for k in ('left_offset','left_weights','right_offset','right_weights')}))
    report=dict(status='running',source_catalog_sha256=EXPECTED,pin_counts=counts,records=[],verified_candidates=[],
                balanced_moduli_at_fixed_width=balanced,max_width=max_width,defer_unknown=defer_unknown)
    for r in decoders:
        if time.monotonic()>=deadline:complete=False;break
        decoder=dict(r['decoder'],target=1,modulus=r['modulus'],variables=r['variables']);labels=word_labels(decoder)
        for axes,bits,seed,size in common_sections(labels,decoder['variables']):
            counts[f'pins_{len(axes)}']+=1
            counts[f'm{r["modulus"]}_pins_{len(axes)}']+=1
            child,selected=shrink(decoder,axes,bits,seed);key=feasibility_key(child)
            if key in seen:counts['equivalent_decoder']+=1;continue
            seen.add(key);portfolio.append((child['variables'],size,child,selected,r['direction'],r['pivot']))
    report.update(complete_arithmetic_census=complete,distinct_pinned_decoders=len(portfolio),
                  distinct_width_counts=dict(Counter(f'm{p[2]["modulus"]}_v{p[0]}' for p in portfolio)))
    atomic_json(output,report)
    print('PIN_CENSUS',complete,dict(counts),len(portfolio),flush=True)
    for _,size,child,selected,d,p in scheduled(portfolio,balanced):
        if time.monotonic()>=deadline:break
        if child['auxiliary_bits'] or child['variables']>max_width:continue
        result=search(child,selected,seconds=min(per_case,max(.05,deadline-time.monotonic())),max_charts=max_charts,
                      seed_limit=20000,defer_unknown=defer_unknown)
        report['records'].append(dict(child,original_xor_direction=d,original_xor_pivot=p,arithmetic_valid_words_before_search=size,**result))
        print('PIN_FIBERS',child['modulus'],child['variables'],child['pinned_coordinates'],result['status'],result.get('charts'),flush=True)
        if result['status']=='integer_verified_separator':
            child.update(coefficients=list(result['coefficients']),construction_type='pinned_high_orbit_fibers')
            child['verification'],child['independent_scalar_audit']=audit(child)
            leaf=parents.get(child['modulus']) or compile_shared_inverse_leaf(child['modulus'])
            if shared_leaf_rank(child)<shared_leaf_rank(leaf):
                path=output.parent/'verified_pin_gain.json';atomic_json(path,child)
                report['verified_candidates'].append(dict(path=path.name,variables=child['variables'],metrics=metrics(child)))
                break
        atomic_json(output,report)
    validate_current_catalog();report.update(status='completed_bounded_run',seconds=time.monotonic()-start);atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--source',type=Path)
    g.add_argument('--direct-moduli',type=int,nargs='+',default=[]);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=80);p.add_argument('--per-case',type=float,default=5)
    p.add_argument('--balanced',action='store_true');p.add_argument('--defer-unknown',type=int,default=0)
    p.add_argument('--max-width',type=int,choices=range(2,19),default=18);p.add_argument('--max-charts',type=int,default=160)
    a=p.parse_args();run(a.source.resolve() if a.source else None,a.output.resolve(),a.seconds,a.per_case,a.direct_moduli,
                         balanced=a.balanced,defer_unknown=a.defer_unknown,max_width=a.max_width,max_charts=a.max_charts)
