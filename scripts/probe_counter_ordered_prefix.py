"""Two-output counter prefixes; complete cheap bank screen before synthesis."""
from pathlib import Path
from itertools import combinations
from contextlib import ExitStack
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from compiler.current_care_technology import pack
from compiler.streamed_counter_prefix import prepare,normalize,CounterPrefixRangeOracle
from compiler.streamed_sequential_count_lift import construct,attach
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf_certificate,metrics,inverse_leaf_fingerprint


def half_table(columns):
    if not 1<=len(columns)<=64 or any(type(c) is not int or c<=0 for c in columns):
        raise ValueError('bounded literal nonzero bank coordinates required')
    table={0:0}
    for size in (1,2,3):
        for group in combinations(range(len(columns)),size):
            value=mask=0
            for i in group:value^=columns[i];mask|=1 << i
            previous=table.get(value)
            if previous is None or (mask.bit_count(),mask)<(previous.bit_count(),previous):table[value]=mask
    return table


def cover(table,target):
    best=None
    for value,left in table.items():
        right=table.get(value^target)
        if right is None:continue
        word=left^right
        if best is None or (word.bit_count(),word)<(best.bit_count(),best):best=word
    return best


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<20
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source and exact counter/ordered controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    baseline_path=ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json'
    saved=json.loads(baseline_path.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP:
        raise ValueError('counter source bank lost epoch binding')
    bank={r['prefix_index']:dict(form=r['prefix_form'],origin=r['origin']) for r in saved['cases']}
    if set(bank)!=set(range(34)):raise ValueError('complete34count provenance required')
    forms=[bank[i]['form'] for i in range(34)];A=c['A']
    original=A@np.asarray(forms,dtype=np.int64).T
    if np.any((original<0)|(original>3)):raise ValueError('original bank integer range changed')
    old=[c['affine'].reduce(pack(S//2))[0] for S in original.T]
    rawspace=BinarySpan(tuple(old));basis=[v[0] for _,v in sorted(rawspace.basis.items())]
    frame=BinarySpan(tuple(basis));generators=[frame.reduce(v)[1] for v in old]
    table=half_table(generators);cache={}
    candidates={}
    for i,j in combinations(range(34),2):
        for reflected in (False,True):
            other=[3-forms[j][0],*[-v for v in forms[j][1:]]] if reflected else forms[j]
            for offset in (0,1):
                f=[a+b for a,b in zip(forms[i],other)];f[0]+=offset
                canonical=min(tuple(f),(7-f[0],*[-v for v in f[1:]]))
                candidates.setdefault(canonical,dict(form=list(canonical),parents=[i,j],
                    reflected=reflected,offset=offset,physical_MAJ_parents=sum(bank[t]['origin']=='physical_characteristic_MAJ' for t in (i,j))))
    portfolio=sorted(candidates.values(),key=lambda r:(-r['physical_MAJ_parents'],sum(map(abs,r['form'])),r['form']))
    report=dict(status='counter_prefix_complete_bank_screen_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,preparation=baseline['preparation'],baseline_sha256=sha(baseline_path),
        original_count_forms=34,distinct_counter_forms=len(portfolio),direct_screen_tested=0,
        affine_dependent_prefixes_skipped=0,complete_direct_screen=False,direct_candidates=[],
        suffix_cases=[],complete_one_new_selected_portfolio=False,complete_two_new_selected_portfolio=False,
        useful_candidate=None,catalog_mutated=False,
        scope='S=f_i+f_j+epsilon orf_i+(3-f_j)+epsilon,epsilon0/1,reflectioncanonicalized. '
              'TWOdigitsbit1/bit2arecharged. Direct<=6oldcountcoverexhaustiveforthisfinitebank; '
              'selectedone/twonewcountsMAYreadbothdigits. Notall0..7forms,circuitsorQUBOs.')
    atomic_json(output,report)
    def save(p,form,count_forms):
        point=normalize(c,p,form,dict(count_forms=count_forms))
        child=attach(state['leaf'],construct(state['leaf'],point['blocks'],point['phase'],point['head_modes']))
        child['verification']=verify_shared_leaf_certificate(child)
        atomic_json(output.parent/'ordered_identity.json',dict(source_fingerprint=CURRENT_FP,**point))
        path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),fingerprint=inverse_leaf_fingerprint(child),
            variables=child['variables'],metrics=metrics(child),charged_count_outputs=point['charged_count_outputs'],
            fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
        atomic_json(output,report)
    viable=[]
    for entry in portfolio:
        f=entry['form'];S=A@np.asarray(f,dtype=np.int64)
        if np.any((S<0)|(S>7)):raise ValueError('constructed counter lost its full0..7 range')
        heads=[pack((S >> j)&1) for j in (1,2)]
        reduced=[c['affine'].reduce(v)[0] for v in heads]
        report['direct_screen_tested']+=1
        if not all(reduced) or reduced[0]==reduced[1]:
            report['affine_dependent_prefixes_skipped']+=1;continue
        viable.append(entry)
        for mode in (0,1,2,3):
            target=c['carry']
            for i,v in enumerate(heads):
                if mode >> i&1:target^=v
            rem,wanted=frame.reduce(c['affine'].reduce(target)[0])
            if rem:continue
            if wanted not in cache:cache[wanted]=cover(table,wanted)
            word=cache[wanted]
            if word is None:continue
            selected=[[*f,0,0] for i,f in enumerate(forms) if word >> i&1]
            report['direct_candidates'].append(dict(counter=entry,mode=mode,selected_old_mask=word))
            save(prepare(c,entry['form']),entry['form'],selected);break
        if report['useful_candidate']:break
    else:report['complete_direct_screen']=True
    report['viable_independent_two_bit_counter_prefixes']=len(viable)
    atomic_json(output,report)
    print('COUNTER_DIRECT',report['direct_screen_tested'],len(viable),report['complete_direct_screen'],flush=True)
    if report['useful_candidate'] is None:
        # Fixed small, diverse portfolio. Do NOT claim allcounterforms receive
        # coefficient synthesis merely because the cheap directscreen is complete.
        selected=[]
        for score,limit in ((2,12),(1,16),(0,8)):
            selected.extend([r for r in viable if r['physical_MAJ_parents']==score][:limit])
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
            for new,budget,key in ((1,100,'complete_one_new_selected_portfolio'),(2,80,'complete_two_new_selected_portfolio')):
                scan=time.monotonic()
                for entry in selected:
                    if time.monotonic()-scan>budget:break
                    p=prepare(c,entry['form']);D=p['problem']['denominator']
                    actual=_geometry(p['B'],p['carry'],[[*f,0,0] for f in forms],6-new,new_outputs=new,
                        native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
                    row=dict(counter=entry,new_count_outputs=new,retained_limit=6-new,charged_prefix_outputs=2,
                        exact_minor_denominator=D,geometry_rank=actual.get('quadratic_care_rank'),result=None)
                    report['suffix_cases'].append(row)
                    with ExitStack() as stack:
                        oracle=None
                        if D in (1,2,4,8,16) and np.max(np.abs(p['problem']['C']),initial=0)<=100000:
                            oracle=stack.enter_context(CounterPrefixRangeOracle(p['problem']))
                        try:
                            result=_solve_prepared(p['problem'],actual,env,seconds=2 if new==1 else 3,range_seconds=2,
                                backend='native_xor',native_package=ROOT/'tool_envs/cryptominisat_20261026',
                                flatten_native_equations=True,range_oracle=oracle)
                        except ValueError as error:
                            if 'RAM guard' not in str(error):raise
                            result=dict(status='counter_range_size_guard_NOT_exclusion',point=None,attempts=[],error=str(error))
                    row['result']=result;atomic_json(output,report)
                    print('COUNTER_SUFFIX',entry['parents'],entry['offset'],new,D,result['status'],len(result['attempts']),flush=True)
                    if result['point'] is not None:save(p,entry['form'],result['point']['count_forms']);break
                else:report[key]=True
                if report['useful_candidate']:break
    report.update(status='VERIFIED_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'counter_prefix_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('counter experiment changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
