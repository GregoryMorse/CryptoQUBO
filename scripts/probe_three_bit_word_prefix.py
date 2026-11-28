"""Signed three-parent word counts, cheap coverage first, ordered suffix next."""
from pathlib import Path
from itertools import combinations
from contextlib import ExitStack
import argparse
import heapq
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
from scripts.probe_counter_ordered_prefix import half_table,cover
from compiler.current_care_technology import pack
from compiler.streamed_word_prefix import prepare,normalize,WordPrefixRangeOracle
from compiler.streamed_sequential_count_lift import construct_word,attach
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,verify_shared_leaf_certificate,metrics,inverse_leaf_fingerprint


def direct_identity(context,form,heads,mode,forms,selected):
    """Direct positives do NOT require an independent augmented minor."""
    A=context['A'];truth=context['carry']
    S=A@np.asarray(form,dtype=np.int64)
    if np.any((S<0)|(S>15)) or heads!=[pack((S >> j)&1) for j in (1,2,3)]:
        raise ValueError('direct word lost literal integer range/heads')
    for j,head in enumerate(heads):
        if mode >> j&1:truth^=head
    chosen=[f for i,f in enumerate(forms) if selected >> i&1]
    for f in chosen:
        T=A@np.asarray(f,dtype=np.int64)
        if np.any((T<0)|(T>3)):raise ValueError('direct retained count lost full integer range')
        truth^=pack(T//2)
    rem,code=context['affine'].reduce(truth)
    if rem or len(chosen)>5:raise ValueError('direct word failed affine carry or charged-state bound')
    return dict(blocks=[dict(form=list(form),weights=[2,4,8]),
        *(dict(form=[*f,*([0]*(3+j))],weights=[2]) for j,f in enumerate(chosen))],
        phase=[code >> i&1 for i in range(A.shape[1])],
        head_modes=['carry' if mode >> j&1 else 'orbit' for j in range(3)]+['carry']*len(chosen),
        charged_count_outputs=3+len(chosen),direct_graph_replayed=True,
        dependent_prefix_coordinates_allowed_for_direct_identity=True)


def run(output):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<20
            or any(int(s.get(k,0)) for s in suites for k in ('errors','failures','skipped'))):
        raise ValueError('fresh source and exact three-output word/ordered controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source()
    path=ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json'
    saved=json.loads(path.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP:
        raise ValueError('signed triple source bank lost epoch binding')
    bank={r['prefix_index']:dict(form=r['prefix_form'],origin=r['origin']) for r in saved['cases']}
    if set(bank)!=set(range(34)):raise ValueError('complete34count source provenance required')
    forms=[bank[i]['form'] for i in range(34)];A=c['A'];values=A@np.asarray(forms,dtype=np.int64).T
    if np.any((values<0)|(values>3)):raise ValueError('original count bank integer replay failed')
    old=[c['affine'].reduce(pack(S//2))[0] for S in values.T]
    rawspace=BinarySpan(tuple(old));frame=BinarySpan(tuple(v[0] for _,v in sorted(rawspace.basis.items())))
    generators=[frame.reduce(v)[1] for v in old];table=half_table(generators);cover_cache={}
    target_rem,target_code=frame.reduce(c['affine'].reduce(c['carry'])[0])
    report=dict(status='three_bit_word_prefix_screen_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,baseline_sha256=sha(path),preparation=baseline['preparation'],
        grammar='THREEdistinctold0..3counts;firstunreflectedWLOG,otherstwoindependentlyreflected;offset0..6;S<->15-Scanonical.',
        grammar_raw_cases=5984*4*7,distinct_forms_tested=0,affine_dependent_suffix_profiles_skipped=0,
        direct_scan_complete=False,direct_target_in_word_plus_old_span=0,distinct_old_cover_queries=0,
        shortlist=[],suffix_cases=[],complete_suffix_portfolio=False,useful_candidate=None,catalog_mutated=False,
        scope='FiniteSIGNEDthree-parentwordgrammar,notall0..15countsorallQUBOs. '
              'Directcoverscharge3wordbits+<=5oldcounts,includingDEPENDENTprefixes. '
              'Onlyindependentwordprofilescanuseunknownsuffixfitting. Allpositivesneedtypedproofandindependentadmission.')
    atomic_json(output,report)
    def save(identity):
        child=attach(state['leaf'],construct_word(state['leaf'],identity['blocks'],identity['phase'],identity['head_modes']))
        child['verification']=verify_shared_leaf_certificate(child)
        atomic_json(output.parent/'ordered_identity.json',dict(source_fingerprint=CURRENT_FP,**identity))
        candidate=output.parent/'private65536.json';atomic_json(candidate,child)
        report['useful_candidate']=dict(path=candidate.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            charged_count_outputs=identity['charged_count_outputs'],fresh_typed_complete_unit_certificate_replayed=True,
            independent_admission_STILL_required=True)
        atomic_json(output,report)
    triples=sorted(combinations(range(34),3),key=lambda ij:(-sum(bank[i]['origin']=='physical_characteristic_MAJ' for i in ij),ij))
    seen=set();best=[];cheap={i:[] for i in range(4)};counter=0;scan=time.monotonic()
    for indices in triples:
        if time.monotonic()-scan>125 or report['useful_candidate']:break
        for reflection in range(4):
            parts=[forms[indices[0]],*[([3-forms[i][0],*[-v for v in forms[i][1:]]]
                if reflection >> j&1 else forms[i]) for j,i in enumerate(indices[1:])]]
            total=[sum(v) for v in zip(*parts)]
            raw=values[:,indices[0]].copy()
            for j,i in enumerate(indices[1:]):raw+=3-values[:,i] if reflection >> j&1 else values[:,i]
            for offset in range(7):
                f=total.copy();f[0]+=offset
                canonical=min(tuple(f),(15-f[0],*[-v for v in f[1:]]))
                if canonical in seen:continue
                seen.add(canonical)
                S=raw+offset if canonical==tuple(f) else 15-raw-offset
                heads=[pack((S >> j)&1) for j in (1,2,3)]
                reduced=[c['affine'].reduce(v)[0] for v in heads]
                words=[frame.reduce(v) for v in reduced]
                report['distinct_forms_tested']+=1
                distance=16385
                for mode in range(8):
                    rem=target_rem;code=target_code
                    for j,(r,w) in enumerate(words):
                        if mode >> j&1:rem^=r;code^=w
                    distance=min(distance,rem.bit_count())
                    if rem:continue
                    report['direct_target_in_word_plus_old_span']+=1
                    if code not in cover_cache:cover_cache[code]=cover(table,code)
                    selection=cover_cache[code]
                    if selection is not None and selection.bit_count()<=5:
                        save(direct_identity(c,list(canonical),heads,mode,forms,selection));break
                if report['useful_candidate']:break
                if len(BinarySpan(tuple(reduced)).basis)!=3:
                    report['affine_dependent_suffix_profiles_skipped']+=1;continue
                entry=dict(form=list(canonical),parents=list(indices),reflection=reflection,offset=offset,
                    physical_MAJ_parents=sum(bank[i]['origin']=='physical_characteristic_MAJ' for i in indices),
                    residual_Hamming_heuristic_NOT_lower_bound=distance)
                score=(distance,sum(map(abs,canonical)),canonical);counter+=1
                item=((-score[0],-score[1]),counter,entry)
                if len(best)<24:heapq.heappush(best,item)
                elif item[0]>best[0][0]:heapq.heapreplace(best,item)
                bucket=cheap[entry['physical_MAJ_parents']]
                bucket.append(entry);bucket.sort(key=lambda r:(sum(map(abs,r['form'])),r['form']));del bucket[4:]
            if report['useful_candidate']:break
        if report['distinct_forms_tested']%1000<28:
            print('WORD_SCAN',report['distinct_forms_tested'],time.monotonic()-scan,flush=True)
    else:report['direct_scan_complete']=True
    report['distinct_old_cover_queries']=len(cover_cache)
    selected={tuple(r['form']):r for _,_,r in best}
    selected.update({tuple(r['form']):r for bucket in cheap.values() for r in bucket})
    portfolio=sorted(selected.values(),key=lambda r:(r['residual_Hamming_heuristic_NOT_lower_bound'],sum(map(abs,r['form'])),r['form']))[:32]
    report['shortlist']=portfolio;atomic_json(output,report)
    print('WORD_DIRECT',report['distinct_forms_tested'],report['direct_scan_complete'],len(portfolio),flush=True)
    if report['useful_candidate'] is None:
        fit_started=time.monotonic()
        with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
            for new,limit,budget in ((1,24,2),(2,12,3),(3,4,5)):
                for entry in portfolio[:limit]:
                    if time.monotonic()-fit_started>100:break
                    p=prepare(c,entry['form']);D=p['problem']['denominator']
                    geometry=_geometry(p['B'],p['carry'],[[*f,0,0,0] for f in forms],5-new,
                        new_outputs=new,native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
                    row=dict(word=entry,new_count_outputs=new,retained_limit=5-new,charged_prefix_outputs=3,
                        exact_minor_denominator=D,geometry_rank=geometry.get('quadratic_care_rank'),result=None)
                    report['suffix_cases'].append(row)
                    with ExitStack() as stack:
                        oracle=None
                        if D in (1,2,4,8,16) and np.max(np.abs(p['problem']['C']),initial=0)<=100000:
                            oracle=stack.enter_context(WordPrefixRangeOracle(p['problem']))
                        try:
                            result=_solve_prepared(p['problem'],geometry,env,seconds=budget,range_seconds=2,
                                backend='native_xor',native_package=ROOT/'tool_envs/cryptominisat_20261026',
                                flatten_native_equations=True,range_oracle=oracle)
                        except ValueError as error:
                            if 'RAM guard' not in str(error):raise
                            result=dict(status='word_range_size_guard_NOT_exclusion',point=None,attempts=[],error=str(error))
                    row['result']=result;atomic_json(output,report)
                    print('WORD_SUFFIX',entry['parents'],new,D,result['status'],len(result['attempts']),flush=True)
                    if result['point'] is not None:save(normalize(c,p,entry['form'],result['point']));break
                if report['useful_candidate'] or time.monotonic()-fit_started>100:break
            else:report['complete_suffix_portfolio']=True
    report.update(status='VERIFIED_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'three_bit_word_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('word experiment changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
