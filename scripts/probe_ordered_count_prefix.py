"""One charged known prefix, then new counts allowed to USE that prefix."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
from contextlib import ExitStack
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.probe_subspace_pair_count_master import materialize
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from compiler.streamed_prefix_context import prepare,PrefixCountRangeOracle
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from compiler.current_care_technology import pack
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,metrics,inverse_leaf_fingerprint


def network_point(context,prefix_context,prefix,point):
    """Replay and charge the whole ordered identity; this is NOT yet a leaf."""
    groups={};A=prefix_context['A']
    for raw in point['count_forms']:
        f=list(raw);values=A@np.asarray(f,dtype=np.int64)
        if np.any((values<0)|(values>3)):raise ValueError('ordered suffix lost complete integer range')
        label=prefix_context['affine'].reduce(pack(values//2))[0]
        if label:groups.setdefault(label,[]).append(f)
    score=lambda f:(max(map(abs,f)),sum(map(abs,f)),tuple(f))
    fs=[min(v,key=score) for v in groups.values() if len(v)%2]
    truth=prefix_context['carry']
    for f in fs:truth^=pack((A@np.asarray(f,dtype=np.int64))//2)
    rem,code=prefix_context['affine'].reduce(truth)
    old=context['B'].shape[1]
    if rem or not 1+len(fs)<=8:raise ValueError('ordered carry or charged-state budget failed')
    phase=[code >> i&1 for i in range(old+2)]
    if not any(f[-1] for f in fs):
        parallel=[f[:-1] for f in fs]
        if phase[-1]:parallel.insert(0,list(prefix))
        return dict(kind='actually_parallel_after_exact_dependency_check',count_forms=parallel,
            charged_count_outputs=len(parallel),prefix_needed=False)
    blocks=[dict(form=list(prefix),weights=[2])]
    for j,f in enumerate(fs):blocks.append(dict(form=[*f,*([0]*j)],weights=[2]))
    return dict(kind='FULL_CARE_ordered_count_identity_NEEDS_sequential_QUBO_certificate',
        blocks=blocks,phase=phase[:-1],head_modes=['carry' if phase[-1] else 'orbit',*['carry']*len(fs)],
        prefix_form=list(prefix),suffix_forms=fs,charged_count_outputs=1+len(fs),
        prefix_needed=True,prefix_reused_by_suffix=True,full_integer_ranges_and_carry_replayed=True,
        orbit_twisted_internal_state_count=int(not phase[-1]),
        explicit_physical_state_cost_includes_prefix=True)


def run(output,*,higher_suffix=False):
    import gurobipy as gp
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<7
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and exact prefix/interpolation controls required')
    started=time.monotonic();state,c,g,directions,baseline=load_source();n=g['n']
    bank_path=ROOT/'research_results/compact_campaign_20261001/round2376/cell_cover.json'
    saved=json.loads(bank_path.read_bytes())
    if saved['source_catalog_sha256']!=EXPECTED or saved['source_fingerprint']!=CURRENT_FP:
        raise ValueError('known characteristic-prefix bank lost source binding')
    forms={}
    for f,origin in [*[(f,'old_integer_count') for f in g['forms']],
                     *[(r['form'],'physical_characteristic_MAJ') for r in saved['characteristic_local_majorities']]]:
        f=list(f);values=c['A']@np.asarray(f,dtype=np.int64)
        if np.any((values<0)|(values>3)):raise ValueError('known prefix not valid on original complete care')
        label=c['affine'].reduce(pack(values//2))[0]
        if label and label not in forms:forms[label]=dict(form=f,origin=origin)
    portfolio=sorted(forms.values(),key=lambda r:(max(map(abs,r['form'])),sum(map(abs,r['form'])),r['form']))
    if len(portfolio)!=34:raise ValueError('expected34distinctnonaffineverifiedprefixfunctions')
    base_forms=[[*r['form'],0] for r in portfolio]
    if higher_suffix:
        previous=json.loads((ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json').read_bytes())
        if (previous['source_catalog_sha256']!=EXPECTED or previous['source_fingerprint']!=CURRENT_FP
                or not previous['complete_one_new_prefix_scan'] or not previous['complete_two_new_portfolio']
                or previous['ordered_count_identity'] is not None):
            raise ValueError('deeper ordered suffix requires the completed unclosed1/2-new baseline')
    report=dict(status='ordered_prefix_discovery_running',source_catalog_sha256=EXPECTED,source_fingerprint=CURRENT_FP,
        preparation=baseline['preparation'],prefix_bank_sha256=sha(bank_path),prefix_functions_declared=len(portfolio),
        cases=[],complete_one_new_prefix_scan=False,complete_two_new_portfolio=False,
        ordered_count_identity=None,useful_candidate=None,catalog_mutated=False,
        scope='Known34complete-careprefixfunctions;oneNEW+<=6known suffixcounts,then8selectedtwoNEW+<=5. '
              'PrefixisonePHYSICALstate,notfree. OrderedidentityisnotQUBOuntilsequentialcertificate;'
              'noall-circuitoruniformclaim.')
    if higher_suffix:
        report.update(scope='Known34complete-careprefixes+3NEW+<=4knownsuffixcounts;'
            'then8diverseprefixes+4NEW+<=3knownsuffixcounts. Totalprefix+suffix<=8. '
            'AllnewintegerformsMAYreadthechargedprefix. Notallcircuitsorallprefixfunctions.',
            completed_1_2_new_baseline_sha256=sha(ROOT/'research_results/compact_campaign_20261001/round2400/ordered_prefix.json'))
        report['complete_three_new_prefix_scan']=report.pop('complete_one_new_prefix_scan')
        report['complete_four_new_portfolio']=report.pop('complete_two_new_portfolio')
    atomic_json(output,report)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1}) as env:
        def examine(index,new,budget):
            prefix=portfolio[index]['form'];p=prepare(c,prefix)
            actual=_geometry(p['B'],p['carry'],base_forms,7-new,new_outputs=new,
                native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
            D=p['problem']['denominator']
            row=dict(prefix_index=index,prefix_form=prefix,origin=portfolio[index]['origin'],
                new_count_outputs=new,retained_limit=7-new,prefix_charged_separately=True,
                exact_minor_denominator=D,geometry_rank=actual.get('quadratic_care_rank'),result=None)
            report['cases'].append(row)
            with ExitStack() as stack:
                oracle=None
                if D in (1,2,4,8,16) and np.max(np.abs(p['problem']['C']),initial=0)<=100000:
                    oracle=stack.enter_context(PrefixCountRangeOracle(p['problem']))
                row['range_backend']='symbolic_exact_minor' if oracle is not None else 'general_integer_exact_minor'
                try:
                    result=_solve_prepared(p['problem'],actual,env,seconds=budget,range_seconds=3,
                        backend='native_xor',native_package=ROOT/'tool_envs/cryptominisat_20261026',
                        flatten_native_equations=True,range_oracle=oracle)
                except ValueError as error:
                    if 'RAM guard' not in str(error):raise
                    row['result']=dict(status='ordered_range_size_guard_NOT_exclusion',point=None,attempts=[],error=str(error))
                    atomic_json(output,report);return False
            row['result']=result;atomic_json(output,report)
            print('ORDERED_PREFIX',index,new,D,result['status'],len(result['attempts']),flush=True)
            if result['point'] is None:return False
            point=network_point(c,p,prefix,result['point']);report['ordered_count_identity']=point
            if point['kind']=='actually_parallel_after_exact_dependency_check':
                child=materialize(state,c,point);path=output.parent/'private65536.json';atomic_json(path,child)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                    fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
            else:
                from compiler.streamed_sequential_count_lift import construct,attach
                from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate
                atomic_json(output.parent/'ordered_identity.json',dict(source_fingerprint=CURRENT_FP,**point))
                child=attach(state['leaf'],construct(state['leaf'],point['blocks'],point['phase'],point['head_modes']))
                child['verification']=verify_shared_leaf_certificate(child)
                path=output.parent/'private65536.json';atomic_json(path,child)
                report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
                    fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
                    actual_ordered_prefix_reused=True,charged_count_outputs=point['charged_count_outputs'],
                    orbit_twisted_internal_state_count=point['orbit_twisted_internal_state_count'],
                    fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
            atomic_json(output,report);return True
        first=time.monotonic()
        for i in range(len(portfolio)):
            if time.monotonic()-first>120:break
            if examine(i,3 if higher_suffix else 1,3):break
        else:report['complete_three_new_prefix_scan' if higher_suffix else 'complete_one_new_prefix_scan']=True
        if report['ordered_count_identity'] is None:
            # Diversify between original count roots and new physical-majority
            # prefixes before spending more time on one identical template.
            selected=[]
            for origin in ('physical_characteristic_MAJ','old_integer_count'):
                values=[i for i,r in enumerate(portfolio) if r['origin']==origin]
                selected.extend(values[:4])
            second=time.monotonic()
            for i in selected:
                if time.monotonic()-second>80:break
                if examine(i,4 if higher_suffix else 2,8):break
            else:report['complete_four_new_portfolio' if higher_suffix else 'complete_two_new_portfolio']=True
    report.update(status='verified_private65536_NEEDS_independent_admission' if report['useful_candidate'] else
        'FULL_CARE_ordered_identity_NEEDS_compiler_and_independent_admission' if report['ordered_count_identity'] else
        'ordered_prefix_no_verified_identity_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('ordered prefix discovery changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--higher-suffix',action='store_true')
    args=p.parse_args()
    run(args.output.resolve(),higher_suffix=args.higher_suffix)
