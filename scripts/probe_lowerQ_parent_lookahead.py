"""Look ahead from the preserved43-port/Q7parent instead of greedy42-port/Q8."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import load,EXPECTED,CURRENT_FP,ORIGIN_EPOCH
from scripts.probe_subspace_pair_count_master import materialize
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.streamed_count_context import prepare_leaf,summarize,StreamedCountRangeOracle
from compiler.one_new_count_geometry import _geometry,_solve_prepared
from compiler.canonical_count_pair_geometry import solve as canonical
from compiler.fixed_pair_count_geometry import solve as count_solve,solve_four_pairs
from compiler.current_care_technology import pack
from compiler.count_cell_mixed_cover import count_distances
from compiler.certified_cell_gauge import gauged_lift
from compiler.general_count_dyadic_lift import construct as reconstruct_raw
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics

VARIANT_FP='a8b8016cb5e54f345d9f293fec12851f6fe73b87644541a309cfd20ad4d6b180'
PARENT_FP='383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6'
VARIANT_GAUGE=207103852704


def validate_variant(leaf,parent_fingerprint):
    proof=leaf.get('affine_port_lift',{})
    if (inverse_leaf_fingerprint(leaf)!=VARIANT_FP or leaf['variables']!=43 or leaf['modulus']!=32768
            or parent_fingerprint!=PARENT_FP or inverse_leaf_fingerprint(proof.get('parent',{}))!=PARENT_FP
            or proof.get('format')!='cryptoqubo.general-integer-count-dyadic-lift-proof.v1'
            or len(proof.get('forms',[]))!=7 or proof.get('coordinate_complement',0)!=VARIANT_GAUGE
            or proof.get('post_transforms')):
        raise ValueError('reviewed43-portvariant and SAME35-portparent required')
    return True


def raw_variant(leaf):
    """Undo the reviewed Boolean gauge; no parent coordinate is guessed."""
    validate_variant(leaf,PARENT_FP)
    point=gauged_lift(leaf,VARIANT_GAUGE)
    proof=point['affine_port_lift']
    expected=reconstruct_raw(proof['parent'],proof['forms'],proof['phase'])
    if (proof.get('coordinate_complement',0) or
            inverse_leaf_fingerprint(point)!=inverse_leaf_fingerprint(expected)):
        raise ValueError('reviewed gauge did not recover the actual parent embedding')
    return point


def run(output):
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG)!=EXPECTED or sum(int(s.get('tests',0)) for s in suites)<7
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh variant/source/streamed-proof controls required')
    started=time.monotonic();state=load();variant=compile_shared_inverse_leaf(32768,coefficient_cap=7)
    validate_variant(variant,inverse_leaf_fingerprint(state['leaf']['affine_port_lift']['parent']))
    published_variant=variant
    variant=raw_variant(variant)
    old=state['n'];state=dict(state,leaf=variant)
    c=prepare_leaf(variant);n=variant['variables']
    forms=[[*f['form'],*([0]*(n-old))] for f in state['fields']]
    extra_path=ROOT/'research_results/compact_campaign_20261001/round2342/finite.json'
    extra=json.loads(extra_path.read_bytes())
    if extra['source_catalog_sha256']!=ORIGIN_EPOCH or extra['source_fingerprint']!=CURRENT_FP:
        raise ValueError('two same-parent inherited count forms lost binding')
    for r in extra['range_queries']:
        if r['result']['form'] is not None:forms.append([*r['result']['form'],*([0]*(n-old))])
    summary=summarize(c,forms);nonzero={}
    for f in forms:
        code=c['affine'].reduce(pack((c['A']@np.asarray(f,dtype=np.int64))//2))[0]
        if code:nonzero.setdefault(code,f)
    bank=list(nonzero.values())
    g=_geometry(c['B'],c['carry'],bank,6,new_outputs=1,native_equations=True,at_most=True,
        maximum_rows=16384,maximum_inputs=48)
    if g['status']!='one_new_count_quadratic_signature_prepared':raise ValueError('variant next carry lost quadratic eligibility')
    report=dict(status='preserved_lowerQ_parent_lookahead_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=inverse_leaf_fingerprint(variant),published_variant_fingerprint=VARIANT_FP,
        published_variant_metrics=metrics(published_variant),search_coordinate_gauge_removed=VARIANT_GAUGE,
        primary_frontier_fingerprint=CURRENT_FP,unchanged35_parent_fingerprint=PARENT_FP,
        preparation=summary,quadratic_care_rank=g['quadratic_care_rank'],direct_old_bank=None,cases=[],
        useful_candidate=None,catalog_mutated=False,
        scope='FreshCOMPLETE43-portQ7variantchart,not42-portprimary. Primaryandvariantshareverified35-portancestor. '
              'OldbankreuseisFULLinteger-replayed;newcountstateschargedandtypedproofrequired. Notanall-widthrecurrence.')
    def save(point):
        child=materialize(state,c,point);path=output.parent/'private65536.json';atomic_json(path,child)
        report['useful_candidate']=dict(path=path.relative_to(ROOT).as_posix(),variables=child['variables'],
            fingerprint=inverse_leaf_fingerprint(child),metrics=metrics(child),
            fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
    space=BinarySpan(tuple(g['old']));basis=[v[0] for _,v in sorted(space.basis.items())];frame=BinarySpan(tuple(basis))
    rem,target=frame.reduce(g['wanted'])
    report['direct_old_bank']=dict(rank=len(basis),target_inside=not rem)
    if not rem and len(basis)<=18:
        dist,words=count_distances([frame.reduce(v)[1] for v in g['old']],len(basis))
        cost=int(dist[target]);report['direct_old_bank']['minimum_count_outputs']=cost
        if 1<=cost<=8:
            word=int(words[target]);save(dict(count_forms=[f for i,f in enumerate(g['forms']) if word >> i & 1]))
    atomic_json(output,report)
    print('VARIANT_LOOKAHEAD_PROFILE',n,g['quadratic_care_rank'],report['direct_old_bank'],flush=True)
    if not report['useful_candidate']:
        root_masks=[sum((v%2) << i for i,v in enumerate(f[1:])) for f in variant['affine_port_lift']['forms']]
        heads=[1 << (old+i) for i in range(len(root_masks))]
        candidates=[*[h^m for h,m in zip(heads,root_masks)],*[heads[0]^h for h in heads[1:]]]
        raw=BinarySpan(tuple(candidates));U=[v[0] for _,v in sorted(raw.basis.items())]
        if len(U)>13 or any(u.bit_count()%2 for u in U):raise ValueError('explicit seven-state difference profile exceeded')
        report['actual_variant_difference_basis']=U
        package=ROOT/'tool_envs/cryptominisat_20261026'
        with StreamedCountRangeOracle(c['problem']) as oracle:
            for new,retained,seconds in ((1,6,12),(2,6,15),(3,5,18)):
                fresh=_geometry(c['B'],c['carry'],bank,retained,new_outputs=new,native_equations=True,at_most=True,
                    maximum_rows=16384,maximum_inputs=48)
                result=_solve_prepared(c['problem'],fresh,seconds=seconds,range_seconds=3,
                    backend='native_xor',native_package=package,flatten_native_equations=True,range_oracle=oracle)
                report['cases'].append(dict(kind='unrestricted_new_counts',new=new,retained=retained,result=result))
                atomic_json(output,report)
                print('VARIANT_NEW_COUNTS',new,retained,result['status'],len(result['attempts']),flush=True)
                if result['point'] is not None:save(result['point']);break
            if not report['useful_candidate']:
                for rank,retained,zero in ((3,2,False),(4,0,False),(3,0,True)):
                    result=canonical(g,U,rank=rank,retained=retained,zero_sum=zero,package=package,seconds=15)
                    row=dict(kind='actual_cost_canonical_pairs',rank=rank,retained=retained,zero_sum=zero,result=result,integer_result=None)
                    report['cases'].append(row);atomic_json(output,report)
                    print('VARIANT_CANONICAL_PAIRS',rank,zero,result['status'],flush=True)
                    if result['point'] is None:continue
                    ds=result['point']['differences']
                    if len(ds)==4:fitted=solve_four_pairs(g,c['problem'],ds,package,seconds=15,range_oracle=oracle)
                    elif ds:fitted=count_solve(g,c['problem'],ds,package,retained=8-2*len(ds),seconds=15,range_oracle=oracle)
                    else:fitted=dict(point=dict(count_forms=[g['forms'][i] for i in result['point']['selected_old_indices']]),status='verified_known_bank_cover',attempts=[])
                    row['integer_result']=fitted;atomic_json(output,report)
                    if fitted['point'] is not None:save(fitted['point']);break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'preserved_parent_variant_no_verified_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after']!=EXPECTED:raise ValueError('private variant lookahead changed catalog')
    atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
