"""Bounded simultaneous synthesis in exact dual-selected difference subspaces."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_streamed_paired_span import load_source
from scripts.refreshed_count_source import EXPECTED,CURRENT_FP,ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.paired_count_span import difference_envelope
from compiler.subspace_pair_count_master import solve
from compiler.streamed_count_context import StreamedCountRangeOracle
from compiler.streamed_count_dyadic_lift import construct,attach
from compiler.current_care_technology import pack
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,inverse_leaf_fingerprint,metrics,verify_shared_leaf_certificate


def materialize(state,c,point):
    # Equal high-bit cosets cancel in pairs; affine high bits are already
    # free phase. Never retain a physical output for either redundancy.
    groups = {}
    for f in point['count_forms']:
        S = c['A']@np.asarray(f,dtype=np.int64)
        if np.any((S < 0)|(S > 3)):
            raise ValueError('synthesized count failed independent original-care range')
        code = c['affine'].reduce(pack(S//2))[0]
        if code:
            groups.setdefault(code,[]).append(f)
    score = lambda f:(max(map(abs,f)),sum(map(abs,f)),tuple(f))
    forms = [min(v,key=score) for v in groups.values() if len(v)%2]
    truth = c['carry']
    for f in forms:
        truth ^= pack((c['A']@np.asarray(f,dtype=np.int64))//2)
    rem,phase = c['affine'].reduce(truth)
    if rem or not 1 <= len(forms) <= 8:
        raise ValueError('charged-state normalization lost carry or streamed output budget')
    child = attach(state['leaf'],construct(state['leaf'],forms,[phase >> i & 1 for i in range(c['B'].shape[1]+1)]))
    proof = verify_shared_leaf_certificate(child)
    child.update(verification=proof,metrics=metrics(child))
    return child


def run(output, *, odd_branch=False):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests',0)) for s in suites) < 20
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh source and all native/CNF/range/portable controls required')
    started = time.monotonic()
    state,c,g,_,baseline = load_source()
    path = ROOT/'research_results/compact_campaign_20261001/round2356/directions.json'
    receipt = json.loads(path.read_bytes())
    if (receipt['source_fingerprint'] != CURRENT_FP or receipt['source_catalog_sha256'] != ORIGIN_EPOCH
            or receipt['compact_quadratic_geometry'] != dict(width=g['n'],q=g['q'],old=g['old'],wanted=g['wanted'],forms=[list(f) for f in g['forms']])):
        raise ValueError('dual-selected directions differ from fresh original complete-care geometry')
    basis = receipt['direction_enrichment']['source_envelope']['difference_space_basis']
    U = BinarySpan(tuple(basis))
    classes = {}
    for row in sorted(receipt['direction_enrichment']['inside_extensions'],key=lambda r:(r['expanded_envelope_rank'],r['direction'])):
        signature = U.reduce(row['direction'])[0]
        if not signature:
            raise ValueError('a supposed outside extension was already in U')
        classes.setdefault(signature,row)
    selected = list(classes.values())[:3]
    report = dict(status='dual_selected_subspace_pair_master_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,direction_receipt_sha256=sha(path),preparation=baseline['preparation'],
        necessary_inside_extensions=len(receipt['direction_enrichment']['inside_extensions']),
        distinct_augmented_difference_subspaces=len(classes),selected_subspaces=selected,
        all_differences_simultaneous_NOT_enumerated=True,cases=[],useful_candidate=None,catalog_mutated=False,
        scope='All4/6/8pairedcountmaskswhosepairdifferenceslieinoneSELECTED12Dspace,oldcardinalitycharged. Integer0..3range/carryandtypedproofmandatory. NotallQUBOsorallphysicalparities.')
    if odd_branch:
        report['scope'] = ('OneFREEoddunpairedmaskplus4/6pairedmaskswithdifferencesin11/12Dspaces. '
            'Thepaired-envelopeobstructiondoesNOTboundthisoddbranch. Integer0..3range/fullcarryandtypedproofmandatory. '
            'Restored-bank1..3newmaskcasesareunrestrictedfull42bitgeometry. NotallQUBOsoreven-unpairedfamilies.')
    atomic_json(output,report)
    package = ROOT/'tool_envs/cryptominisat_20261026'
    with StreamedCountRangeOracle(c['problem']) as oracle:
        if odd_branch:
            # These exact geometry cases have NOT been run with the two
            # newly restored old-count cosets; do not silently omit them.
            from compiler.one_new_count_geometry import _geometry,_solve_prepared
            for new,retained in ((1,6),(2,5),(3,4)):
                fresh = _geometry(c['B'],c['carry'],g['forms'],retained,new_outputs=new,
                    native_equations=True,at_most=True,maximum_rows=16384,maximum_inputs=48)
                result = _solve_prepared(c['problem'],fresh,seconds=8,range_seconds=3,backend='native_xor',
                    native_package=package,flatten_native_equations=True,range_oracle=oracle)
                report['cases'].append(dict(origin='restored121_form_bank',new_count_outputs=new,
                    retained_limit=retained,synthesis=result))
                atomic_json(output,report)
                print('RESTORED_BANK',new,retained,result['status'],len(result['attempts']),flush=True)
                if result['point'] is not None:
                    child = materialize(state,c,result['point'])
                    candidate = output.parent/'private65536.json'
                    atomic_json(candidate,child)
                    report['useful_candidate'] = dict(path=candidate.relative_to(ROOT).as_posix(),
                        fingerprint=inverse_leaf_fingerprint(child),variables=child['variables'],metrics=metrics(child),
                        fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                    break
            selected = [dict(direction=0,axes=[],expanded_envelope_rank=296),*selected[:2]]
        for row in ([] if report['useful_candidate'] else selected):
            enriched = [*basis,*([row['direction']] if row['direction'] else [])]
            replay = difference_envelope(g['q'],g['n'],g['old'],g['wanted'],enriched)
            if not odd_branch and not replay['status'].startswith('target_IN'):
                raise ValueError('selected subspace lost exact target envelope witness')
            cases = ((2,1,12),(2,2,12),(3,0,16),(3,1,16)) if odd_branch else (
                     (2,2,12),(3,0,12),(2,3,12),(3,1,12),(4,0,16))
            for pairs,retained,seconds in cases:
                result = solve(g,c['problem'],enriched,package,pairs=pairs,retained=retained,
                    seconds=seconds,range_oracle=oracle,required_coordinate=None if odd_branch else len(basis),
                    unpaired=int(odd_branch))
                report['cases'].append(dict(direction=row['direction'],axes=row['axes'],pairs=pairs,
                    odd_unpaired=int(odd_branch),retained_limit=retained,new_count_outputs=2*pairs+int(odd_branch),
                    total_count_output_limit=2*pairs+retained+int(odd_branch),
                    synthesis=result))
                atomic_json(output,report)
                print('SUBSPACE_PAIR',row['direction'],pairs,retained,result['status'],len(result['attempts']),flush=True)
                if result['point'] is not None:
                    child = materialize(state,c,result['point'])
                    candidate = output.parent/'private65536.json'
                    atomic_json(candidate,child)
                    report['useful_candidate'] = dict(path=candidate.relative_to(ROOT).as_posix(),
                        fingerprint=inverse_leaf_fingerprint(child),variables=child['variables'],metrics=metrics(child),
                        fresh_typed_complete_unit_certificate_replayed=True,independent_admission_STILL_required=True)
                    break
            if report['useful_candidate']:
                break
    report.update(status='VERIFIED_private65536_leaf_NEEDS_independent_admission' if report['useful_candidate'] else
        'dual_selected_subspace_bounded_probe_NO_leaf_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('private subspace probe unexpectedly changed catalog')
    atomic_json(output,report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--odd-branch',action='store_true')
    args = p.parse_args()
    run(args.output.resolve(),odd_branch=args.odd_branch)
