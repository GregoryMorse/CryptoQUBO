"""Cheap fixed-difference linear scout after the nonlinear master stalls."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.refreshed_count_source import load,EXPECTED,CURRENT_FP,ORIGIN_EPOCH
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.streamed_count_context import prepare_leaf,summarize
from compiler.one_new_count_geometry import _geometry
from compiler.paired_count_span import prepare,difference_envelope
from compiler.current_care_technology import pack
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def load_source():
    """Fresh, source-bound geometry shared by finite scouts; never a snapshot."""
    state = load()
    leaf = state['leaf']
    if leaf['affine_port_lift'].get('coordinate_complement',0) or leaf['affine_port_lift'].get('post_transforms'):
        raise ValueError('paired source requires reviewed direct coordinate embedding')
    c = prepare_leaf(leaf)
    old,n = state['n'],leaf['variables']
    inherited = [[*f['form'],*([0]*(n-old))] for f in state['fields']]
    extra_path = ROOT/'research_results/compact_campaign_20261001/round2342/finite.json'
    extra = json.loads(extra_path.read_bytes())
    if extra['source_fingerprint'] != CURRENT_FP or extra['source_catalog_sha256'] != ORIGIN_EPOCH:
        raise ValueError('supplementary two count forms lost source binding')
    new = [q['result']['form'] for q in extra['range_queries'] if q['result']['form'] is not None]
    if len(new) != 2:
        raise ValueError('the two range-verified companion directions required')
    inherited.extend([*f,*([0]*(n-old))] for f in new)
    summary = summarize(c,inherited)
    representatives = {}
    for f in inherited:
        code = c['affine'].reduce(pack((c['A']@np.asarray(f,dtype=np.int64))//2))[0]
        if code:
            representatives.setdefault(code,f)
    forms = list(representatives.values())
    g = _geometry(c['B'],c['carry'],forms,6,new_outputs=1,native_equations=True,
                  at_most=True,maximum_rows=16384,maximum_inputs=48)
    if g['status'] != 'one_new_count_quadratic_signature_prepared':
        raise ValueError('source next carry must remain in the certified quadratic span')
    masks = [sum((v%2) << i for i,v in enumerate(f[1:])) for f in leaf['affine_port_lift']['forms']]
    heads = [1 << (old+i) for i in range(len(masks))]
    directions = []
    def add(u):
        if u and not u.bit_count()%2 and u not in directions:
            directions.append(u)
    for a,b in zip(heads,masks):
        add(a^b)
    for a,b in combinations(heads,2):
        add(a^b)
    for a in heads:
        for b in masks:
            add(a^b)
    for a,b in combinations(masks,2):
        add(a^b)
    directions = directions[:64]
    report = dict(status='paired_linear_scout_running',source_catalog_sha256=EXPECTED,
        source_fingerprint=CURRENT_FP,preparation=summary,quadratic_care_rank=g['quadratic_care_rank'],
        difference_bank=directions,difference_rule='MatchedphysicalcountheadXORoldcountmask;headpairs;crosshead/oldcountmaskpairs;oldcountmaskpairs. First64distinctEVENdirections.',
        added_two_previously_verified_forms=True,supplementary_source_sha256=sha(extra_path),
        cases=[],catalog_mutated=False,range_solver_invoked=False,
        scope='ExactlinearnecessarygeometryforFIXEDpairdifferences;notcountlabelability,notminimumQUBO,notallpairdifferences.')
    return state,c,g,directions,report


def run(output, *, envelope_only=False):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or sum(int(s.get('tests',0)) for s in suites) < 20
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and all paired/exact-divisibility/portable-proof controls required')
    started = time.monotonic()
    state,c,g,directions,report = load_source()
    n = g['n']
    atomic_json(output,report)
    if envelope_only:
        report['difference_envelope'] = difference_envelope(g['q'],n,g['old'],g['wanted'],directions)
        report.update(status=report['difference_envelope']['status'],seconds=time.monotonic()-started,
                      catalog_sha256_after=sha(SHARED_CATALOG))
        if report['catalog_sha256_after'] != EXPECTED:
            raise ValueError('read-only envelope probe changed the catalog')
        atomic_json(output,report)
        print('PAIRED_ENVELOPE',report['status'],report['difference_envelope']['difference_space_rank'],
              report['difference_envelope']['envelope_rank'],flush=True)
        return
    scout_started = time.monotonic()
    for pairs,prefix in ((2,64),(3,24),(4,12)):
        values = directions[:prefix]
        case = dict(new_count_outputs_charged=2*pairs,old_output_cost_STILL_to_be_enforced=True,
            directions_used=len(values),tested=0,
            linear_feasible=0,examples=[],complete_declared_finite_scan=False)
        for indices in combinations_with_replacement(range(len(values)),pairs):
            if time.monotonic()-scout_started > 120:
                break
            differences = tuple(values[i] for i in indices)
            family = prepare(g['q'],n,g['old'],g['wanted'],differences)
            case['tested'] += 1
            if family is not None:
                case['linear_feasible'] += 1
                if len(case['examples']) < 8:
                    case['examples'].append(dict(indices=list(indices),family=family,
                        source_forms=forms,range_and_count_cardinality_STILL_required=True))
        else:
            case['complete_declared_finite_scan'] = True
        report['cases'].append(case)
        atomic_json(output,report)
        print('PAIRED_SPAN',pairs,case['tested'],case['linear_feasible'],case['complete_declared_finite_scan'],flush=True)
    report.update(status='paired_linear_geometry_candidates_NEED_range_master' if any(r['linear_feasible'] for r in report['cases']) else
        'finite_paired_direction_bank_NO_linear_geometry_NOT_global_exclusion',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('read-only paired scout changed the catalog')
    atomic_json(output,report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--envelope-only',action='store_true')
    args = p.parse_args()
    run(args.output.resolve(),envelope_only=args.envelope_only)
