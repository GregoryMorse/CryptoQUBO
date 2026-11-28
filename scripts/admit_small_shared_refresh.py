"""Independently audit and stage the two fixed-size prime polish gains."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import time
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.variant_count_source import EXPECTED,CURRENT_FP
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.promote_round244_1024 import shared_summary
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG,compile_shared_inverse_leaf,metrics,
    inverse_leaf_fingerprint,shared_leaf_rank,verify_shared_leaf)


def clean_point(old,raw,source):
    material = ('modulus','target','variables','auxiliary_bits','coefficients',
                'left_offset','left_weights','right_offset','right_weights')
    point = {k:copy.deepcopy(raw[k]) for k in material}
    for k in ('source_variables','source_variable_count_meaning','interface','legacy_disjoint_radix_entry'):
        if k in old:
            point[k] = copy.deepcopy(old[k])
    point.update(construction_type='Full decoded-semantics fixed-zero-chart coefficient polish; independently native/Gray audited',
        source_campaign=source.relative_to(ROOT).as_posix(),source_campaign_sha256=sha(source),
        coefficient_polish_parent_fingerprint=inverse_leaf_fingerprint(old),
        source_decoder_provenance='Archived pre-refresh catalog entry; both affine decoders are unchanged',
        source_polynomial_restriction_claimed=False,original_zero_chart_preserved=True,
        global_minimality_proved=False,global_coefficient_minimality_proved=False,uniform_linear_recurrence_proved=False)
    return point


def stage(output):
    if output.exists() or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('fresh pre-refresh epoch and admission path required')
    started = time.monotonic()
    base = ROOT/'research_results/compact_campaign_20261001'
    discovery = base/'round2362/refresh.json'
    result = json.loads(discovery.read_bytes())
    if result['source_catalog_sha256'] != EXPECTED or len(result['useful_candidates']) != 2:
        raise ValueError('the two source-bound independently auditable improvements required')
    payload = json.loads(SHARED_CATALOG.read_bytes())
    prior = copy.deepcopy(payload)
    report = dict(status='independent_small_refresh_audit_running',source_catalog_sha256=EXPECTED,
        source_TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),source_discovery_sha256=sha(discovery),records=[])
    for row in result['useful_candidates']:
        path = ROOT/row['path']
        raw = json.loads(path.read_bytes())
        n = raw['modulus']
        old = compile_shared_inverse_leaf(n)
        if n not in (43,47) or inverse_leaf_fingerprint(old) != row['source_fingerprint']:
            raise ValueError('small polish source changed')
        point = clean_point(old,raw,path)
        for k in ('variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights'):
            if tuple(point[k]) != tuple(old[k]) if isinstance(point[k],(list,tuple)) else point[k] != old[k]:
                raise ValueError('fixed-chart polish changed a physical coordinate or decoder')
        point['verification'] = verify_shared_leaf(point)
        scalar = gray_audit(point)
        if scalar['all_zero_words'] != point['verification']['all_zero_words']:
            raise ValueError('independent scalar/native complete cubes disagree')
        if not set(old['verification']['all_zero_words']) <= set(scalar['all_zero_words']):
            raise ValueError('old complete unit witnesses were lost')
        point.update(independent_scalar_audit=scalar,metrics=metrics(point))
        if not shared_leaf_rank(point) < shared_leaf_rank(old):
            raise ValueError('candidate is not a strict variable-first/maxQ/NNZ/L1 improvement')
        for change in ('energy','decoder'):
            bad = copy.deepcopy(point)
            if change == 'energy':
                bad['coefficients'][-1] += 1  # Removes EVERY zero; must lose coverage.
            else:
                bad['right_offset'] = (bad['right_offset']+1)%n
            try:
                verify_shared_leaf(bad)
            except ValueError:
                pass
            else:
                raise ValueError('independent mutation control failed to reject changed material')
        payload['entries'] = [point if e['modulus'] == n else e for e in payload['entries']]
        report['records'].append(dict(modulus=n,old_fingerprint=inverse_leaf_fingerprint(old),
            candidate_fingerprint=inverse_leaf_fingerprint(point),old_metrics=metrics(old),new_metrics=metrics(point),
            full_native_assignments=1 << point['variables'],full_scalar_assignments=scalar['assignments'],
            unit_pairs=scalar['unit_pairs'],mutation_controls_passed=2,old_zero_chart_preserved=True))
    other = lambda d:[e for e in d['entries'] if e['modulus'] not in (43,47)]
    if other(payload) != other(prior) or payload.get('coefficient_frontier_variants') != prior.get('coefficient_frontier_variants'):
        raise ValueError('unrelated entries or coefficient frontier variants changed')
    primary = next(e for e in payload['entries'] if e['modulus'] == 32768)
    if inverse_leaf_fingerprint(primary) != CURRENT_FP:
        raise ValueError('large frontier source unexpectedly changed')
    protected = json.loads((base/'round2354/turn_progress.json').read_bytes())['protected_catalog_hashes']
    protected = {k:v for k,v in protected.items() if k not in (SHARED_CATALOG.name,SHARED_CATALOG.with_suffix('.txt').name)}
    if protected != {k:sha(SHARED_CATALOG.with_name(k)) for k in protected}:
        raise ValueError('an unrelated catalog changed')
    stage_dir = output.parent/'staged'
    stage_dir.mkdir(parents=True,exist_ok=True)
    staged = stage_dir/SHARED_CATALOG.name
    atomic_json(staged,payload)
    atomic_text(staged.with_suffix('.txt'),shared_summary(payload))
    for row in report['records']:
        p = row['modulus']
        leaf = compile_shared_inverse_leaf(p,path=staged)
        if inverse_leaf_fingerprint(leaf) != row['candidate_fingerprint']:
            raise ValueError('staged default API did not choose the better prime')
        checks = []
        for target in (1,2,p-1):
            scaled = compile_shared_inverse_leaf(p,target,path=staged)
            zeros = scaled['verification']['all_zero_words']
            decoded = set()
            for word in zeros:
                x,y = [(scaled[s+'_offset']+sum(w*(word >> i & 1) for i,w in enumerate(scaled[s+'_weights'])))%p
                       for s in ('left','right')]
                if x*y%p != target:
                    raise ValueError('target transport lost zero arithmetic')
                decoded.add((x,y))
            if decoded != {(x,target*pow(x,-1,p)%p) for x in range(1,p)}:
                raise ValueError('target transport lost a unit pair')
            checks.append(target)
        row['staged_targets_checked'] = checks
    low = compile_shared_inverse_leaf(43,path=staged,coefficient_cap=16)
    if low['variables'] != 14 or metrics(low)['maxQ'] != 16:
        raise ValueError('43 lower-coefficient hardware variant was lost')
    for suffix in ('.json','.txt'):
        shutil.copy2(SHARED_CATALOG.with_suffix(suffix),output.parent/('catalog_before'+suffix))
    report.update(status='independently_verified_small_refresh_staged',staged_catalog=staged.relative_to(ROOT).as_posix(),
        staged_JSON_sha256=sha(staged),staged_TXT_sha256=sha(staged.with_suffix('.txt')),
        unchanged_frontier_fingerprint=CURRENT_FP,eight_other_catalog_hashes_unchanged=protected,
        low_coefficient43_variant_preserved=True,seconds=time.monotonic()-started)
    atomic_json(output,report)
    print('SMALL_REFRESH_ADMITTED',[(r['modulus'],r['old_metrics']['L1'],r['new_metrics']['L1']) for r in report['records']],flush=True)


def publish(receipt):
    r = json.loads(receipt.read_bytes())
    staged = ROOT/r['staged_catalog']
    if (r['status'] != 'independently_verified_small_refresh_staged'
            or sha(SHARED_CATALOG) != r['source_catalog_sha256']
            or sha(SHARED_CATALOG.with_suffix('.txt')) != r['source_TXT_sha256']
            or sha(staged) != r['staged_JSON_sha256'] or sha(staged.with_suffix('.txt')) != r['staged_TXT_sha256']):
        raise ValueError('source, independent admission, or staged material changed')
    protected = r['eight_other_catalog_hashes_unchanged']
    if protected != {k:sha(SHARED_CATALOG.with_name(k)) for k in protected}:
        raise ValueError('unrelated catalogs changed before publication')
    for suffix in ('.json','.txt'):
        target = SHARED_CATALOG.with_suffix(suffix)
        temporary = target.with_suffix(suffix+'.refresh.tmp')
        shutil.copyfile(staged.with_suffix(suffix),temporary)
        temporary.replace(target)
    if sha(SHARED_CATALOG) != r['staged_JSON_sha256'] or sha(SHARED_CATALOG.with_suffix('.txt')) != r['staged_TXT_sha256']:
        raise ValueError('published JSON/TXT differ from independently admitted stage')
    if protected != {k:sha(SHARED_CATALOG.with_name(k)) for k in protected}:
        raise ValueError('unrelated catalog changed during publication')
    atomic_json(receipt.parent/'publication.json',dict(status='two_independently_verified_prime_polish_gains_published',
        JSON_sha256=sha(SHARED_CATALOG),TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        old_JSON_sha256=r['source_catalog_sha256'],records=r['records'],
        unchanged_frontier_fingerprint=CURRENT_FP,eight_other_catalog_hashes_unchanged=protected))
    print('PUBLISHED_SMALL_REFRESH',sha(SHARED_CATALOG),flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path)
    p.add_argument('--publish-receipt',type=Path)
    args = p.parse_args()
    if bool(args.output) == bool(args.publish_receipt):
        p.error('choose exactly one of --output or --publish-receipt')
    if args.output:
        stage(args.output.resolve())
    else:
        publish(args.publish_receipt.resolve())
