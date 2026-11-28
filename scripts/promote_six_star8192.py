"""Replay, normalize and publish the finite 44-port 8192 frontier.

The full parent cube and each tiny gate cube are checked, then the exact
nonnegative sum/COPY/offset proof is composed. Never enumerate 2**44 words.
The 30-variable shared chart is retained as proof data, NOT inserted into
the <=24-bit full-cube shared runtime catalog. No all-width claim is made.
"""
from copy import deepcopy
from pathlib import Path
import argparse
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_cache import cache_entry_score, reject_inefficient_entries
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE, load_modular_cache, save_modular_cache
from sat_qubo.shared_inverse_leaf import binary_unit_decoder_ports, metrics


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized_replay(path):
    data = json.loads(path.read_text(encoding='utf-8'))
    if data['format'] != 'cryptoqubo.finite8192-majority-gauge-polish.v1':
        raise ValueError('finite six-majority polish artifact required')
    record = deepcopy(data['cell'])
    if data['status'] != 'verified_gauge_polish' or len(record['nonnegative_gate_sum']) != 6:
        raise ValueError('six independently checked cells required')
    built = compile_record(record, exact_local_minimum=True)
    if json.loads(json.dumps(built['disjoint_leaf'])) != data['compiled']['disjoint_leaf']:
        raise ValueError('fresh replay differs from stored certificate')
    base = audited_active_core(record['source'])
    m = base['modulus']; modulus = 2*m
    signed = {v % modulus for j in range(1, 13) for v in (1 << j, -(1 << j))}
    phase = [0]
    for weight in (*base['right_weights'], m//8):
        if not weight or weight in signed:
            phase.append(0)
        elif (weight+m) % modulus in signed:
            phase.append(1)
        else:
            raise ValueError('right decoder does not admit the counted signed-binary normalization')
    record['right_lift_phase'] = phase
    normalized = compile_record(record, exact_local_minimum=True)
    leaf = normalized['disjoint_leaf']
    if leaf['coefficients'] != built['disjoint_leaf']['coefficients']:
        raise ValueError('count-free decoder normalization changed the QUBO')
    if (leaf['modulus'], leaf['existing_variables'], leaf['auxiliary_bits']) != (8192, 44, 0):
        raise ValueError('finite physical interface differs from 8192/44/0')
    if normalized['all_high_orbit_unit_pairs'] != 4096 or len(binary_unit_decoder_ports(normalized['shared_leaf'])) != 12:
        raise ValueError('unit coverage or direct signed-binary interface failed')
    left, right = leaf['left_basis'], leaf['right_basis']
    physical = dict(variables=44, coefficients=leaf['coefficients'],
        left_weights=(*left, *([0]*len(right))), right_weights=(*([0]*len(left)), *right))
    result = dict(format='cryptoqubo.finite8192-normalized-proof.v1', source=path.as_posix(),
        source_sha256=digest(path), cell=record, compiled=normalized,
        disjoint_metrics=metrics(physical), independent_fresh_replay=True,
        disjoint_full_cube_proved_by_composition=True, disjoint_full_cube_enumeration_NOT_claimed=True,
        unit_pairs=4096, counted_variables=44, auxiliaries=0, binary_decoder_ports=12,
        uniform_linear_compiler_proved=False, maxQ2_NOT_achieved=True,
        global_minimality_proved=False)
    return result


def run(source, report_path, *, dry_run=False):
    source = source.resolve(); report_path = report_path.resolve()
    if ROOT not in source.parents or ROOT not in report_path.parents:
        raise ValueError('workspace source and report required')
    proof = normalized_replay(source)
    leaf = proof['compiled']['disjoint_leaf']; entry = legacy_entry(leaf); key = (8192, 1, False)
    cache = load_modular_cache(); unrelated = {k:v for k,v in cache.items() if k != key}
    previous = cache.get(key)
    if previous is not None and cache_entry_score(previous) < cache_entry_score(entry):
        raise ValueError('refusing to replace a better frontier')
    cache[key] = entry
    reject_inefficient_entries(cache)
    companions = [ROOT/'sat_qubo/data'/f'qubo_mod_n_eq_k_{name}.{ext}'
                  for name in ('maxQ2', 'shared_decoders') for ext in ('json', 'txt')]
    unchanged_hashes = {p.name:digest(p) for p in companions}
    before = digest(DEFAULT_MODULAR_CACHE)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    proof_path = report_path.parent/'normalized8192_proof.json'
    atomic_json(proof_path, proof)
    if not dry_run:
        backup = report_path.parent/'catalog_before_8192'; backup.mkdir(exist_ok=True)
        for path in (DEFAULT_MODULAR_CACHE, DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
            target = backup/path.name
            if not target.exists():
                target.write_bytes(path.read_bytes())
        save_modular_cache(DEFAULT_MODULAR_CACHE, cache)
        loaded = load_modular_cache()
        if loaded[key] != entry or {k:v for k,v in loaded.items() if k != key} != unrelated:
            raise AssertionError('round-trip changed an unrelated catalog entry')
    if {p.name:digest(p) for p in companions} != unchanged_hashes:
        raise AssertionError('strict maxQ2 or shared-runtime catalog changed')
    report = dict(format='cryptoqubo.finite8192-promotion.v1', dry_run=dry_run,
        public_catalog_mutated=not dry_run, new_catalog_entries=int(previous is None and not dry_run),
        before_sha256=before, after_sha256=digest(DEFAULT_MODULAR_CACHE),
        source_sha256=digest(source), proof_artifact=proof_path.relative_to(ROOT).as_posix(),
        proof_sha256=digest(proof_path), entry_score=cache_entry_score(entry),
        metrics=proof['disjoint_metrics'], unit_pairs=4096, binary_decoder_ports=12,
        counted_variables=44, auxiliaries=0, all_unrelated_entries_unchanged=True,
        unchanged_companion_sha256=unchanged_hashes,
        finite_density_policy_exception='8192,k=1 only: <=44 ports,0aux,maxQ<=6; general 3x guard unchanged',
        parent_port_count=proof['compiled']['port_accounting']['parent_disjoint_ports'],
        actual_lift_increment=8, six_per_bit_increment_NOT_achieved=True,
        uniform_linear_compiler_proved=False, global_minimality_proved=False,
        complete_factoring_or_hardware_embedding_claimed=False)
    atomic_json(report_path, report)
    print({k:report[k] for k in ('dry_run','new_catalog_entries','entry_score','metrics','unit_pairs')}, flush=True)
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--report', type=Path, required=True)
    p.add_argument('--dry-run', action='store_true')
    a = p.parse_args(); run(a.source, a.report, dry_run=a.dry_run)
