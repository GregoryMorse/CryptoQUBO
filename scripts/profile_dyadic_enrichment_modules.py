"""Bounded, sharded exact precision profiles of distinct nonlinear modules.

Ranks arithmetic coordinate freedom only. A precision profile is NOT a
QUBO, an infeasibility decision, or a prediction of separator feasibility.
"""
from pathlib import Path
import argparse, hashlib, json, sys, time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.census_dyadic_gate_extensions import replay as replay_census
from scripts.verify_nonlinear_precision_enrichment import precision_statistics
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf, inverse_leaf_fingerprint


def profile(bits, modulus, spec):
    axes = spec['axes']
    if spec['kind'] == 'majority3': h = (bits[:, axes].sum(axis=1) >= 2).astype(np.int64)
    elif spec['kind'] == 'AND2': h = np.prod(bits[:, axes], axis=1)
    else: raise ValueError('reviewed small nonlinear gate required')
    h = h ^ h[0]
    statistics = precision_statistics(bits, h, modulus)
    return dict(precision_statistics=statistics,
        old_functions_with_strictly_improved_precision=statistics['old_functions_with_strictly_improved_precision'],
        new_full_precision_functions=statistics['new_truth_minimum_scale_counts'].get(1, 0),
        all_full_precision_functions=statistics['all_minimum_scale_counts'].get(1, 0))


def inputs(census_path, source_loader=None):
    read = lambda p: source_loader(p) if source_loader else (ROOT / p).read_bytes()
    raw = read(census_path); report = json.loads(raw); replay_census(report, source_loader)
    parent = json.loads(read(report['source']['path']))['source_parent']
    audit = verify_shared_leaf(parent)
    bits = (np.asarray(audit['all_zero_words'], dtype=np.int64)[:, None] >> np.arange(parent['variables'])) & 1
    return report, dict(path=census_path, sha256=hashlib.sha256(raw).hexdigest()), parent, bits


def replay(report, source_loader=None):
    source, ref, parent, bits = inputs(report['source']['path'], source_loader)
    if ref != report['source'] or inverse_leaf_fingerprint(parent) != report['source_fingerprint']:
        raise ValueError('precision portfolio source changed')
    selected = [i for i, row in enumerate(source['census']['distinct_modules'])
                if i % report['shards'] == report['shard'] and row['extension_order'] == parent['modulus']]
    if selected != report['selected_module_indices']:
        raise ValueError('precision module shard changed')
    if len(report['records']) > len(selected): raise ValueError('too many module profiles')
    for i, row in zip(selected, report['records']):
        module = source['census']['distinct_modules'][i]
        if row['module_index'] != i or row['module_key'] != module['module_key'] or row['spec'] != module['representative_spec']:
            raise ValueError('profiled module identity changed')
        # JSON stringifies integer dictionary keys; normalize only those keys.
        expected = json.loads(json.dumps(profile(bits, parent['modulus'], row['spec'])))
        if row['profile'] != expected: raise ValueError('exact module precision profile changed')
    complete = len(report['records']) == len(selected)
    if (report['status'] == 'complete_finite_primitive_module_profiles') != complete:
        raise ValueError('module profiling completeness overclaimed')
    return dict(exact_module_precision_profiles_replayed=len(report['records']),
        complete_within_declared_shard=complete, separator_feasibility_NOT_claimed=True)


def run(source_path, output, *, shard=0, shards=4, seconds=300):
    if output.exists() or not 1 <= shards <= 8 or not 0 <= shard < shards or not 1 <= seconds <= 600:
        raise ValueError('fresh bounded primitive-module profile required')
    source, ref, parent, bits = inputs(source_path.as_posix()); modules = source['census']['distinct_modules']
    selected = [i for i, row in enumerate(modules) if i % shards == shard and row['extension_order'] == parent['modulus']]
    records = []; started = time.monotonic()
    def make(status):
        return dict(format='cryptoqubo.dyadic-module-precision-profiles.v1', status=status, source=ref,
            source_fingerprint=inverse_leaf_fingerprint(parent), shard=shard, shards=shards,
            selected_module_indices=selected, records=records, public_catalog_mutated=False,
            uniform_linear_recurrence_proved=False)
    for i in selected:
        if time.monotonic() - started >= seconds: break
        module = modules[i]; spec = module['representative_spec']; stats = profile(bits, parent['modulus'], spec)
        records.append(dict(module_index=i, module_key=module['module_key'], spec=spec, profile=stats))
        atomic_json(output, make('running'))
        print('MODULE_PROFILE', i, spec, stats['old_functions_with_strictly_improved_precision'],
              stats['new_full_precision_functions'], flush=True)
    result = make('complete_finite_primitive_module_profiles' if len(records) == len(selected)
                  else 'partial_primitive_module_profiles_NOT_exhaustion')
    # Save a portable JSON representation before independent re-enumeration.
    result = json.loads(json.dumps(result)); result['independent_replay'] = replay(result)
    atomic_json(output, result); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    p.add_argument('--shard', type=int, default=0); p.add_argument('--shards', type=int, default=4)
    p.add_argument('--seconds', type=float, default=300)
    a = p.parse_args(); run(a.source, a.output, shard=a.shard, shards=a.shards, seconds=a.seconds)
