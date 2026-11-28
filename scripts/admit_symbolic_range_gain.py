"""Fresh, solver-free admission and staged catalog for the six-count dyadic gain."""
from pathlib import Path
import argparse
import copy
import json
import shutil
import sys
import time
import xml.etree.ElementTree as ET
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.general_count_dyadic_lift import construct, attach
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.promote_round244_1024 import shared_summary
from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, inverse_leaf_fingerprint, metrics,
    shared_leaf_rank, verify_shared_leaf_certificate, compile_shared_inverse_leaf, residues)

RAW_FP = '44985e056affe62a4670f37e2081e6ea1d0b675d6392fa7b0d79de5aed5ab4ec'
OLD_FP = 'a8b8016cb5e54f345d9f293fec12851f6fe73b87644541a309cfd20ad4d6b180'


def energy_array(q, n, X):
    c, linear, pairs = _zero_auxiliary_terms(q, n)
    result = np.full(len(X), c, dtype=np.int64)+X@np.asarray(linear, dtype=np.int64)
    for (i, j), value in pairs.items():
        if value:
            result += value*X[:, i]*X[:, j]
    return result


def stage(output, *, variant_gain=False):
    before = '2810972fc87ef8f085affd36f7fc0914cb6a512a33549e08eadb0ce3ec46532b' if variant_gain else EXPECTED
    old_primary_fp = 'eea99b13b4b3968626fdb17707d0e162923409c9c1771deeed8ab7e465bceb30' if variant_gain else OLD_FP
    expected_candidate_fp = '246d35a19cf409a39b40564f551f970773575802c9868410c79d8621ab413789' if variant_gain else RAW_FP
    if output.exists() or sha(SHARED_CATALOG) != before:
        raise ValueError('fresh pre-gain catalog and admission receipt required')
    source_dir = ROOT/f'research_results/compact_campaign_20261001/round{2336 if variant_gain else 2324}'
    suites = list(ET.parse(source_dir/'full_regression.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests', 0)) for s in suites) != (1060 if variant_gain else 1047)
            or any(int(s.get(k, 0)) for s in suites for k in ('failures', 'errors', 'skipped'))):
        raise ValueError('complete passing1047-test compiler regression required')
    started = time.monotonic()
    discovery_path = source_dir/('polish.json' if variant_gain else 'benders.json')
    report = json.loads(discovery_path.read_bytes())
    raw = json.loads((source_dir/('candidate.json' if variant_gain else 'raw_geometry_candidate.json')).read_bytes())
    expected_status = ('VERIFIED_count_variant_gain_NEEDS_independent_admission' if variant_gain else
                       'VERIFIED_symbolic_range_Benders_gain_NEEDS_independent_admission')
    if report['status'] != expected_status or inverse_leaf_fingerprint(raw) != expected_candidate_fp:
        raise ValueError('reviewed positive candidate changed')
    raw['verification'] = verify_shared_leaf_certificate(raw)
    parent = copy.deepcopy(raw['affine_port_lift']['parent'])
    parent_proof = verify_shared_leaf_certificate(parent)
    selected = report['coefficient_selection']['point']
    # Zero-word gauges are optional. Preserve a better nonzero-origin energy
    # if the coefficient-first/NNZ/L1 ranking prefers it.
    plain = attach(parent, construct(parent, selected['forms'], selected['phase']))
    plain['verification'] = verify_shared_leaf_certificate(plain)
    point = min((raw, plain), key=shared_leaf_rank)
    if (point['variables'], point['auxiliary_bits'], metrics(point)['maxQ']) != (42, 0, 8):
        raise ValueError('reviewed finite42-variable gain changed')
    forms = plain['general_count_forms']
    old, n = parent['variables'], plain['variables']
    # Independent quadratic polynomial identity on a complete degree<=2 basis.
    words = [0, *[1 << i for i in range(n)],
             *[(1 << i)|(1 << j) for i in range(n) for j in range(i+1, n)]]
    X = np.asarray([[w >> i & 1 for i in range(n)] for w in words], dtype=np.int64)
    expected = energy_array(parent['coefficients'], old, X[:, :old])
    for j, f in enumerate(forms):
        R = f[0]+X[:, :old]@np.asarray(f[1:], dtype=np.int64)-2*X[:, old+j]
        expected += R*(R-1)//2
    if not np.array_equal(energy_array(plain['coefficients'], n, X), expected):
        raise ValueError('independent positive-root polynomial identity failed')
    corrupted = list(plain['coefficients'])
    corrupted[0] += 1
    if np.array_equal(energy_array(corrupted, n, X), expected):
        raise ValueError('coefficient-mutation control did not discriminate')
    # Reconstruct every child extension from independently verified parent zeros.
    parent_words = parent_proof['all_zero_words']
    B = np.asarray([[w >> i & 1 for i in range(old)] for w in parent_words], dtype=np.int64)
    totals = np.column_stack([f[0]+B@np.asarray(f[1:], dtype=np.int64) for f in forms])
    if np.any((totals < 0) | (totals > 3)):
        raise ValueError('independent original integer count ranges failed')
    extensions = np.column_stack((B, totals//2, np.zeros(len(B), dtype=np.int64)))
    all_extensions = np.vstack((extensions, extensions.copy()))
    all_extensions[len(B):, -1] = 1
    if np.any(energy_array(plain['coefficients'], n, all_extensions)):
        raise ValueError('independent complete child extension has nonzero energy')
    decoded = [(plain[s+'_offset']+all_extensions@np.asarray(plain[s+'_weights'], dtype=np.int64))%32768
               for s in ('left', 'right')]
    expected_pairs = {(x, pow(x, -1, 32768)) for x in range(1, 32768, 2)}
    if set(zip(map(int, decoded[0]), map(int, decoded[1]))) != expected_pairs:
        raise ValueError('independent inverse-pair coverage failed')
    # Each wrong new count bit must have positive energy and invalid arithmetic.
    for j in range(old, n-1):
        bad = all_extensions.copy()
        bad[:, j] ^= 1
        if np.any(energy_array(plain['coefficients'], n, bad) < 1):
            raise ValueError('independent new-count bit corruption escaped positive energy')
    point['verification'] = verify_shared_leaf_certificate(point)
    point['metrics'] = metrics(point)
    candidate_path = output.parent/'verified42_candidate.json'
    point.update(source_variables=42, source_variables_explanation='all physical overlapping-decoder leaf states',
        source_campaign=discovery_path.relative_to(ROOT).as_posix(), source_campaign_sha256=sha(discovery_path),
        construction_type=('verified_fixed_parity_count_variant_enumeration_and_assembled_coefficient_selection' if variant_gain else
                           'persistent_symbolic_integer_count_range_Benders_plus_characteristic_triple_geometry'),
        source_primitive='globally nonnegative P(S-2z), S integer-affine and0..3 on complete parent zeros',
        solver_used_to_discover_finite_forms=True, reconstruction_uses_no_solver=True,
        global_minimality_proved=False, coefficient_optimality_proved=False, uniform_linear_recurrence_proved=False,
        adapter_range_COPY_and_embedding_costs_excluded=True, independent_replay_receipt=output.relative_to(ROOT).as_posix())
    atomic_json(candidate_path, point)
    payload = json.loads(SHARED_CATALOG.read_bytes())
    old_entry = next(p for p in payload['entries'] if p['modulus'] == 32768)
    if inverse_leaf_fingerprint(old_entry) != old_primary_fp or not shared_leaf_rank(point) < shared_leaf_rank(old_entry):
        raise ValueError('reviewed43/Q7 baseline changed or candidate did not improve it')
    payload['entries'] = [point if p['modulus'] == 32768 else p for p in payload['entries']]
    variants = payload.setdefault('coefficient_frontier_variants', [])
    if not variant_gain and not any(inverse_leaf_fingerprint(p) == OLD_FP for p in variants):
        variants.append(copy.deepcopy(old_entry))
    payload.setdefault('subsequent_verified_promotions', []).append(dict(modulus=32768,
        previous_variables=old_entry['variables'], previous_maxQ=metrics(old_entry)['maxQ'],
        previous_nnz=metrics(old_entry)['nnz'], variables=42, maxQ=8, nnz=metrics(point)['nnz'],
        source=point['source_campaign'], source_sha256=point['source_campaign_sha256'],
        receipt=output.relative_to(ROOT).as_posix(), old43_variable_Q7_preserved=True,
        uniform_linear_recurrence_proved=False))
    staged = output.parent/'staged_catalog.json'
    staged_txt = staged.with_suffix('.txt')
    atomic_json(staged, payload)
    atomic_text(staged_txt, shared_summary(payload))
    loaded = compile_shared_inverse_leaf(32768, path=staged)
    low = compile_shared_inverse_leaf(32768, path=staged, coefficient_cap=7)
    cap8 = compile_shared_inverse_leaf(32768, path=staged, coefficient_cap=8)
    if (inverse_leaf_fingerprint(loaded) != inverse_leaf_fingerprint(point)
            or inverse_leaf_fingerprint(cap8) != inverse_leaf_fingerprint(point)
            or inverse_leaf_fingerprint(low) != OLD_FP):
        raise ValueError('staged default/cap8/cap7 API selection failed')
    scaled = compile_shared_inverse_leaf(32768, target=3, path=staged)
    pairs = {residues(scaled, [word >> i & 1 for i in range(42)])
             for word in loaded['verification']['all_zero_words']}
    if pairs != {(x, 3*pow(x, -1, 32768)%32768) for x in range(1, 32768, 2)}:
        raise ValueError('staged target3 complete unit coverage failed')
    ledger = ROOT/f'research_results/compact_campaign_20261001/round{2330 if variant_gain else 2310}/turn_progress.json'
    protected = json.loads(ledger.read_bytes())['protected_catalog_hashes']
    if protected != {name:sha(SHARED_CATALOG.with_name(name)) for name in protected}:
        raise ValueError('catalogs changed during independent admission')
    atomic_json(output, dict(status='independently_verified42_variable_gain_STAGED',
        modulus=32768, variables=42, auxiliary_bits=0, metrics=metrics(point),
        candidate_fingerprint=inverse_leaf_fingerprint(point), candidate_path=candidate_path.relative_to(ROOT).as_posix(),
        independently_reconstructed_quadratic_basis_points=len(words), original_parent_rows=len(B), unit_pairs=16384,
        wrong_new_count_bit_checks=len(all_extensions)*len(forms), coefficient_mutation_control_passed=True,
        global_nonnegative_integer_root_decomposition_replayed=True, unique_new_count_extensions_complete=True,
        full_native42_cube_enumerated=False, uniform_linear_compiler_proved=False,
        default_and_cap8_select42=True, cap7_keeps43=True, target3_complete=True,
        old_catalog_sha256=before, protected_catalog_hashes_before=protected,
        staged_catalog_sha256=sha(staged), staged_TXT_sha256=sha(staged_txt), seconds=time.monotonic()-started))
    print('ADMISSION42_STAGED', metrics(point), flush=True)


def publish(receipt):
    r = json.loads(receipt.read_bytes())
    if r['status'] != 'independently_verified42_variable_gain_STAGED' or sha(SHARED_CATALOG) != r['old_catalog_sha256']:
        raise ValueError('verified stage and unchanged pre-gain local catalog required')
    staged = receipt.parent/'staged_catalog.json'
    if sha(staged) != r['staged_catalog_sha256'] or sha(staged.with_suffix('.txt')) != r['staged_TXT_sha256']:
        raise ValueError('retrieved staging material changed')
    protected = r['protected_catalog_hashes_before']
    if protected != {name:sha(SHARED_CATALOG.with_name(name)) for name in protected}:
        raise ValueError('a protected local catalog changed before publication')
    payload = json.loads(staged.read_bytes())
    prior = json.loads(SHARED_CATALOG.read_bytes())
    if ([p for p in payload['entries'] if p['modulus'] != 32768] != [p for p in prior['entries'] if p['modulus'] != 32768]
            or shared_summary(payload) != staged.with_suffix('.txt').read_text(encoding='utf-8')):
        raise ValueError('unrelated primary entries changed or compact text mismatches JSON')
    backup = receipt.parent/'catalog_before_publication'
    backup.mkdir(exist_ok=False)
    for path in (SHARED_CATALOG, SHARED_CATALOG.with_suffix('.txt')):
        shutil.copy2(path, backup/path.name)
    shutil.copy2(staged, SHARED_CATALOG)
    shutil.copy2(staged.with_suffix('.txt'), SHARED_CATALOG.with_suffix('.txt'))
    unchanged = {name:value for name, value in protected.items() if name not in (SHARED_CATALOG.name, SHARED_CATALOG.with_suffix('.txt').name)}
    if unchanged != {name:sha(SHARED_CATALOG.with_name(name)) for name in unchanged}:
        raise ValueError('unrelated catalog changed during publication')
    atomic_json(receipt.parent/'publication.json', dict(status='verified42_variable_gain_published',
        JSON_sha256=sha(SHARED_CATALOG), TXT_sha256=sha(SHARED_CATALOG.with_suffix('.txt')),
        candidate_fingerprint=r['candidate_fingerprint'], metrics=r['metrics'], old43_Q7_preserved=True,
        eight_other_catalog_hashes_unchanged=unchanged))
    print('PUBLISHED42', r['metrics'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path)
    p.add_argument('--publish-receipt', type=Path)
    p.add_argument('--variant-gain', action='store_true')
    a = p.parse_args()
    if bool(a.output) == bool(a.publish_receipt):
        p.error('exactly one of --output or --publish-receipt is required')
    if a.output:
        stage(a.output.resolve(), variant_gain=a.variant_gain)
    else:
        publish(a.publish_receipt.resolve())
