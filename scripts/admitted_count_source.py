"""Explicit source epoch after the independently admitted 42-port count lift.

Do NOT change historical current_cell_source.EXPECTED. The 42-port child and
archived 43-port child have the identical certified 35-port parent. Old forms
are transferred only after fingerprint binding and complete integer replay.
"""
from pathlib import Path
import copy
import json
import numpy as np
from compiler.zero_chart_dyadic_lift import chart
from compiler.current_care_technology import pack
from scripts.current_cell_source import add_wires
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = '2810972fc87ef8f085affd36f7fc0914cb6a512a33549e08eadb0ce3ec46532b'
CURRENT_FP = 'eea99b13b4b3968626fdb17707d0e162923409c9c1771deeed8ab7e465bceb30'
PARENT_FP = '383293f1b9806c4eaefc579fb51d67c1cd770a26fbdd4d1f1bf1d30e8e2698f6'
PREVIOUS_FP = 'a8b8016cb5e54f345d9f293fec12851f6fe73b87644541a309cfd20ad4d6b180'


def count_fields(B, forms, current_forms):
    B = np.asarray(B, dtype=np.int64)
    n = B.shape[1]
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    required = {canonical(f) for f in current_forms}
    known = {}
    for raw in forms:
        f = tuple(raw)
        if (len(f) != n+1 or any(type(v) is not int for v in f)
                or sum(map(abs, f)) >= 2**20 or 2*f[0]+sum(f[1:]) != 3):
            raise ValueError('bounded centered literal count required')
        f = canonical(f)
        values = A@np.asarray(f, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('transferred count fails complete original integer range')
        known[f] = dict(form=f, complement=(3-f[0], *[-v for v in f[1:]]),
                        low=pack(values & 1), high=pack(values//2), current=f in required)
    if not required <= set(known) or not 1 <= len(known) <= 128:
        raise ValueError('bounded count bank must contain every current count')
    return list(known.values())


def _load_epoch(modulus, expected_catalog, current_fingerprint, admission_path, variant_source=None,
                *, admission_catalog_sha256=None):
    if modulus != 32768 or sha(SHARED_CATALOG) != expected_catalog:
        raise ValueError('reviewed admitted42 catalog epoch required')
    leaf = compile_shared_inverse_leaf(modulus)
    if inverse_leaf_fingerprint(leaf) != current_fingerprint:
        raise ValueError('admitted42 material changed')
    payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent'])
    if inverse_leaf_fingerprint(parent) != PARENT_FP:
        raise ValueError('old and new count charts do not have the identical parent')
    parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, physical, carry = chart(parent)
    n = parent['variables']
    words = np.asarray(zeros, dtype=np.uint64)
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    full = (1 << len(B))-1
    affine = BinarySpan((full, *physical))
    old_values = [A@np.asarray(f, dtype=np.int64) for f in payload['forms']]
    old = [pack(v//2) for v in old_values]
    span = BinarySpan((full, *physical, *old))
    if (n != 35 or len(B) != 8192 or len(old) != 6 or len(span.basis) != n+1+len(old)
            or any(np.any((v < 0) | (v > 3)) for v in old_values)):
        raise ValueError('admitted count frame lost full-care rank/range/cardinality')
    state = dict(leaf=leaf, payload=payload, parent=parent, words=words, n=n, B=B, A=A,
        full=full, physical=physical, carry=carry, old=old, old_values=old_values,
        affine=affine, span=span, source_hashes={}, fields=[], wires=[], source_catalog_sha256=expected_catalog)
    source = ROOT/'research_results/compact_campaign_20261001/round2138/recovered32768.json'
    saved = json.loads(source.read_bytes())
    if saved['parent_fingerprint'] != PARENT_FP or saved['source_fingerprint'] != PREVIOUS_FP:
        raise ValueError('archived103-bank provenance is not the identical35-parent frame')
    forms = [f['form'] for f in saved['count_bank']]
    expected_forms = 106
    if variant_source is not None:
        prior_path = ROOT/'research_results/compact_campaign_20261001/round2328/verified42_candidate.json'
        prior = json.loads(prior_path.read_bytes())
        if inverse_leaf_fingerprint(prior) != CURRENT_FP or prior['parent_fingerprint'] != PARENT_FP:
            raise ValueError('prior admitted forms changed their same-parent binding')
        variants = json.loads(variant_source.read_bytes())
        if (variants['source_fingerprint'] != CURRENT_FP or variants['parent_fingerprint'] != PARENT_FP
                or variants['source_catalog_sha256'] != EXPECTED):
            raise ValueError('fixed-parity variants belong to another source epoch')
        forms.extend(prior['affine_port_lift']['forms'])
        forms.extend(f for row in variants['variants'] for f in row['result']['forms'])
        expected_forms = variants['coefficient_selection']['count_bank_forms']
        state['source_hashes'][str(prior_path.relative_to(ROOT))] = sha(prior_path)
        state['source_hashes'][str(variant_source.relative_to(ROOT))] = sha(variant_source)
    state['fields'] = count_fields(B, [*forms, *payload['forms']], payload['forms'])
    if len(state['fields']) != expected_forms:
        raise ValueError('reviewed103+3 admitted count-bank cardinality changed')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
    groups = {}
    for i, f in enumerate(state['fields']):
        groups.setdefault(affine.reduce(f['high'])[0], []).append(i)
    current = [i for i, f in enumerate(state['fields']) if f['current']]
    score = lambda i: (max(map(abs, state['fields'][i]['form'])), sum(map(abs, state['fields'][i]['form'])), state['fields'][i]['form'])
    state.update(current=current, representatives=sorted({*current, *(min(v, key=score) for v in groups.values())}))
    source = admission_path
    receipt = json.loads(source.read_bytes())
    admitted_epoch = expected_catalog if admission_catalog_sha256 is None else admission_catalog_sha256
    if receipt['candidate_fingerprint'] != current_fingerprint or receipt['staged_catalog_sha256'] != admitted_epoch:
        raise ValueError('independent admission is not bound to this source epoch')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
    # Readout transfer is parent-bound, NOT justified by a new catalog hash.
    source = ROOT/'research_results/compact_campaign_20261001/round2086/cosets.json'
    saved = json.loads(source.read_bytes())
    if (sha(source) != '1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac'
            or saved['parent_fingerprint'] != PARENT_FP):
        raise ValueError('historical readout frame changed')
    add_wires(state, [f['form'] for f in saved['wires']], 'parent-bound-source141')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
    add_wires(state, [[0]+[int(i == j) for j in range(n)] for i in range(n)], 'physical-basis')
    source = ROOT/'research_results/compact_campaign_20261001/round2152/bank32768.json'
    saved = json.loads(source.read_bytes())
    if saved['parent_fingerprint'] != PARENT_FP:
        raise ValueError('supplementary readouts belong to another parent')
    add_wires(state, saved['result']['new_forms'], 'parent-bound-round2152')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
    source = ROOT/'research_results/compact_campaign_20261001/round2174/parent_carries.json'
    saved = json.loads(source.read_bytes())
    for case in saved['cases']:
        if case['fingerprint'] == PARENT_FP:
            for factor in case['analysis'].get('factors', []):
                forms = factor.get('targeted_anchor', {}).get('input_forms')
                if forms is not None:
                    add_wires(state, forms, 'parent-bound-targeted-anchor')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
    return state


def load(modulus=32768):
    return _load_epoch(modulus, EXPECTED, CURRENT_FP,
                       ROOT/'research_results/compact_campaign_20261001/round2328/admission.json')
