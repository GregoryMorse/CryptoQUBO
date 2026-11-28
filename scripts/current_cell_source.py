"""Source-pinned complete parent charts and verified finite cell input banks."""
from pathlib import Path
import copy
import json
import numpy as np
from compiler.zero_chart_dyadic_lift import chart
from compiler.majority_polarity_ports import orbit_wires
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, compile_shared_inverse_leaf,
    verify_shared_leaf_certificate, inverse_leaf_fingerprint)

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = 'd9d876093f39b856e520ebd5c5416789ce2351b942a23b83a45e12defbfcd796'


def add_wires(state, forms, origin):
    known = {w['form']: w for w in state['wires']}; n = state['n']
    for original in forms:
        form = tuple(original)
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**40 or 2*form[0]+sum(form[1:]) != 1):
            raise ValueError('bounded centered integer-affine Boolean readout required')
        form = min(form, (1-form[0], *[-v for v in form[1:]]))
        if form in known:
            continue
        values = state['A'] @ np.asarray(form, dtype=np.int64)
        if np.any((values != 0) & (values != 1)):
            raise ValueError('new readout failed complete actual-parent Boolean replay')
        known[form] = dict(form=form, complement=(1-form[0], *[-v for v in form[1:]]),
                          truth=bit_column(values), origin=origin)
    if len(known) > 320:
        raise ValueError('finite320-readout input-bank allocation guard reached')
    state['wires'] = list(known.values())


def load(modulus):
    if modulus not in (16384, 32768) or sha(SHARED_CATALOG) != EXPECTED:
        raise ValueError('reviewed current source catalog required')
    leaf = compile_shared_inverse_leaf(modulus); payload = leaf['affine_port_lift']
    parent = copy.deepcopy(payload['parent']); parent['verification'] = verify_shared_leaf_certificate(parent)
    zeros, physical, carry = chart(parent); words = np.asarray(zeros, dtype=np.uint64); n = parent['variables']
    B = ((words[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B)); full = (1 << len(B))-1
    old_values = [A @ np.asarray(f, dtype=np.int64) for f in payload['forms']]
    if any(2*f[0]+sum(f[1:]) != 3 for f in payload['forms']) or any(np.any((v < 0) | (v > 3)) for v in old_values):
        raise ValueError('source current count definitions failed exact range/center replay')
    old = [bit_column(v//2) for v in old_values]; affine = BinarySpan((full, *physical))
    span = BinarySpan((full, *physical, *old))
    if len(span.basis) != n+1+len(old):
        raise ValueError('full physical/old-state affine independence required')
    state = dict(leaf=leaf, payload=payload, parent=parent, words=words, n=n, B=B, A=A,
        full=full, physical=physical, carry=carry, old=old, old_values=old_values,
        affine=affine, span=span, source_hashes={}, fields=[], wires=[])
    canonical = lambda f: min(tuple(f), (3-f[0], *[-v for v in f[1:]]))
    current_keys = {canonical(f) for f in payload['forms']}
    source = ROOT/f'research_results/compact_campaign_20261001/round2138/recovered{modulus}.json'
    saved = json.loads(source.read_bytes())
    if (saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent)
            or saved['source_fingerprint'] != inverse_leaf_fingerprint(leaf)):
        raise ValueError('recovered count forms belong to a different actual parent/leaf')
    state['source_hashes'][str(source.relative_to(ROOT))] = sha(source); groups = {}
    for row in saved['count_bank']:
        form = tuple(row['form'])
        if (len(form) != n+1 or any(type(v) is not int for v in form)
                or sum(map(abs, form)) >= 2**20 or 2*form[0]+sum(form[1:]) != 3 or canonical(form) != form):
            raise ValueError('bounded canonical centered integer count required')
        values = A @ np.asarray(form, dtype=np.int64)
        if np.any((values < 0) | (values > 3)):
            raise ValueError('recovered count failed complete-parent range replay')
        field = dict(form=form, complement=(3-form[0], *[-v for v in form[1:]]),
            low=bit_column(values & 1), high=bit_column(values//2), current=form in current_keys)
        state['fields'].append(field)
        groups.setdefault(affine.reduce(field['high'])[0], []).append(len(state['fields'])-1)
    fields = state['fields']; current = [i for i, f in enumerate(fields) if f['current']]
    if len(current) != len(current_keys) or not 3 <= len(fields) <= 128:
        raise ValueError('bounded count bank containing every current form required')
    score = lambda i: (max(map(abs, fields[i]['form'])), sum(map(abs, fields[i]['form'])), fields[i]['form'])
    state.update(current=current, representatives=sorted({*current, *(min(v, key=score) for v in groups.values())}))
    if modulus == 32768:
        source = ROOT/'research_results/compact_campaign_20261001/round2086/cosets.json'
        if sha(source) != '1a5ccb42e79b6cb46f07cb8cac9bf00d3f2e2aa2493a0a8a3bcd9a7e700193ac':
            raise ValueError('reviewed141-readout bank changed')
        saved = json.loads(source.read_bytes())
        if saved['parent_fingerprint'] != inverse_leaf_fingerprint(parent):
            raise ValueError('readout source uses another raw parent')
        state['source_hashes'][str(source.relative_to(ROOT))] = sha(source)
        add_wires(state, [row['form'] for row in saved['wires']], 'source141')
    else:
        available, added, audit = orbit_wires(parent, list(map(int, words)))
        forms = []
        for wire in (*available, *added):
            form = [wire['form']['constant']]+[0]*n
            for i, value in wire['form']['terms']:
                form[i+1] += value
            forms.append(form)
        add_wires(state, forms, 'source_bound_polarity_orbits'); state['wire_audit'] = audit
    return state
