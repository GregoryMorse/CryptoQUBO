"""Score all recovered35-port count geometries, not just the first success."""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from compiler.binary_minor_count_range import solve
from compiler.integer_count_range import prepare, verify
from compiler.affine_count_circuit import literal
from compiler.general_count_dyadic_lift import construct, attach
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.probe_physical_majority_recharts import scored_rank
from scripts.probe_lazy_count_band import count_columns
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import (SHARED_CATALOG, verify_shared_leaf_certificate,
    inverse_leaf_fingerprint, shared_leaf_rank, metrics)


def run(output):
    if output.exists() or sha(SHARED_CATALOG) != '497fba781f75217c0b1281e31ec13b3b5ffc0555780a1cf01ef46330bed9bfb5':
        raise ValueError('fresh reviewed35-port portfolio refinement required')
    start = time.monotonic()
    base = ROOT/'research_results/compact_campaign_20261001'
    archived = base/'round2020/catalog_before_general_count/qubo_mod_n_eq_k_shared_decoders.json'
    if sha(archived) != '197907a8f71708d65b49a92f5d44e6ac46a58a2101911fdf7f423794ec10bc79':
        raise ValueError('immutable six-cell source snapshot changed')
    source = next(p for p in json.loads(archived.read_bytes())['entries'] if p['modulus'] == 16384)
    payload = source['affine_port_lift']
    parent, cells = payload['parent'], payload['cells']
    proof = verify_shared_leaf_certificate(parent)
    parent['verification'] = proof
    zeros = np.asarray(proof['all_zero_words'], dtype=np.uint64)
    n = parent['variables']
    B = ((zeros[:, None] >> np.arange(n, dtype=np.uint64)) & 1).astype(np.int64)
    A = np.column_stack((np.ones(len(B), dtype=np.int64), B))
    old = count_columns(cells, B)
    affine = BinarySpan(((1 << len(B))-1, *(bit_column(B[:, i]) for i in range(n))))
    known = {}
    source_forms = []
    for cell in cells:
        form = np.zeros(n+1, dtype=np.int64)
        for j, port in enumerate(cell['inputs']):
            port = literal(port, cell['phase'] >> j & 1)
            form[0] += port['constant']
            for i, value in port['terms']:
                form[i+1] += value
        form = tuple(map(int, form))
        source_forms.append(form)
        mask = sum((v & 1) << i for i, v in enumerate(form[1:]))
        known[mask] = dict(form=list(form), status='known_source_count')
    refined = json.loads((base/'round2014/ranges.json').read_bytes())
    for record in refined['records']:
        if record['result']['form'] is not None:
            known[record['parity_mask']] = record['result']
    geometries = json.loads((base/'round2012/roots.json').read_bytes())['geometry_seeds']
    problem = prepare(B)
    extra = []
    for mask in sorted({m for g in geometries for m in g['parity_masks'] if m not in known}):
        result = solve(problem, tuple(mask >> i & 1 for i in range(n)), seconds=5)
        result.pop('proof_lines', None)
        known[mask] = result
        extra.append(dict(mask=mask, result=result))
    current = next(p for p in json.loads(SHARED_CATALOG.read_bytes())['entries'] if p['modulus'] == 16384)
    best_rank = shared_leaf_rank(current)
    best = None
    records = []
    seen = set()
    for geometry in geometries:
        selected, masks = geometry['selected'], geometry['parity_masks']
        if not all(known[m]['form'] is not None for m in masks):
            continue
        replacements = [known[m]['form'] for m in masks]
        forms = [list(f) for j, f in enumerate(source_forms) if j not in selected]+replacements
        signature = tuple(map(tuple, forms))
        if signature in seen:
            continue
        seen.add(signature)
        for form in forms:
            if not verify(problem, tuple(v % 2 for v in form[1:]), tuple(form)):
                raise ValueError('portfolio count lost complete range')
        count_values = [A@np.asarray(f, dtype=np.int64) for f in forms]
        parity = ((A@np.asarray(replacements[0], dtype=np.int64))//2) ^ ((A@np.asarray(replacements[1], dtype=np.int64))//2)
        remainder, delta = affine.reduce(bit_column(parity ^ (sum(old[j] for j in selected) % 2)))
        if remainder:
            raise ValueError('portfolio phase does not match full source carry')
        phase = [a ^ (delta >> i & 1) for i, a in enumerate(payload['phase'])]
        point = attach(parent, construct(parent, forms, phase))
        words = zeros.copy()
        for j, values in enumerate(count_values):
            words |= (values//2).astype(np.uint64) << (n+j)
        words = np.concatenate((words, words | np.uint64(1 << (point['variables']-1))))
        gauge, polish = zero_word_gauge_choice(point, words)
        rank = scored_rank(point, gauge, polish)
        records.append(dict(selected=selected, masks=masks, zero_gauge=gauge,
                            rank=list(rank), complete_parent_ranges_replayed=True))
        if rank < best_rank:
            best_rank = rank
            best = gauged_lift(point, gauge)
    report = dict(status='finite35_port_count_portfolio_scored', source_catalog_sha256=sha(SHARED_CATALOG),
        records=records, additional_range_fits=extra, candidate=None,
        coefficient_search_used=False, all_complement_gauges_NOT_claimed_only_complete_zero_gauges=True,
        catalog_mutated=False, uniform_linear_compiler_proved=False)
    if best is not None:
        best['verification'] = verify_shared_leaf_certificate(best)
        best['metrics'] = metrics(best)
        if shared_leaf_rank(best) != best_rank or best['verification']['unit_pairs'] != 8192:
            raise ValueError('best portfolio material fails independent typed replay')
        report.update(status='verified35_port_count_portfolio_improvement', candidate=best)
    report['seconds'] = time.monotonic()-start
    atomic_json(output, report)
    print('COUNT_PORTFOLIO', None if best is None else best['metrics'], 'candidates', len(records), 'seconds', report['seconds'], flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, required=True)
    run(p.parse_args().output)
