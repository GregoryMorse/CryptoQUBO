"""Publicly certify any count-cardinality discovery; never write live catalogs."""
from pathlib import Path
from compiler.general_count_dyadic_lift import construct, attach
from compiler.count_bank_coefficient_selection import prepare, solve
from compiler.certified_cell_gauge import zero_word_gauge_choice, gauged_lift
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import verify_shared_leaf_certificate, shared_leaf_rank, metrics, inverse_leaf_fingerprint

ROOT = Path(__file__).resolve().parents[1]


def materialize(parent, forms, phase):
    plain = attach(parent, construct(parent, forms, phase))
    plain['verification'] = verify_shared_leaf_certificate(plain)
    gauge, census = zero_word_gauge_choice(plain, plain['verification']['all_zero_words'])
    transformed = gauged_lift(plain, gauge)
    if shared_leaf_rank(transformed) < shared_leaf_rank(plain):
        transformed['verification'] = verify_shared_leaf_certificate(transformed)
        return transformed, census
    return plain, census


def admit_private(report, point, new_forms, state, environment, output):
    atomic_json(output.parent/'full_care_point.json', point)
    plain, census = materialize(state['parent'], point['count_forms'], point['phase'])
    path = output.parent/'raw_candidate.json'
    atomic_json(path, plain)
    report['raw_candidate'] = dict(path=path.relative_to(ROOT).as_posix(), fingerprint=inverse_leaf_fingerprint(plain),
        variables=plain['variables'], metrics=metrics(plain), gauge_census=census)
    atomic_json(output, report)
    pool = [*[list(f['form']) for f in state['fields']], *new_forms]
    selection = prepare(state['B'], state['carry'], pool, state['parent']['coefficients'])
    result = solve(selection, environment, seconds=25)
    report['coefficient_selection'] = result
    p = result['point']
    polished, census = materialize(state['parent'], p['forms'], p['phase'])
    polished_path = output.parent/'polished_candidate.json'
    atomic_json(polished_path, polished)
    report['polished_candidate'] = dict(path=polished_path.relative_to(ROOT).as_posix(), fingerprint=inverse_leaf_fingerprint(polished),
        variables=polished['variables'], metrics=metrics(polished), gauge_census=census)
    best, selected_path = min(((plain, path), (polished, polished_path)), key=lambda x: shared_leaf_rank(x[0]))
    if shared_leaf_rank(best) < shared_leaf_rank(state['leaf']):
        report['useful_candidate'] = dict(path=selected_path.relative_to(ROOT).as_posix(), fingerprint=inverse_leaf_fingerprint(best),
            variables=best['variables'], metrics=metrics(best),
            public_typed_proof_verified=True, independent_admission_STILL_required=True)
    atomic_json(output, report)
