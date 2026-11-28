"""Source-bound prime polishing with exact, freely selected zero witnesses.

This is not a radix census. Every search starts from a separately audited
catalog leaf, keeps its ports, and permits ALL valid representatives. A
timeout is not an exclusion, and an unchanged warm start is not a gain.
"""
from pathlib import Path
import argparse
import hashlib
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from scripts.exactify_fixed_modular_candidate import lazy_fixed_codebook_integer_qubo
from scripts.polish_streaming_fixed_leaf import atomic_json, physical_score
from scripts.verify_affine_streaming_leaf import verify_affine_leaf


def run(catalog, output, modulus, seconds=55):
    if output.exists() or modulus not in (43, 53, 59, 61):
        raise ValueError('fresh reviewed prime experiment required')
    began = time.monotonic()
    entry = load_modular_cache(catalog)[modulus, 1, False]
    if entry[7] or len(entry[2]) + len(entry[3]) > 18:
        raise ValueError('bounded aux-free source required')
    source = dict(status='sat', mode='product', modulus=modulus, target=1,
                  left_offset=0, right_offset=0, left_basis=list(entry[2]),
                  right_basis=list(entry[3]), auxiliary_bits=0,
                  coefficients=list(entry[6]))
    audit = verify_affine_leaf(source)
    old_score = physical_score(entry[6])
    problem = ExistentialModularMultiplicationProblem(
        modulus, 1, tuple(entry[2]), tuple(entry[3]))
    report = dict(format='cryptoqubo.warm-prime-exact-groups.v1',
                  status='running', modulus=modulus,
                  source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
                  source_record=source, source_audit=audit,
                  old_physical_score=list(old_score),
                  complete_verified_warm_start=True,
                  all_arithmetic_representatives_eligible=True,
                  production_catalog_mutated=False)
    atomic_json(output, report)
    answer = lazy_fixed_codebook_integer_qubo(
        problem, None, coefficient_bound=old_score[0],
        constant_bound=max(abs(entry[6][-1]), old_score[0] * problem.n * (problem.n + 1) // 2),
        timeout=seconds, seed=modulus, threads=1, soft_memory_limit_gb=2,
        initial_rows=4096, separation_batch=1024,
        candidate_groups=problem.semantic_groups(),
        initial_coefficients=tuple(map(int, entry[6])),
        minimize_max_coefficient=True)
    report.update(status='bounded_search_finished_NOT_general_infeasibility',
                  solver_status=answer.status, solver_message=answer.message)
    if answer.coefficients:
        candidate = dict(source, coefficients=list(map(int, answer.coefficients)))
        candidate_audit = verify_affine_leaf(candidate)
        new_score = physical_score(answer.coefficients)
        report.update(candidate=candidate, candidate_audit=candidate_audit,
                      new_physical_score=list(new_score),
                      strict_physical_gain=new_score < old_score,
                      strict_peak_coefficient_gain=new_score[0] < old_score[0])
    report['seconds'] = time.monotonic() - began
    atomic_json(output, report)
    print(modulus, answer.status, report.get('new_physical_score'), report['seconds'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--catalog', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--modulus', type=int, required=True)
    parser.add_argument('--seconds', type=float, default=55)
    args = parser.parse_args()
    run(args.catalog, args.output, args.modulus, args.seconds)
