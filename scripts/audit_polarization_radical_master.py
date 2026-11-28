"""Verify every all-difference master constraint by exact polar-kernel algebra."""
from pathlib import Path
from itertools import combinations
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
from scripts.audit_joint_retained_problems import source_case, audit
from scripts.audit_retained_geometry_height import span, replay_proof
from scripts.search_polarization_radical_master import encode_cut
from scripts.weighted_interval_cnf import WeightedCNF
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_kernel(rows, n):
    basis = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p not in basis: basis[p] = row; break
            row ^= basis[p]
    for p in sorted(basis):
        for q in basis:
            if q > p and basis[q] >> p & 1: basis[q] ^= basis[p]
    return [1 << j | sum((1 << p) for p, row in basis.items() if row >> j & 1)
            for j in range(n) if j not in basis]


def run(base, source, report, output):
    started = time.monotonic(); saved = json.loads(report.read_text())
    if saved['source_problem_sha256'] != hashlib.sha256(source.read_bytes()).hexdigest(): raise ValueError('model changed')
    model = audit(source, source_case(base))
    with np.load(source, allow_pickle=False) as f:
        a = {k: f[k] for k in f.files if k != 'metadata'}
    unpack = lambda row: sum(int(v) << (64 * j) for j, v in enumerate(row))
    n = a['inverse_numerator'].shape[0] - 1; pairs = list(combinations(range(n), 2))
    quad = [unpack(row) for row in a['quadratic']]; linear = [unpack(row) for row in a['linear']]; target = unpack(a['target'])
    cnf = WeightedCNF(n); variables = list(range(1, n + 1)); seen = set(); kernel_equations = 0
    for cut in saved['cuts']:
        w = cut['dual']
        if w in seen or any((w & v).bit_count() & 1 for v in linear): raise ValueError('duplicate dual or free retained column not annihilated')
        seen.add(w); coefficients = [(i, j) for (i, j), q in zip(pairs, quad) if (w & q).bit_count() & 1]
        rows = [0] * n
        for i, j in coefficients: rows[i] ^= 1 << j; rows[j] ^= 1 << i
        if span(rows) != span(cut['polar_rows']): raise ValueError('stored polar equations do not span the literal polar matrix')
        kernel = independent_kernel(rows, n)
        if len(kernel) != cut['radical_dimension']: raise ValueError('radical dimension changed')
        for k in kernel:
            if any((k & row).bit_count() & 1 for row in rows): raise ValueError('independent radical basis invalid')
            quadratic = sum((k >> i & 1) * (k >> j & 1) for i, j in coefficients) & 1
            if ((cut['radical_character'] & k).bit_count() & 1) != quadratic:
                raise ValueError('linear character does not represent the quadratic form on the radical')
            kernel_equations += 1
        if cut['target_character'] != ((w & target).bit_count() & 1): raise ValueError('target character changed')
        encode_cut(cnf, variables, cut)
    native=saved.get('format')=='cryptoqubo.native-XOR-radical-master.v1'
    file = report.with_suffix('.cnf')
    expected = [f'p cnf {cnf.top} {len(cnf.clauses)}', *(' '.join(map(str, c)) + ' 0' for c in cnf.clauses)]
    if native:
        from scripts.search_native_xor_radical_master import NativeParityMaster
        class Recorder:
            def add_clause(self,c):pass
            def add_xor_clause(self,variables,rhs):pass
        nm=NativeParityMaster(Recorder(),n)
        for cut in saved['cuts']:nm.add_cut(cut)
        if(nm.top!=saved['native_variables']or nm.xors!=saved['native_XOR_clauses']or nm.clauses!=saved['native_OR_clauses']):
            raise ValueError('native-XOR formula accounting differs from exact parity definitions')
        file=output.with_suffix('.translated.cnf');file.parent.mkdir(parents=True,exist_ok=True);file.write_text('\n'.join(expected)+'\n')
    elif file.read_text().splitlines() != expected or hashlib.sha256(file.read_bytes()).hexdigest() != saved['final_CNF_sha256']:
        raise ValueError('master proof premise CNF differs from exact radical cuts')
    proof = None
    if saved['status'] == 'solver_reported_all_two_count_geometry_UNSAT_REQUIRES_proof_replay':
        path = report.with_suffix('.drup')
        if hashlib.sha256(path.read_bytes()).hexdigest() != saved['proof_sha256']: raise ValueError('proof changed')
        proof = replay_proof(cnf.clauses, path.read_text().splitlines(), cnf.top)
    result = dict(format='cryptoqubo.independent-radical-master-audit.v1',
        status='all_radical_cuts_exactly_verified_NOT_a_feasibility_decision' if proof is None else 'independently_verified_two_count_geometry_UNSAT',
        model=model, cuts=len(seen), exact_radical_basis_character_equations=kernel_equations,
        kernel_additivity_by_vanishing_polar_form=True,
        each_cut_necessary_for_ANY_two_count_difference=True, full_exported_CNF_reconstructed=True,
        native_XOR_translation=native,native_solver_UNSAT_NOT_independently_proved=native and 'UNSAT'in saved['status'],
        RUP=proof, report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),
        public_modular_catalog_mutated=False, uniform_linear_compiler_proved=False, seconds=time.monotonic() - started)
    atomic_json(output, result); print({k: result[k] for k in ('status', 'cuts', 'seconds')}, flush=True); return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('base', 'source', 'report', 'output'): p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args(); run(a.base, a.source, a.report, a.output)
