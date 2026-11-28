"""Find unseen affine Boolean readouts without enumerating2**minor_rank.

On complete supplied antipodal care and an integer-unimodular minor, every
nonconstant integer-affine Boolean readout has center1 and is determined by
Boolean minor values. Normalize its first minor value0 modulo complement.
All positives check every care row. Library completeness requires a rebuilt
source-CNF RUP proof after excluding ONLY independently verified readouts.
"""
from threading import Timer
import hashlib
import json
import sys
import time
import numpy as np
from compiler.gray_count_range import validate
from compiler.weighted_range_cnf import WeightedRangeCNF


def minor_pattern(problem, form):
    d = problem['A'].shape[1]
    if (len(form) != d or any(type(v) is not int for v in form)
            or sum(map(abs, form)) >= 2**40 or 2*form[0]+sum(form[1:]) != 1):
        raise ValueError('bounded centered integer Boolean form required')
    values = problem['A'] @ np.asarray(form, dtype=np.int64)
    if np.any((values != 0) & (values != 1)):
        raise ValueError('excluded readout is not Boolean on the complete supplied care')
    bits = tuple(map(int, values[problem['minor_rows']]))
    return tuple(1-v for v in bits) if bits[0] else bits


def validate_antipodal(problem):
    validate(problem, np.zeros(len(problem['A']), dtype=np.int64))
    B = problem['A'][:, 1:]; n = B.shape[1]
    words = [sum(int(v) << j for j, v in enumerate(row)) for row in B]
    unique = set(words); mask = (1 << n)-1
    if len(unique) != len(words) or any(mask ^ w not in unique for w in words):
        raise ValueError('distinct complete antipodal care required for center1 completeness')


def fingerprint(problem, known):
    validate_antipodal(problem)
    patterns = sorted({minor_pattern(problem, f) for f in known})
    digest = hashlib.sha256(str((problem['A'].shape, problem['minor_rows'], patterns)).encode('ascii'))
    for key in ('A', 'C', 'numerator'):
        digest.update(np.asarray(problem[key], dtype='<i8').tobytes())
    return digest.hexdigest()


def base(problem, patterns):
    d = problem['A'].shape[1]
    cnf = WeightedRangeCNF(d, maximum_variables=120000)
    cnf.add([-1])
    center = 2*problem['numerator'][0]+problem['numerator'][1:].sum(axis=0)
    cnf.add([cnf.encode(tuple((j+1, int(w)) for j, w in enumerate(center) if w), 1, 1)])
    for bits in patterns:
        if len(bits) != d or bits[0] or any(type(v) is not int or v not in (0, 1) for v in bits):
            raise ValueError('normalized literal excluded minor word required')
        cnf.add([-(j+1) if bit else j+1 for j, bit in enumerate(bits)])
    return cnf


def add_height(cnf, problem, index):
    cnf.add([cnf.encode(tuple((j+1, int(w)) for j, w in enumerate(problem['C'][index]) if w), 0, 1)])


def cnf_digest(cnf):
    return hashlib.sha256(json.dumps([cnf.top, sorted(cnf.clauses)], separators=(',', ':')).encode('ascii')).hexdigest()


def replay(problem, known, record):
    from scripts.certify_affine_root_enumeration import replay_rup
    if (record.get('status') != 'exact_affine_Boolean_bank_complete_mod_complement'
            or record.get('source_fingerprint') != fingerprint(problem, known)):
        raise ValueError('matching source-bound Boolean bank completeness proof required')
    patterns = sorted({minor_pattern(problem, f) for f in known})
    found = [minor_pattern(problem, f) for f in record['new_forms']]
    if len(set((*patterns, *found))) != len(patterns)+len(found):
        raise ValueError('new readout exclusions duplicate known or prior functions')
    cnf = base(problem, [*patterns, *found])
    rows = record['encoded_height_rows']
    if (len(rows) != len(set(rows)) or len(rows) > 8192
            or any(type(i) is not int or not 0 <= i < len(problem['C']) for i in rows)):
        raise ValueError('distinct bounded source height rows required')
    for i in rows:
        add_height(cnf, problem, i)
    lines = record['proof_lines']
    if (cnf.top != record['SAT_variables'] or len(cnf.clauses) != record['SAT_clauses']
            or cnf_digest(cnf) != record['source_CNF_sha256']
            or cnf.top > 30000 or len(cnf.clauses) > 120000
            or len(lines) > 20000 or sum(map(len, lines)) > 2**22):
        raise ValueError('bounded exact rebuilt Boolean-bank CNF/proof required')
    return replay_rup(cnf.clauses, lines, cnf.top)


def audit(problem, known, *, seconds=30, maximum_new=64):
    from pysat.solvers import Solver
    from scripts.certify_affine_root_enumeration import explicit_empty_step, replay_rup
    if not .1 <= seconds <= 90 or not 1 <= maximum_new <= 128:
        raise ValueError('finite readout-bank audit budget required')
    source = fingerprint(problem, known); started = time.monotonic(); deadline = started+seconds
    patterns = sorted({minor_pattern(problem, f) for f in known}); excluded = set(patterns)
    cnf = base(problem, patterns); d = problem['A'].shape[1]
    report = dict(status='Boolean_bank_audit_unresolved_NOT_complete', source_fingerprint=source,
        supplied_care_rows=len(problem['A']), known_classes=len(patterns), new_forms=[],
        encoded_height_rows=[], iterations=0, bank_complete=False, physical_variables_added=0,
        scope='Every NONCONSTANT INTEGER-affine Boolean readout on THIS supplied complete antipodal/unimodular care,modulo complement. Not modular-only readouts or arbitrary coordinates.')
    backend = 'g4' if sys.platform != 'win32' else 'm22'; used = set()
    with Solver(name=backend, bootstrap_with=cnf.clauses, with_proof=backend == 'g4') as solver:
        cursor = len(cnf.clauses)
        for iteration in range(2048):
            report['iterations'] = iteration+1
            left = deadline-time.monotonic()
            if left < .01 or len(report['new_forms']) >= maximum_new:
                break
            timer = Timer(left, solver.interrupt); timer.start()
            try:
                answer = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel(); solver.clear_interrupt()
            if answer is None:
                break
            if answer is False:
                report['status'] = 'Boolean_bank_native_UNSAT_NOT_independently_certified'
                if backend == 'g4' and cnf.top <= 30000 and len(cnf.clauses) <= 120000:
                    lines = explicit_empty_step(solver.get_proof())
                    if len(lines) <= 20000 and sum(map(len, lines)) <= 2**22:
                        try:
                            proof = replay_rup(cnf.clauses, lines, cnf.top)
                        except ValueError as error:
                            report['proof_replay_error'] = str(error)
                        else:
                            report.update(status='exact_affine_Boolean_bank_complete_mod_complement', bank_complete=True,
                                proof_lines=lines, source_CNF_sha256=cnf_digest(cnf), independent_RUP=proof)
                break
            assignment = {abs(v): int(v > 0) for v in solver.get_model()}
            bits = tuple(assignment.get(j+1, 0) for j in range(d))
            if bits[0] or bits in excluded:
                raise ValueError('SAT violated normalization or a verified readout exclusion')
            values = problem['C'] @ np.asarray(bits, dtype=np.int64)
            bad = np.flatnonzero((values != 0) & (values != 1))
            if not len(bad):
                form = list(map(int, problem['numerator'] @ np.asarray(bits, dtype=np.int64)))
                if minor_pattern(problem, form) != bits:
                    raise ValueError('new Boolean readout failed full-care affine replay')
                report['new_forms'].append(form); excluded.add(bits)
                cnf.add([-(j+1) if bit else j+1 for j, bit in enumerate(bits)])
            else:
                if any(int(i) in used for i in bad):
                    raise ValueError('SAT violated an already encoded Boolean height row')
                severity = np.maximum(-values[bad], values[bad]-1)
                strongest = bad[np.argsort(-severity, kind='stable')[:16]]
                spread = bad[np.linspace(0, len(bad)-1, min(16, len(bad)), dtype=int)]
                try:
                    for i in dict.fromkeys(map(int, np.concatenate((strongest, spread)))):
                        add_height(cnf, problem, i); used.add(i); report['encoded_height_rows'].append(i)
                except ValueError as error:
                    if 'guard' not in str(error):
                        raise
                    report.update(status='Boolean_bank_CNF_guard_NOT_complete', encoding_error=str(error)); break
            if len(cnf.clauses) > 500000:
                report['status'] = 'Boolean_bank_clause_guard_NOT_complete'; break
            for clause in cnf.clauses[cursor:]:
                solver.add_clause(clause)
            cursor = len(cnf.clauses)
        report.update(SAT_variables=cnf.top, SAT_clauses=len(cnf.clauses), SAT_backend=backend,
                      total_verified_classes=len(patterns)+len(report['new_forms']))
    report['seconds'] = time.monotonic()-started
    if report['bank_complete']:
        report['rebuilt_source_independent_RUP'] = replay(problem, known, report)
    return report
