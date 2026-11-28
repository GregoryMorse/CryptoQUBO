"""LP-free modular remainder screening before odd-divisor cell lifting.

An adjacent-root cell S-D*y in{0,1} needs a Boolean remainder r modulo D.
On an integer-invertible affine care minor, r is determined by Boolean minor
values b, and C*b must lie in{0,1}mod D on the WHOLE care. A shared residue
BDD tests these patterns exactly. The higher output coset is then predicted
by (C*b-r)/D mod2, independently of the eventual integer height lift.

Known real-affine Boolean roots are excluded: they predict only affine
outputs. A new modular remainder is not yet a range-valid cell or a leaf.
"""
from pathlib import Path
from threading import Timer
import argparse, hashlib, json, sys, time
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.certify_affine_root_enumeration import RangeBDD, replay_rup, explicit_empty_step
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.audit_higher_carry_cell import quadratic_space_separator
from scripts.polish_streaming_fixed_leaf import atomic_json


class ResidueBDD(RangeBDD):
    def encode_residue(self, terms, allowed, modulus):
        if not 2 <= modulus <= 14:
            raise ValueError('small reviewed modular remainder alphabet required')
        terms = tuple((int(x), int(w) % modulus) for x, w in terms if w % modulus)
        allowed = int(allowed) & ((1 << modulus)-1)
        if not terms:
            return self.truth if allowed & 1 else -self.truth
        if allowed == (1 << modulus)-1:
            return self.truth
        if not allowed:
            return -self.truth
        # RangeBDD shares this cache: residue masks are NOT integer bounds.
        key = ('residue', terms, allowed, modulus)
        if key in self.cache:
            return self.cache[key]
        x, w = terms[0]
        low = self.encode_residue(terms[1:], allowed, modulus)
        shifted = sum(((allowed >> ((v+w) % modulus)) & 1) << v for v in range(modulus))
        high = self.encode_residue(terms[1:], shifted, modulus)
        if low == high:
            result = low
        else:
            node = (x, low, high)
            if node not in self.nodes:
                if len(self.nodes) >= self.maximum_nodes:
                    raise ValueError('residue BDD node cap reached;not infeasibility')
                result = self.next_id
                self.next_id += 1
                self.nodes[node] = result
                for clause in ((-result,-x,high),(-result,x,low),
                               (result,-x,-high),(result,x,-low)):
                    self.add(clause)
            result = self.nodes[node]
        self.cache[key] = result
        return result


def modular_remainder_cnf(C, excluded, divisor):
    if (C.ndim != 2 or C.shape[1] > 41 or len(C) > 4096
            or divisor not in (3,5,7) or np.max(np.abs(C), initial=0) > 100000):
        raise ValueError('bounded exact odd-divisor care required')
    bdd = ResidueBDD(C.shape[1], maximum_nodes=240000)
    bdd.add([-1])
    for row in C:
        literal = bdd.encode_residue(tuple((j+1,int(v)) for j,v in enumerate(row)
                                          if j and int(v) % divisor), 3, divisor)
        bdd.add([literal])
    for values in excluded:
        if (len(values) != C.shape[1] or values[0]
                or any(v not in (0,1) for v in values)):
            raise ValueError('normalized Boolean minor values required')
        bdd.add([-(j+1) if v else j+1 for j,v in enumerate(values)])
    return bdd


def add_output_novelty(bdd, C, divisor, dual_indices, dual_offsets):
    """Canonical output parity needs only residues modulo2D,not height bits."""
    outputs=[]
    allowed=(1<<divisor)|(1<<(divisor+1))
    for row in C:
        outputs.append(bdd.encode_residue(tuple((j+1,int(v)) for j,v in enumerate(row)
                                               if j and int(v)%(2*divisor)),allowed,2*divisor))
    checks=[]
    for index in range(len(dual_offsets)-1):
        terms=[outputs[int(j)] for j in dual_indices[int(dual_offsets[index]):int(dual_offsets[index+1])]]
        if not terms:
            continue
        current=terms[0]
        for term in terms[1:]:
            value=bdd.next_id;bdd.next_id+=1
            for clause in ((-current,-term,-value),(current,term,-value),
                           (current,-term,value),(-current,term,value)):
                bdd.add(clause)
            current=value
        checks.append(current)
    bdd.add(checks)
    return dict(output_residue_modulus=2*divisor,complete_quadratic_dual_checks=len(checks))


def run(problem, roots, output, *, divisor=3, seconds=45, maximum=32, novelty_problem=None):
    from pysat.solvers import Solver
    if not 5 <= seconds <= 90 or not 1 <= maximum <= 256:
        raise ValueError('bounded exact modular remainder scan required')
    started = time.monotonic()
    with np.load(problem, allow_pickle=False) as f:
        A, N, minor, C = f['A'], f['inverse'], f['minor_rows'], f['C']
        metadata = json.loads(str(f['metadata']))
    pool = json.loads(roots.read_text())
    digest = hashlib.sha256(problem.read_bytes()).hexdigest()
    if (pool['source_problem_sha256'] != digest or minor[0] != 0
            or not np.array_equal(N @ A[minor], np.eye(A.shape[1], dtype=np.int64))
            or not np.array_equal(A @ N, C)):
        raise ValueError('source-bound integer-invertible care required')
    excluded = []
    for coeff in pool['root_coefficients']:
        if len(coeff) != A.shape[1] or any(type(v) is not int for v in coeff):
            raise ValueError('literal aligned real root required')
        truth = A @ np.asarray(coeff, dtype=np.int64)
        if truth[0] or np.any((truth != 0) & (truth != 1)):
            raise ValueError('invalid real Boolean root')
        excluded.append(tuple(map(int,truth[minor])))
    if len(set(excluded)) != len(excluded):
        raise ValueError('duplicate root exclusions')
    bdd = modular_remainder_cnf(C, excluded, divisor)
    novelty=None
    if novelty_problem is not None:
        with np.load(novelty_problem,allow_pickle=False)as f:
            bound=json.loads(str(f['metadata']))
            if (bound.get('root_problem_sha256')!=digest or not np.array_equal(f['A'],A)
                    or not np.array_equal(f['C'],C)):
                raise ValueError('novelty checks use a different actual root problem')
            novelty=add_output_novelty(bdd,C,divisor,f['dual_indices'],f['dual_offsets'])
    clauses = bdd.clauses
    result = dict(format='cryptoqubo.modular-Boolean-cell-remainders.v1',
                  status='bounded_modular_remainder_search_unresolved_NOT_infeasibility',
                  problem_sha256=digest, roots_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
                  source_metadata=metadata, divisor=divisor, care_rows=len(A), inputs=A.shape[1]-1,
                  excluded_real_roots=len(excluded), BDD_nodes=len(bdd.nodes),
                  CNF_variables=bdd.next_id-1,CNF_clauses=len(clauses), new_patterns=[],
                  novelty_requirement=novelty,
                  canonical_identity='R=C*b,r=R modD in{0,1};all feasible outputs have affine coset (R-r)/D mod2',
                  public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    columns = [bit_column(A[:,j]) for j in range(A.shape[1])]
    affine = BinarySpan(columns)
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as solver:
        timer = Timer(max(.01,seconds-(time.monotonic()-started)),solver.interrupt)
        timer.start()
        try:
            for _ in range(maximum):
                answer = solver.solve_limited(expect_interrupt=True)
                if answer is not True:
                    if answer is False:
                        # Dynamic nogoods are source clauses, not derivable steps.
                        # Rebuild a fresh proof problem containing them explicitly.
                        result['enumeration_solver_reported_complete'] = True
                    break
                model = {abs(v):int(v>0) for v in solver.get_model()}
                b = np.asarray([model[j+1] for j in range(C.shape[1])],dtype=np.int64)
                R = C @ b
                r = R % divisor
                if b[0] or np.any((r != 0) & (r != 1)) or tuple(map(int,b)) in excluded:
                    raise ValueError('modular remainder failed whole integer care')
                z = (R-r)//divisor
                literal = N @ b
                y = z % 2
                coset = affine.reduce(bit_column(y))[0]
                separator,audit = quadratic_space_separator(A,y)
                if novelty is not None and separator is None:
                    raise ValueError('residue novelty CNF accepted an old quadratic function')
                direct = None
                if int(z.min()) >= 0 and int(z.max()) <= 1:
                    direct = literal
                elif int(z.min()) >= -1 and int(z.max()) <= 0:
                    direct = -literal.copy()
                    direct[0] += 1
                if direct is not None:
                    values = A @ direct
                    if (np.any(~np.isin(values,[0,1,divisor,divisor+1]))
                            or not np.array_equal(values//divisor,y)):
                        raise ValueError('direct lift failed exact output identity')
                result['new_patterns'].append(dict(minor_remainder=list(map(int,b)),
                    interpolating_form=list(map(int,literal)),height_range=[int(z.min()),int(z.max())],
                    output_affine=not bool(coset),outside_full_quadratic_space=not audit['inside_full_affine_quadratic_space'],
                    separating_care_rows=audit.get('separating_care_rows'),direct_integer_cell=None if direct is None else list(map(int,direct))))
                nogood=[-(j+1) if v else j+1 for j,v in enumerate(b)]
                clauses.append(nogood);solver.add_clause(nogood)
                result['seconds']=time.monotonic()-started;atomic_json(output,result)
                if direct is not None and separator:
                    result['status']='direct_new_odd_divisor_cell_REQUIRES_independent_audit_and_carry_composition'
                    break
        finally:
            timer.cancel()
    if result.get('enumeration_solver_reported_complete'):
        with Solver(name='g4',bootstrap_with=clauses,with_proof=True) as solver:
            timer=Timer(max(.01,seconds-(time.monotonic()-started)),solver.interrupt);timer.start()
            try: answer=solver.solve_limited(expect_interrupt=True)
            finally: timer.cancel()
            if answer is False:
                lines=explicit_empty_step(solver.get_proof());path=output.with_suffix('.drup')
                path.write_text('\n'.join(lines)+'\n')
                checked=replay_rup(clauses,lines,bdd.next_id-1)
                result.update(status='complete_modular_remainder_census_independently_RUP_verified',
                              proof_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),independent_replay=checked)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print(dict(status=result['status'],patterns=len(result['new_patterns']),seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('problem','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--divisor',type=int,default=3);p.add_argument('--seconds',type=float,default=45);p.add_argument('--maximum',type=int,default=32)
    p.add_argument('--novelty-problem',type=Path)
    a=p.parse_args();run(a.problem,a.roots,a.output,divisor=a.divisor,seconds=a.seconds,maximum=a.maximum,novelty_problem=a.novelty_problem)
