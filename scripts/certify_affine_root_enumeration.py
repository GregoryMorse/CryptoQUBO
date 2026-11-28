"""Independent SAT/RUP census certificate for a unimodular Boolean-root chart.

Rebuild signed integer range constraints as a shared exact Shannon BDD, then
exclude each freshly checked enumerated minor-value word. Glucose4 produces
an UNSAT proof; Minisat22 checks every addition by unit propagation only.
Completeness concerns THIS parent care's real affine Boolean functions only.
It is not a QUBO, gate-count, nonlinear-coordinate, or all-width lower bound.
"""
from pathlib import Path
from threading import Timer
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


class RangeBDD:
    def __init__(self,variables,maximum_nodes=250000):
        self.truth=variables+1;self.next_id=self.truth+1;self.maximum_nodes=maximum_nodes
        self.clauses=[[self.truth]];self.cache={};self.nodes={}

    def add(self,clause):
        values=set(map(int,clause))
        if self.truth in values or any(-a in values for a in values):return
        values.discard(-self.truth);self.clauses.append(sorted(values,key=lambda a:(abs(a),a)))

    def encode(self,terms,lo,hi):
        terms=tuple((int(x),int(w))for x,w in terms if w);minimum=sum(min(0,w)for _,w in terms);maximum=sum(max(0,w)for _,w in terms)
        if hi<minimum or lo>maximum:return -self.truth
        if lo<=minimum and hi>=maximum:return self.truth
        lo=max(lo,minimum);hi=min(hi,maximum);key=(terms,lo,hi)
        if key in self.cache:return self.cache[key]
        x,w=terms[0];rest=terms[1:];low=self.encode(rest,lo,hi);high=self.encode(rest,lo-w,hi-w)
        if low==high:result=low
        else:
            node=(x,low,high)
            if node in self.nodes:result=self.nodes[node]
            else:
                if len(self.nodes)>=self.maximum_nodes:raise ValueError('BDD node RAM guard reached;not an infeasibility result')
                result=self.next_id;self.next_id+=1;self.nodes[node]=result
                for clause in((-result,-x,high),(-result,x,low),(result,-x,-high),(result,x,-low)):self.add(clause)
        self.cache[key]=result;return result


def root_cnf(C,excluded):
    if C.ndim!=2 or C.shape[1]>64 or len(C)>4096 or np.max(np.abs(C),initial=0)>100000:raise ValueError('bounded exact affine chart required')
    bdd=RangeBDD(C.shape[1]);bdd.add([-1])
    for row in C:
        # Minor coordinate0 is fixed0,so its contribution can be dropped.
        literal=bdd.encode(tuple((j+1,int(w))for j,w in enumerate(row)if j and w),0,1);bdd.add([literal])
    for word in excluded:
        if len(word)!=C.shape[1]or word[0]or any(v not in(0,1)for v in word):raise ValueError('literal normalized minor-value vector required')
        bdd.add([-(j+1)if v else j+1 for j,v in enumerate(word)])
    return bdd


def explicit_empty_step(lines):
    """G4 may omit the empty step when bootstrap already unit-conflicts.

    Appending it is only a proof request:the independent RUP checker must
    still derive the contradiction. A false solver status cannot pass this.
    """
    lines=list(lines)
    if not any(line.strip()=='0'for line in lines):lines.append('0')
    return lines


def replay_rup(clauses,lines,variables):
    from pysat.solvers import Solver
    additions=0;deletions=0;empty=False;unit_conflict=False
    with Solver(name='m22')as solver:
        # Some PySAT backends report propagate([]) as trivially consistent
        # after a contradiction was ALREADY detected while adding clauses.
        # Preserve that native add-clause/unit-propagation result explicitly.
        # No solve call or solver UNSAT status is used as a proof substitute.
        for clause in clauses:
            if not solver.add_clause(clause,no_return=False):unit_conflict=True
        for line in lines:
            fields=line.split()
            if not fields or fields[0]=='c':continue
            if fields[0]=='d':deletions+=1;continue
            values=list(map(int,fields))
            if not values or values[-1]!=0 or 0 in values[:-1]or any(abs(a)>variables for a in values[:-1]):raise ValueError('literal source-bounded RUP clause required')
            clause=values[:-1];consistent=False
            if not unit_conflict:consistent,_=solver.propagate(assumptions=[-a for a in clause])
            if consistent:raise ValueError('independent unit-propagation replay rejected proof addition')
            if not solver.add_clause(clause,no_return=False):unit_conflict=True
            additions+=1;empty|=not clause
    if not empty:raise ValueError('no independently derived empty clause')
    return dict(backend='Minisat22 unit propagation only;no solve calls',additions=additions,ignored_deletions=deletions,empty_clause_verified=True)


def run(source,roots,output,*,seconds=55):
    from pysat.solvers import Solver
    if not 5<=seconds<=120:raise ValueError('bounded SAT/RUP census budget required')
    started=time.monotonic();saved=json.loads(roots.read_text())
    if saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('source-bound root census required')
    with np.load(source,allow_pickle=False)as f:A=f['A'];inverse=f['inverse'];C=f['C'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
    if not np.array_equal(inverse@A[minor],np.eye(A.shape[1],dtype=np.int64))or not np.array_equal(A@inverse,C):raise ValueError('unimodular arithmetic recognition failed fresh replay')
    excluded=[];seen=set()
    for row in saved['root_coefficients']:
        if len(row)!=A.shape[1]or any(type(v)is not int for v in row):raise ValueError('literal aligned root coefficients required')
        coefficients=np.asarray(row,dtype=np.int64);truth=A@coefficients;word=tuple(map(int,truth[minor]))
        if truth[0]or np.any((truth!=0)&(truth!=1))or not np.array_equal(C@np.asarray(word),truth)or word in seen:raise ValueError('invalid duplicate or nonnormalized root')
        excluded.append(word);seen.add(word)
    bdd=root_cnf(C,excluded);clauses=bdd.clauses
    report=dict(format='cryptoqubo.independent-unimodular-affine-root-census.v1',status='census_SAT_check_unresolved_NOT_complete',
        source_problem_sha256=saved['source_problem_sha256'],root_result_sha256=hashlib.sha256(roots.read_bytes()).hexdigest(),
        source_care_sha256=meta['source_sha256'],normalized_roots=len(excluded),nonconstant_roots=len(excluded)-1,
        affine_coordinates=A.shape[1]-1,complete_care_rows=len(A),BDD_nodes=len(bdd.nodes),CNF_variables=bdd.next_id-1,CNF_clauses=len(clauses),
        all_returned_roots_freshly_integer_replayed=True,all_real_affine_roots_integral_by_unimodular_minor=True,
        scope='All real affine Boolean functions on this fixed complete care,modulo complement. Not all nonlinear functions,other parents,or any QUBO infeasibility.',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report)
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as solver:
        timer=Timer(max(.01,seconds-(time.monotonic()-started)),solver.interrupt);timer.start()
        try:answer=solver.solve_limited(expect_interrupt=True)
        finally:timer.cancel()
        if answer is False:
            lines=explicit_empty_step(solver.get_proof());proof=output.with_suffix('.drup');proof.write_text('\n'.join(lines)+'\n')
            checked=replay_rup(clauses,lines,bdd.next_id-1)
            report.update(status='complete_affine_Boolean_root_census_independently_RUP_verified',proof=proof.as_posix(),
                proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),independent_replay=checked)
        elif answer:
            assignment={abs(v):int(v>0)for v in solver.get_model()};word=np.asarray([assignment[j+1]for j in range(C.shape[1])],dtype=np.int64)
            coefficients=inverse@word;truth=A@coefficients
            if np.any((truth!=0)&(truth!=1)):raise ValueError('SAT counterexample failed fresh root replay')
            report.update(status='new_exact_root_FOUND_census_was_incomplete',new_root_coefficients=list(map(int,coefficients)))
    report['seconds']=time.monotonic()-started;atomic_json(output,report);print({k:report[k]for k in('status','normalized_roots','BDD_nodes','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','roots','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=55);a=p.parse_args();run(a.source,a.roots,a.output,seconds=a.seconds)
