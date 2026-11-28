"""Native-XOR/Gaussian solver for exact retained-count radical constraints.

Each distinct linear parity uses one native XOR,not a binary XOR CNF tree.
The input constraints and every learned dual are exactly replayed. A native
solver UNSAT remains solver-reported until an independent proof is available.
All variables here are offline search variables,not final QUBO auxiliaries.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_retained_geometry_height import packed
from scripts.search_polarization_radical_master import (
    radical_cut,cut_accepts,differential_columns,low_rank_separators,ExactCutBank)
from scripts.probe_retained_polarization import differential_solution,quadratic_value
from scripts.polish_streaming_fixed_leaf import atomic_json


class NativeParityMaster:
    def __init__(self,solver,variables,*,maximum_variables=500000):
        self.solver=solver;self.variables=variables;self.top=variables;self.maximum=maximum_variables
        self.top+=1;self.truth=self.top;solver.add_clause([self.truth]);self.parities={0:-self.truth}
        self.clauses=1;self.xors=0

    def parity(self,mask):
        if mask in self.parities:return self.parities[mask]
        indices=[j+1 for j in range(self.variables)if mask>>j&1]
        if mask.bit_length()>self.variables:raise ValueError('parity escapes actual coefficient difference space')
        if len(indices)==1:value=indices[0]
        else:
            if self.top>=self.maximum:raise MemoryError('native parity master variable guard')
            self.top+=1;value=self.top;self.solver.add_xor_clause([*indices,value],False);self.xors+=1
        self.parities[mask]=value;return value

    def add_cut(self,cut):
        clause=[self.parity(row)for row in cut['polar_rows']];last=self.parity(cut['radical_character'])
        clause.append(last if cut['target_character']else-last);self.solver.add_clause(clause);self.clauses+=1


def run(source,checkpoint,package,output,*,seconds=120,matrix_limit=60000):
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=150 or not 1000<=matrix_limit<=60000:raise ValueError('bounded native-XOR solve required')
    if output.exists():raise ValueError('fresh immutable native-XOR run required')
    sys.path.insert(0,str(package.resolve()))
    import pycryptosat
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    previous=json.loads(checkpoint.read_text());source_hash=hashlib.sha256(source.read_bytes()).hexdigest()
    if previous['source_problem_sha256']!=source_hash:raise ValueError('saved constraints belong to another care/teacher')
    n=len(a['inverse_numerator'])-1;Q=[[0]*n for _ in range(n)]
    for(i,j),row in zip(combinations(range(n),2),a['quadratic']):Q[i][j]=Q[j][i]=packed(row)
    linear=[packed(row)for row in a['linear']];target=packed(a['target']);cuts=[];seen=set()
    for cut in previous['cuts']:
        if cut['dual']in seen or radical_cut(Q,linear,target,cut['dual'])!=cut:raise ValueError('duplicate or invalid saved radical constraint')
        seen.add(cut['dual']);cuts.append(cut)
    options={"maxmatrixrows":str(matrix_limit),"maxmatrixcols":str(matrix_limit),
             "maxnummatrices":"1","autodisablegauss":"0"}
    solver=pycryptosat.Solver(threads=1,options=options);master=NativeParityMaster(solver,n)
    for cut in cuts:master.add_cut(cut)
    bank=ExactCutBank(cuts)
    result=dict(format='cryptoqubo.native-XOR-radical-master.v1',status='native_XOR_geometry_unresolved_NOT_infeasibility',
        source_problem_sha256=source_hash,source_metadata=meta,checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
        native_solver_version=pycryptosat.VERSION,native_solver_options=options,seed_dual_constraints=len(cuts),
        cuts=cuts,queries=[],all_difference_masks_symbolic=True,native_XORs_replace_CNF_trees=True,
        positive_geometry_NOT_a_QUBO_certificate=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);last_save=time.monotonic();atomic_json(output,result)
    while time.monotonic()<deadline:
        before=time.monotonic();state,assignment=solver.solve(time_limit=min(5,max(.01,deadline-before)))
        record=dict(SAT_status='SAT'if state is True else'UNSAT'if state is False else'UNKNOWN',SAT_seconds=time.monotonic()-before)
        if state is not True:
            result['queries'].append(record)
            if state is False:
                result['status']='solver_reported_native_XOR_two_count_geometry_UNSAT_NOT_independent_proof';break
            if time.monotonic()>=deadline:break
            continue # Same live solver retains its learned state.
        d=sum(int(bool(assignment[j+1]))<<j for j in range(n));record['difference']=d
        if not bank.accepts_all(d):raise ValueError('native solver violated exact radical constraints')
        solved=differential_solution(Q,linear,target,d)
        if solved is not None:
            vector,kernel=solved;first=vector&((1<<n)-1)
            result.update(status='native_XOR_geometry_feasible_REQUIRES_heights_and_native_QUBO',difference=d,
                odd_masks=[first,first^d],total_retained_bit1=vector>>n,geometry_kernel=kernel)
            result['queries'].append(record);break
        columns=[*differential_columns(Q,d),*linear];rhs=target^quadratic_value(Q,d)
        witnesses,info=low_rank_separators(columns,rhs,Q);record.update(info)
        for w in witnesses:
            if w in seen:raise ValueError('native master repeated a rejected dual flat')
            cut=radical_cut(Q,linear,target,w)
            if cut_accepts(cut,d):raise ValueError('new native constraint failed its exact witness')
            master.add_cut(cut);cuts.append(cut);seen.add(w)
        result['queries'].append(record)
        if time.monotonic()-last_save>=2:
            result.update(seconds=time.monotonic()-started,native_variables=master.top,native_XOR_clauses=master.xors,native_OR_clauses=master.clauses)
            atomic_json(output,result);last_save=time.monotonic()
    result.update(seconds=time.monotonic()-started,native_variables=master.top,native_XOR_clauses=master.xors,native_OR_clauses=master.clauses)
    atomic_json(output,result);print({k:result.get(k)for k in('status','difference','seconds','native_variables')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','checkpoint','package','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--matrix-limit',type=int,default=60000)
    a=p.parse_args();run(a.source,a.checkpoint,a.package,a.output,seconds=a.seconds,matrix_limit=a.matrix_limit)
