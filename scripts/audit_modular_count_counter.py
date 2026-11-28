"""Replay actual counter candidates,all gates,and every learned exact constraint."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_modular_count_counter import CounterMaster
from scripts.audit_joint_retained_problems import source_case,audit
from scripts.audit_retained_geometry_height import replay_proof
from scripts.polish_streaming_fixed_leaf import atomic_json


def evaluate(cnf,minor_words,b):
    assignment={cnf.truth:True}
    for word,value in zip(minor_words,b):
        for bit,v in enumerate(word):assignment[v]=bool(int(value)>>bit&1)
    def lit(v):return assignment[abs(v)]==(v>0)
    for kind,z,*inputs in cnf.definitions:
        bits=[lit(v)for v in inputs]
        assignment[z]=(bits[0]^bits[1])if kind=='xor'else(all(bits)if kind=='and'else sum(bits)>=2)
    if not all(any(lit(v)for v in clause)for clause in cnf.clauses):raise ValueError('saved SAT point violates a rebuilt premise clause')
    return assignment,lit


def run(base,source,report,output):
    started=time.monotonic();saved=json.loads(report.read_text())
    if saved['source_problem_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('immutable actual counter problem changed')
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    model=audit(source,source_case(base))if not meta['control']else dict(control=True)
    bits=saved['counter_bits'];master=CounterMaster(a,meta,bits);cnf=master.cnf
    for i in saved['initial_phase_rows']:master.add_phase(i)
    if saved['fixed_control']:
        full=np.zeros(a['Bfull'].shape[1],dtype=np.int64);full[:4]=[0,4,2,1];values=(a['Bfull']@full)[a['count_minor']]
        for word,value in zip(master.minor_words,values):
            for bit,v in enumerate(word):cnf.clauses.append([v if int(value)>>bit&1 else-v])
    range_rows=[];phase_rows=[];points=0;residue_words=0
    for record in saved['queries']:
        if record['SAT_status']!='SAT':continue
        b=np.asarray(record['minor_count_values'],dtype=np.int64)
        if np.any((b<0)|(b>master.cap)):raise ValueError('minor assignment leaves encoded count range')
        _,lit=evaluate(cnf,master.minor_words,b);points+=1;S=master.C@b;c=master.M@b
        for word,value in zip(master.coefficients,c):
            if sum(int(lit(v))<<bit for bit,v in enumerate(word))!=int(value)%(1<<bits):raise ValueError('modular coefficient DAG differs from exact integer inverse')
        for i,word in master.residues.items():
            if sum(int(lit(v))<<bit for bit,v in enumerate(word))!=int(S[i])%(1<<bits):raise ValueError('modular care residue DAG differs from exact full count')
            residue_words+=1
        h=np.zeros(len(S),dtype=np.int64)
        for bit in range(1,bits):h^=(S>>bit)&1
        r=h^master.target;phi=a['parent_inverse']@r[a['parent_minor']]%2
        if any(int(lit(v))!=int(p)for v,p in zip(master.phase,phi)):raise ValueError('exact phase elimination disagrees with literal gate DAG')
        bad_phase=np.flatnonzero(a['A']@phi%2!=r);bad_range=np.flatnonzero((S<0)|(S>master.cap))
        if(record['range_violations']!=len(bad_range)or record['phase_violations']!=len(bad_phase)):raise ValueError('saved full-care residual census differs')
        if not len(bad_phase)and not len(bad_range):continue
        if cnf.top+50000>=cnf.maximum:break
        ranges=sorted(map(int,bad_range),key=lambda i:(np.count_nonzero(master.C[i]),-max(-int(S[i]),int(S[i])-master.cap)))[:4]
        phases=list(map(int,bad_phase[:8]))
        for i in ranges:master.add_range(i);range_rows.append(i)
        for i in phases:master.add_phase(i);phase_rows.append(i)
    if range_rows!=saved['range_cuts']or phase_rows!=saved['phase_cuts']:raise ValueError('learned exact range/phase constraint history differs')
    expected=[f'p cnf {cnf.top} {len(cnf.clauses)}',*(' '.join(map(str,c))+' 0'for c in cnf.clauses)]
    file=report.with_suffix('.cnf')
    if file.read_text().splitlines()!=expected or hashlib.sha256(file.read_bytes()).hexdigest()!=saved['final_CNF_sha256']:
        raise ValueError('final finite counter CNF differs from exact replay')
    proof=None
    if saved['status']=='solver_reported_coupled_counter_UNSAT_REQUIRES_independent_proof':
        file=report.with_suffix('.drup')
        if hashlib.sha256(file.read_bytes()).hexdigest()!=saved['proof_sha256']:raise ValueError('proof changed')
        proof=replay_proof(cnf.clauses,file.read_text().splitlines(),cnf.top)
    result=dict(format='cryptoqubo.independent-modular-counter-replay.v1',
        status='all_counter_candidates_gates_and_constraints_exactly_replayed'if proof is None else'independently_verified_UNSAT_fixed_coupled_counter_family',
        model=model,exact_SAT_points=points,exact_modular_residue_word_checks=residue_words,
        range_cuts=len(range_rows),phase_cuts=len(phase_rows),entire_exported_CNF_reconstructed=True,
        original_parent_affine_phase_elimination_replayed=True,RUP=proof,
        report_sha256=hashlib.sha256(report.read_bytes()).hexdigest(),
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','exact_SAT_points','range_cuts','phase_cuts','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('base','source','report','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.base,a.source,a.report,a.output)
