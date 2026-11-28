"""Rebuild fixed-cell embedding CNF from bound arithmetic truth;replay RUP."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.audit_retained_geometry_height import replay_proof
from compiler.integer_safe_boolean_cells import extension_weights
from scripts.proof_streaming import file_sha256


def polynomial(q,bits):
    n=bits.shape[1];E=np.full(len(bits),q[-1],dtype=np.int64)
    for i,v in enumerate(q[:n]):
        if v:E+=int(v)*bits[:,i]
    for(i,j),v in zip(combinations(range(n),2),q[n:-1]):
        if v:E+=int(v)*bits[:,i]*bits[:,j]
    return E


def reconstruct_cnf(G,anchor,q,slot,rows):
    from pysat.card import CardEnc,EncType
    from pysat.formula import CNF
    positions=[i for i in range(6)if i!=slot];domain=[i for i in range(G.shape[1])if i!=anchor];cnf=CNF();select={};nextvar=0
    for position in positions:
        select[position]={}
        for feature in domain:nextvar+=1;select[position][feature]=nextvar
    cnf.nv=nextvar
    for position in positions:
        encoded=CardEnc.equals(list(select[position].values()),bound=1,top_id=cnf.nv,encoding=EncType.seqcounter);cnf.extend(encoded.clauses)
    for feature in domain:
        for i,j in combinations(positions,2):cnf.append([-select[i][feature],-select[j][feature]])
    local=np.asarray([[w>>i&1 for i in range(6)]for w in range(64)],dtype=np.int64);E=polynomial(q,local)
    for row in rows:
        variables=[]
        for position in positions:
            cnf.nv+=1;variable=cnf.nv;variables.append(variable)
            for feature,literal in select[position].items():cnf.append([-literal,variable if G[row,feature]else-variable])
        for pattern in range(32):
            bits=[0]*6;bits[slot]=int(G[row,anchor])
            for j,position in enumerate(positions):bits[position]=pattern>>j&1
            word=sum(v<<j for j,v in enumerate(bits))
            if E[word]>0:cnf.append([-v if pattern>>j&1 else v for j,v in enumerate(variables)])
    return cnf


def run(moments,checkpoint,result,output,orbits=None):
    from pysat.formula import CNF
    started=time.monotonic();before=json.loads(moments.read_text());source=json.loads(checkpoint.read_text());saved=json.loads(result.read_text())
    if(saved['source_checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
            or saved['moment_report_sha256']!=hashlib.sha256(moments.read_bytes()).hexdigest()
            or before['source_checkpoint_sha256']!=saved['source_checkpoint_sha256']):raise ValueError('embedding source binding differs')
    if any(type(v)is not int for row in before['feature_forms']for v in row):raise ValueError('exact integer feature forms required')
    n=source['core_variables'];bits=np.asarray([[w>>i&1 for i in range(n)]for w in source['complete_good_zero_words']],dtype=np.int64)
    wrong=bits.copy();wrong[:,-1]^=1;D=np.column_stack([np.ones(len(bits),dtype=np.int64),bits]);W=np.column_stack([np.ones(len(bits),dtype=np.int64),wrong])
    F=np.asarray(before['feature_forms'],dtype=np.int64);polarity=np.asarray(before['feature_polarities'],dtype=np.int64);G=(D@F.T)^polarity
    anchor=saved['mandatory_feature'];q=saved['template_coefficients'];slot=saved['anchor_slot'];target=before['target_row']
    if(np.any((G!=0)&(G!=1))or np.any(((W@F.T)[target]^polarity)!=0)
            or list(np.flatnonzero(G[target]))!=[anchor]):raise ValueError('mandatory anchored target coordinates differ')
    if orbits:
        catalog=json.loads(orbits.read_text())
        if saved['orbit_catalog_sha256']!=hashlib.sha256(orbits.read_bytes()).hexdigest():raise ValueError('orbit source changed')
        entry=catalog['entries'][saved['orbit_index']]
        if q!=entry['coefficients']or slot!=entry['anchor_slot']:raise ValueError('template not the claimed anchored orbit')
    elif q!=before['best']['template']['coefficients']or slot!=before['best']['template']['anchor_slot']:raise ValueError('heuristic template changed')
    cube=np.asarray([[w>>i&1 for i in range(6)]for w in range(64)],dtype=np.int64);energies=polynomial(q,cube)
    if np.min(energies)<0 or q[-1]<=0 or q[slot]+q[-1]:raise ValueError('primitive is not a valid anchored nonnegative cell')
    rows=saved['enforced_care_rows']
    if len(set(rows))!=len(rows)or any(type(r)is not int or not 0<=r<len(G)for r in rows):raise ValueError('invalid saved care-row cut')
    cnf=reconstruct_cnf(G,anchor,q,slot,rows)
    if cnf.nv!=saved['CNF_variables']or len(cnf.clauses)!=saved['CNF_clauses']:raise ValueError('rebuilt CNF size differs')
    proof_verified=False
    if saved['status']=='fixed_cell_distinct_feature_embedding_UNSAT_RUP_verified':
        path=result.with_suffix('.cnf');proof=result.with_suffix('.drup');stored=CNF(from_file=str(path))
        if(file_sha256(path)!=saved['CNF_sha256']or file_sha256(proof)!=saved['proof_sha256']
                or stored.nv!=cnf.nv or stored.clauses!=cnf.clauses):raise ValueError('stored fixed-cell CNF/premise differs')
        del stored
        with proof.open('r')as lines:replay_proof(cnf.clauses,lines,cnf.nv)
        proof_verified=True
    positive=bool(saved.get('selected_features'))
    if positive:
        selected=saved['selected_features']
        if len(set(selected))!=6 or selected[slot]!=anchor:raise ValueError('invalid distinct-feature witness')
        if np.any(polynomial(q,G[:,selected])):raise ValueError('fixed cell fails complete good graph')
        if saved.get('native_coefficients'):
            actual=[]
            for i in selected:
                c,*row=map(int,F[i]);actual.append((1-c,tuple(-v for v in row))if polarity[i]else(c,tuple(row)))
            weights=extension_weights(tuple(q),6)
            if list(weights)!=saved['domain_weights']:raise ValueError('integer-safe domain weights differ')
            def scalar(axes):
                z=[c+sum(row[j]for j in axes)for c,row in actual]
                return(q[-1]+sum(a*b for a,b in zip(q,z))+
                    sum(v*z[i]*z[j]for(i,j),v in zip(combinations(range(6),2),q[6:-1]))+
                    sum(w*a*(a-1)//2 for w,a in zip(weights,z)))
            c=scalar(());linear=[scalar((i,))-c for i in range(n)]
            expected=[*linear,*(scalar((i,j))-c-linear[i]-linear[j]for i,j in combinations(range(n),2)),c]
            if expected!=saved['native_coefficients']or np.any(polynomial(expected,bits))or np.any(polynomial(expected,wrong)<0):raise ValueError('native integer-safe scalar polynomial identity failed')
    report=dict(status='fixed_cell_embedding_premise_and_submitted_claims_independently_replayed',result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(),
                feature_count=G.shape[1],source_good_rows=len(G),enforced_good_rows=len(rows),CNF_variables=cnf.nv,CNF_clauses=len(cnf.clauses),
                exact_UNSAT_RUP_replayed=proof_verified,complete_good_graph_positive_witness=positive,
                scope='Specified primitive,anchor role,distinct coordinates and literal saved feature dictionary only. NOT all nonroot cells/other encodings/global compiler.',seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('moments','checkpoint','result','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--orbits',type=Path);a=p.parse_args();run(a.moments,a.checkpoint,a.result,a.output,a.orbits)
