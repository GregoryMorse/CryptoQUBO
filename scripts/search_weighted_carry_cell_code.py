"""Synthesize a complete carry using verified0/1/2-state technology cells.

Deterministic three-cell joins use O(B*T+B^2) rather than all triples.
An optional bounded Gurobi parity-code MIP searches the entire stored bank,
seeded with the known eight-state program. Every positive is rechecked on
the complete arithmetic care and still requires native QUBO composition.
"""
from itertools import combinations
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_full_root_counter_scalar_exchange import hash_rows
from scripts.search_mixed_counter_scalar_exchange import quadratic_remainder_basis
from scripts.search_short_count_counter_exchanges import PackedAffineReducer
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.affine_root_qubo import adjacent_root_penalty


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def three_cell_exchange(q,costs,old_indices,targets,masks,*,deadline):
    H=hash_rows(q);TH=hash_rows(targets);groups={cost:np.flatnonzero(costs==cost)for cost in(1,2)}
    trace=[];N=len(old_indices)
    for a,b,c in((1,1,1),(1,1,2),(2,2,1),(2,2,2)):
        charge=a+b+c;selected=np.flatnonzero(np.asarray([int(mask).bit_count()>charge for mask in masks]));third=groups[c];pairs=groups[a]
        record=dict(cost_pattern=[a,b,c],old_subsets=len(selected),pair_cells=len(pairs),third_cells=len(third),pair_checks=0,complete=False);trace.append(record)
        if not len(selected)or not len(third)or len(pairs)<2:record['complete']=True;continue
        needed=(TH[selected,None]^H[third][None,:]).ravel()
        if len(needed)>4000000:record['guard']='finite_index_entries';return None,trace
        order=np.argsort(needed,kind='quicksort').astype(np.uint32);keys=needed[order];del needed
        for index,i in enumerate(pairs[:-1]):
            if time.monotonic()>=deadline:return None,trace
            js=pairs[index+1:];values=H[i]^H[js];positions=np.searchsorted(keys,values)
            hits=np.flatnonzero((positions<len(keys))&(keys[np.minimum(positions,len(keys)-1)]==values));record['pair_checks']+=len(js)
            for at in hits:
                j=int(js[at]);left,right=np.searchsorted(keys,values[at],side='left'),np.searchsorted(keys,values[at],side='right')
                for position in range(int(left),int(right)):
                    target_at,k_at=divmod(int(order[position]),len(third));target_index=int(selected[target_at]);k=int(third[k_at])
                    if k in(int(i),j):continue
                    if not np.array_equal(q[i]^q[j]^q[k],targets[target_index]):continue
                    mask=int(masks[target_index]);program=set(map(int,old_indices))
                    for old_at,old_index in enumerate(old_indices):
                        if mask>>old_at&1:program.symmetric_difference_update((int(old_index),))
                    program.symmetric_difference_update((int(i),j,k));score=int(costs[list(program)].sum())
                    if score<N:return sorted(program),trace
        record['complete']=True
    return None,trace


def verify_program(A,N,minor,carry_bits,bank,indices):
    outputs=[];terms=[];inputs=A.shape[1]-1
    for index in indices:
        cost=int(bank['costs'][index])
        if cost==1:
            form=bank['scalar_forms'][index];S=A@form
            if np.any((S<0)|(S>3)):raise ValueError('one-state technology cell leaves actual care0..3')
            values=[S//2];weights=[-2]
        elif cost==2:
            form=bank['count_forms'][index];S=A@form
            if np.any((S<0)|(S>7)):raise ValueError('two-state technology cell leaves actual care0..7')
            values=[(S//2)%2,S//4];weights=[-2,-4]
        else:raise ValueError('only nonaffine positive-cost technology cells belong in a carry program')
        axes=list(range(len(outputs),len(outputs)+cost));outputs.extend(values)
        terms.append(dict(constant=int(form[0]),input_coefficients=list(map(int,form[1:])),output_axes=axes,output_coefficients=weights))
    parity=np.asarray(outputs,dtype=np.int64).sum(axis=0)%2;residual=parity^carry_bits;phase=N@residual[minor]%2
    if not np.array_equal(A@phase%2,residual):raise ValueError('weighted code fails full actual arithmetic carry')
    width=inputs+len(outputs);q=[0]*(width*(width+1)//2+1)
    for term in terms:
        row=[*term['input_coefficients'],*([0]*len(outputs))]
        for axis,coefficient in zip(term['output_axes'],term['output_coefficients']):row[inputs+axis]=coefficient
        q=[a+b for a,b in zip(q,adjacent_root_penalty(term['constant'],row))]
    return dict(outputs=len(outputs),integer_equation_terms=terms,integer_cell=dict(coefficients=q),
                physical_affine_phase=list(map(int,phase)),all_actual_care_count_ranges_and_whole_carry_parity_verified=True)


def run(source,problem,carry,cost_bank,output,*,seconds=90,mode='three',seed=1020):
    started=time.monotonic();deadline=started+seconds
    if not 10<=seconds<=180 or mode not in('three','mip'):raise ValueError('bounded weighted synthesis required')
    data=json.loads(source.read_text());known=json.loads(carry.read_text())
    with np.load(problem,allow_pickle=False)as f:A=f['A'];N=f['inverse'];minor=f['minor_rows'];C=f['C'];meta=json.loads(str(f['metadata']))
    with np.load(cost_bank,allow_pickle=False)as f:bank={k:f[k]for k in f.files if k!='metadata'};bound=json.loads(str(f['metadata']))
    if (meta['source_sha256']!=sha(source)or bound['source_sha256']!=sha(source)or bound['problem_sha256']!=sha(problem)
            or bound['carry_sha256']!=sha(carry)or not np.array_equal(N@A[minor],np.eye(A.shape[1],dtype=np.int64))):raise ValueError('matching exact weighted technology source required')
    q=bank['quotients'];costs=bank['costs'];lookup={row.tobytes():i for i,row in enumerate(q)};inputs=A.shape[1]-1
    basis=quadratic_remainder_basis(A);pivots=sorted(p.bit_length()-1 for p,_ in basis)
    project=lambda v:sum((v>>p&1)<<j for j,p in enumerate(pivots))
    old=[]
    for cell in known['cells']:
        form=np.asarray([sum(c for c,_ in cell['forms']),*(sum(row[j]for _,row in cell['forms'])for j in range(inputs))]);S=A@form
        if np.any((S<0)|(S>3)):raise ValueError('old teacher is not a valid count')
        old.append(S//2)
    old=np.asarray(old,dtype=np.int64).T;reducer=PackedAffineReducer(A)
    def pack_columns(values):
        raw=reducer.reduce(values);codes=[project(int.from_bytes(row.tobytes(),'little'))for row in raw]
        return np.asarray([[(v>>(64*j))&((1<<64)-1)for j in range(4)]for v in codes],dtype=np.uint64)
    old_q=pack_columns(old);old_indices=[lookup[row.tobytes()]for row in old_q]
    if any(costs[i]!=1 for i in old_indices)or len(set(old_indices))!=len(old_indices):raise ValueError('known eight-state seed not represented by distinct one-state cells')
    masks=np.asarray([mask for mask in range(1,1<<old.shape[1])if mask.bit_count()>=4],dtype=np.uint16)
    targets=pack_columns(np.column_stack([old@np.asarray([int(mask)>>j&1 for j in range(old.shape[1])])%2 for mask in masks]))
    carry_bits=np.asarray(data['carry_bits'],dtype=np.int64);verify_program(A,N,minor,carry_bits,bank,old_indices)
    result=dict(format='cryptoqubo.weighted-conditional-cell-carry-code.v1',status='weighted_code_search_no_verified_improvement',
        source_sha256=sha(source),problem_sha256=sha(problem),carry_sha256=sha(carry),technology_bank_sha256=sha(cost_bank),
        mode=mode,seed=seed,known_output_cost=len(old_indices),known_seed_indices=old_indices,
        nonaffine_cells=int(np.sum(costs>0)),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);program=None
    if mode=='three':program,trace=three_cell_exchange(q,costs,old_indices,targets,masks,deadline=deadline);result['three_cell_join']=trace
    else:
        import gurobipy as gp
        active=np.flatnonzero(costs>0);cols=q[active];ones=np.asarray([[int(row[bit//64])>>(bit%64)&1 for row in cols]for bit in range(len(pivots))],dtype=np.float64)
        target=np.asarray([int(v)for bit in range(len(pivots))for v in[((int(np.bitwise_xor.reduce(old_q,axis=0)[bit//64])>>(bit%64))&1)]],dtype=np.float64)
        hint=np.asarray([int(i in old_indices)for i in active],dtype=np.float64)
        if np.any((ones@hint-target)%2):raise ValueError('known weighted integer seed does not match whole carry quotient')
        with gp.Env(empty=True)as env:
            env.setParam('OutputFlag',0);env.setParam('ThreadLimit',2);env.start()
            with gp.Model('weighted_carry_technology',env=env)as model:
                model.Params.Threads=2;model.Params.TimeLimit=max(.1,deadline-time.monotonic());model.Params.SoftMemLimit=2.;model.Params.MIPFocus=1;model.Params.Heuristics=.5;model.Params.Seed=seed
                y=model.addMVar(len(active),vtype=gp.GRB.BINARY);wrap=model.addMVar(len(pivots),lb=0,ub=ones.sum(axis=1)/2,vtype=gp.GRB.INTEGER)
                model.addConstr(ones@y-2*wrap==target);charge=costs[active].astype(float)@y;model.addConstr(charge<=len(old_indices));model.setObjective(charge,gp.GRB.MINIMIZE)
                y.Start=hint;wrap.Start=(ones@hint-target)/2;model.optimize()
                result.update(solver_status=int(model.Status),solutions=int(model.SolCount),solver_bound=float(model.ObjBound),solver_node_count=float(model.NodeCount))
                if model.SolCount:
                    chosen=list(map(int,active[np.rint(y.X).astype(bool)]));cost=int(costs[chosen].sum());result['best_cost']=cost
                    if cost<len(old_indices):program=chosen
    if program is not None:
        audit=verify_program(A,N,minor,carry_bits,bank,program)
        result.update(status='verified_weighted_carry_program_REQUIRES_native_compilation',selected_technology_indices=program,
            source_metadata=bound,parent_base=data['parent_base'],reference_sha256=known['reference_sha256'],
            parent_carry_sha256=known['parent_carry_sha256'],parent_proof_sha256=known['parent_proof_sha256'],**audit)
    result['seconds']=time.monotonic()-started;atomic_json(output,result)
    print({k:result.get(k)for k in('status','outputs','best_cost','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','problem','carry','cost-bank','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--mode',choices=('three','mip'),default='three');p.add_argument('--seed',type=int,default=1020)
    a=p.parse_args();run(a.source,a.problem,a.carry,a.cost_bank,a.output,seconds=a.seconds,mode=a.mode,seed=a.seed)
