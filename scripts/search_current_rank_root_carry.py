"""Rank-directed root resynthesis on the actual source-bound 32768 carry.

The complete care-kernel permits changing the global quadratic representative.
Rank descent and the finite root closure are heuristics, not rank lower bounds.
Every accepted carry is a sum of nonnegative integer adjacent-root cells and
is truth-replayed on every parent zero. Complete leaf compilation is separate.
"""
from pathlib import Path
from itertools import combinations
from random import Random
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_carry_quadratic_rank import relation_coset,matrix_rows,rank,wedge,gate_bank_for_rowspace
from scripts.probe_residual_rank_root_carry import descend_coset
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json


def root_truth(form,B):
    c,row=form
    if len(row)!=B.shape[1] or any(type(v)is not int for v in(c,*row))or sum(map(abs,(c,*row)))>=1<<30:
        raise ValueError('bounded literal integer affine form required')
    values=c+B@np.asarray(row,dtype=np.int64)
    if np.any((values!=0)&(values!=1)):raise ValueError('root is not Boolean on complete care')
    if values[0]:return (1-c,tuple(-a for a in row)),bit_column(1-values)
    return (c,tuple(row)),bit_column(values)


def close_roots(forms,B,*,maximum,deadline,complemented=False,maximum_trials=2000000):
    """Bounded exact Boolean closure; no completeness outside returned pool."""
    if not 1<=maximum<=8192 or not 1<=maximum_trials<=10000000 or type(complemented)is not bool:
        raise ValueError('finite root-closure size and trial budget required')
    pool={};trace=[];trials=0;mask=(1<<len(B))-1
    def offer(form,expected=None):
        normalized,column=root_truth(form,B)
        if expected is not None and column!=expected:raise ValueError('root closure identity failed')
        if not column:return False
        old=pool.get(column)
        if old is not None:
            if sum(map(abs,(normalized[0],*normalized[1])))<sum(map(abs,(old[0],*old[1]))):pool[column]=normalized
            return False
        if len(pool)>=maximum:return False
        pool[column]=normalized;return True
    for form in forms:offer(form)
    initial=len(pool);rounds=0
    while len(pool)<maximum and time.monotonic()<deadline and trials<maximum_trials:
        before=len(pool);items=list(pool.items());rounds+=1
        for i,(a,fa) in enumerate(items):
            for b,fb in items[:i]:
                for c,fc in items:
                    # Simultaneously complementing all three inputs merely
                    # complements the result, already canonicalized by offer.
                    for phase in (range(0,8,2) if complemented else (0,)):
                        trials+=1
                        values=[v^(mask if phase>>j&1 else 0)for j,v in enumerate((a,b,c))]
                        A,C,D=values
                        if not (A&C&~D or D&~(A|C)):
                            expected=A^C^D
                            if expected&1:expected^=mask
                            if expected and expected not in pool:
                                signed=[(1-f[0],tuple(-v for v in f[1]))if phase>>j&1 else f
                                        for j,f in enumerate((fa,fb,fc))]
                                x,y,z=signed
                                form=(x[0]+y[0]-z[0],tuple(u+v-w for u,v,w in zip(x[1],y[1],z[1])))
                                if offer(form,expected):
                                    trace.append(dict(rule='between_intersection_and_union',parents=[a,b,c],phase=phase,column=expected))
                        if len(pool)>=maximum or time.monotonic()>=deadline or trials>=maximum_trials:break
                    if len(pool)>=maximum or time.monotonic()>=deadline or trials>=maximum_trials:break
                if len(pool)>=maximum or time.monotonic()>=deadline or trials>=maximum_trials:break
            if len(pool)>=maximum or time.monotonic()>=deadline or trials>=maximum_trials:break
        if len(pool)==before:break
    return list(pool.values()),list(pool),dict(initial=initial,final=len(pool),rounds=rounds,new_roots=trace,
        cap_reached=len(pool)>=maximum,trials=trials,complemented=complemented,
        all_new_roots_integer_replayed=True,complete_affine_root_census_NOT_claimed=True)


def exact_gate_sum(bank,target,*,maximum,seconds):
    """Finite GF2 selection MILP; returned parity is independently replayed."""
    import gurobipy as gp
    items=list(bank.items())
    if len(items)>20000:return None,dict(status='gate_bank_size_guard',gates=len(items))
    if not target:return [],dict(status='affine_only')
    if not items:return None,dict(status='empty_gate_bank')
    dimension=max(target.bit_length(),max(v.bit_length()for v,_ in items))
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('finite_rowspace_root_gate_sum',env=env)as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1.;model.Params.TimeLimit=seconds
            model.Params.SolutionLimit=1;model.Params.MIPFocus=1
            z=model.addMVar(len(items),vtype=gp.GRB.BINARY)
            t=model.addMVar(dimension,lb=0,ub=maximum//2,vtype=gp.GRB.INTEGER)
            model.addConstr(z.sum()<=maximum)
            for j in range(dimension):
                support=[i for i,(v,_)in enumerate(items)if v>>j&1]
                model.addConstr(gp.quicksum(z[i]for i in support)==int(target>>j&1)+2*t[j])
            model.setObjective(0);model.optimize()
            info=dict(status=int(model.Status),gates=len(items),solutions=int(model.SolCount))
            if not model.SolCount:return None,info
            chosen=[i for i,a in enumerate(z.X)if a>.5];value=0
            for i in chosen:value^=items[i][0]
            if len(chosen)>maximum or value!=target:raise ValueError('gate selector failed exact GF2 replay')
            return [items[i][1]for i in chosen],info


def run(source,carry,bank_path,output,*,seconds=90,seed=969,root_cap=256,enumerated_roots=None,root_problem=None,start_rank=None):
    if not 15<=seconds<=150 or root_cap not in(128,192,256,384,1024):raise ValueError('bounded finite root/rank search required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());old=json.loads(carry.read_text())
    if (data['source_parent_carry_sha256']!=old['parent_carry_sha256']
            or composed_base_identity(data['parent_base'])!=composed_base_identity(old['parent_base'])
            or old['status']!='verified_composed_root_carry_REQUIRES_compilation'):
        raise ValueError('matching actual composed parent and known carry required')
    base=data['parent_base'];g=promoted_geometry(base);words=tuple(data['input_words']);n=data['inputs'];N=len(words)
    if tuple(g['words'])!=words or bit_column(data['carry_bits'])!=g['carry']or n!=33 or N!=2048:raise ValueError('actual complete promoted care mismatch')
    B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64)
    with np.load(bank_path,allow_pickle=False)as f:
        saved_source=ROOT/str(f['root_source'])
        if hashlib.sha256(saved_source.read_bytes()).hexdigest()!=str(f['root_source_sha256']):raise ValueError('root-bank source hash mismatch')
        forms=[(int(row[0]),tuple(map(int,row[1:])))for row in f['root_forms']]
    if enumerated_roots is not None:
        found=json.loads(enumerated_roots.read_text())
        if root_problem is None or found['source_problem_sha256']!=hashlib.sha256(root_problem.read_bytes()).hexdigest():raise ValueError('bound independently recognized root problem required')
        with np.load(root_problem,allow_pickle=False)as f:meta=json.loads(str(f['metadata']))
        if meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('enumerated roots use different care')
        if len(found['root_coefficients'])>8192:raise ValueError('finite enumerated root cap exceeded')
        for row in found['root_coefficients']:
            if len(row)!=n+1 or any(type(v)is not int for v in row):raise ValueError('literal aligned enumerated root required')
            forms.append((row[0],tuple(row[1:])))
    unique_initial={root_truth(form,B)[1]for form in forms}-{0}
    if len(unique_initial)>root_cap:raise ValueError('root cap must retain every independently recognized seed')
    roots,columns,closure=close_roots(forms,B,maximum=root_cap,deadline=min(deadline,started+12))
    target=g['span'].reduce(g['carry'])[0];pairs=tuple(combinations(range(n),2))
    quadratic=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in pairs)
    rem,particular,kernel,dimension=relation_coset(quadratic,target)
    if rem:raise ValueError('known quadratic carry missing from exact care span')
    code=0
    for cell in old['cells']:
        if cell['kind']!='majority':raise ValueError('known eight-majority control required')
        masks=[sum((a&1)<<i for i,a in enumerate(row))for _,row in cell['forms']]
        code^=wedge(masks[0]^masks[1],masks[0]^masks[2],n)
    value=0
    for j,col in enumerate(quadratic):
        if code>>j&1:value^=col
    if value!=target:raise ValueError('known root control global form failed care replay')
    K=[matrix_rows(v,n)for v in kernel];rng=Random(seed);seen=set();best=code;best_score=(rank(matrix_rows(code,n)),code.bit_count());winner=None
    if start_rank is not None:
        saved=json.loads(start_rank.read_text());candidate=int(saved['best_pair_mask']);truth=0
        if saved['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest():raise ValueError('rank warm start uses different care')
        for j,col in enumerate(quadratic):
            if candidate>>j&1:truth^=col
        if truth!=target:raise ValueError('rank warm start failed exact complete truth replay')
        quality=rank(matrix_rows(candidate,n)),candidate.bit_count()
        if quality<best_score:best=candidate;best_score=quality
    report=dict(format='cryptoqubo.actual-frontier-rank-root-search.v1',status='finite_rank_root_search_NOT_infeasibility',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),known_carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        bank_sha256=hashlib.sha256(bank_path.read_bytes()).hexdigest(),root_closure=closure,root_forms=roots,root_truth_columns=columns,
        quadratic_quotient_dimension=dimension,full_quadratic_kernel_dimension=len(kernel),initial_rank=best_score[0],
        initial_outputs=len(old['cells']),seed=seed,trace=[],gate_trials=[],public_modular_catalog_mutated=False,
        enumerated_roots_sha256=None if enumerated_roots is None else hashlib.sha256(enumerated_roots.read_bytes()).hexdigest(),
        rank_search_is_heuristic_NOT_lower_bound=True,uniform_linear_compiler_proved=False)
    def save():report.update(best_rank=best_score[0],best_pair_mask=best,seconds=time.monotonic()-started);atomic_json(output,report)
    save()
    for attempt in range(500):
        if time.monotonic()>=deadline-1:break
        trial=best if attempt%3==0 else code
        if attempt:
            for i in rng.sample(range(len(kernel)),min(len(kernel),rng.randrange(1,8))):trial^=kernel[i]
        trial,rows,quality=descend_coset(trial,K,kernel,n,rng,min(deadline-1,time.monotonic()+6),restarts=1)
        if quality<best_score:best=trial;best_score=quality;report['trace'].append(dict(attempt=attempt,rank=quality[0],terms=quality[1]));save()
        if trial in seen or quality[0]>14:continue
        seen.add(trial);bank,target_form,info=gate_bank_for_rowspace(rows,roots)
        if not bank:report['gate_trials'].append(dict(attempt=attempt,**info,status='no_rowspace_root_gates'));continue
        cells,decision=exact_gate_sum(bank,target_form,maximum=7,seconds=min(3,max(.01,deadline-time.monotonic())))
        report['gate_trials'].append(dict(attempt=attempt,**info,decision=decision));save()
        if cells is not None:winner=cells;break
    if winner is not None:
        k=len(winner);width=n+k;q=[0]*(width*(width+1)//2+1);parity=0;descriptors=[]
        for j,cell in enumerate(winner):
            cs=[columns[i]for i in cell['indices']];col=cs[0]&cs[1]
            if cell['kind']=='majority':col^=(cs[0]&cs[2])^(cs[1]&cs[2])
            parity^=col;forms=[roots[i]for i in cell['indices']]
            term=affine_count_gate_penalty(forms,n+j,width);q=[a+b for a,b in zip(q,term)];descriptors.append(dict(kind=cell['kind'],forms=forms))
        residual,phase=g['span'].reduce(g['carry']^parity)
        if residual:raise ValueError('new rank/root carry identity failed all actual care')
        sparse=[(w,parity>>i&1)for i,w in enumerate(words)];audit=audit_affine_root_care(tuple(q),n,k,descriptors,sparse)
        report.update(status='verified_composed_root_carry_REQUIRES_compilation',outputs=k,cells=descriptors,parent_base=base,
            reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
            cell_record=dict(input_axes=list(range(n)),outputs=k,affine_phase=[phase>>i&1 for i in range(n+1)],integer_cell=dict(coefficients=q),
                nonnegative_affine_root_sum=descriptors,balance_top_phase=True,parity_by_live_pattern=sparse),integer_carry_audit=audit)
    save();print({key:report.get(key)for key in('status','best_rank','outputs','seconds')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','bank','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--seed',type=int,default=969);p.add_argument('--root-cap',type=int,default=256)
    p.add_argument('--enumerated-roots',type=Path);p.add_argument('--root-problem',type=Path);p.add_argument('--start-rank',type=Path)
    a=p.parse_args();run(a.source,a.carry,a.bank,a.output,seconds=a.seconds,seed=a.seed,root_cap=a.root_cap,
        enumerated_roots=a.enumerated_roots,root_problem=a.root_problem,start_rank=a.start_rank)
