"""LP-first arbitrary quadratic technology cells replacing two carry gates.

The cell is nonnegative on its ENTIRE small Boolean cube,and pins its one
output on every observed input pattern. Parent-affine phase functions that
are local to the input union are enumerated exactly,modulo output complement.
No adjacent-count or AND/Maj restriction. Integer-safe substitution supplies
global positivity without extra variables;full native leaf proof is separate.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import relation_coset
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.polish_streaming_fixed_leaf import atomic_json,features,common_denominator_candidates
from scripts.search_all_retained_count import published_teacher_forms
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution


def prepare(source,carry,pair,extra_control=None,*,maximum_inputs=7):
    with np.load(source,allow_pickle=False)as f:a={k:f[k]for k in f.files if k!='metadata'};meta=json.loads(str(f['metadata']))
    known=json.loads(carry.read_text());A=a['A'];width=A.shape[1]-1
    if(hashlib.sha256(carry.read_bytes()).hexdigest()!=meta['carry_sha256']or not np.array_equal(published_teacher_forms(known,width+1),a['teacher_forms'])):
        raise ValueError('literal carry teacher and actual care differ')
    kept=[j for j in range(len(known['cells']))if j not in pair]
    if extra_control is not None and extra_control not in kept:raise ValueError('extra input must be a retained current state')
    native_care=A if extra_control is None else np.column_stack([A,a['old'][:,kept]])
    native_width=native_care.shape[1]-1
    F=[];values=[];seen={}
    for j in pair:
        cell=known['cells'][j]
        if cell['kind']not in('and','majority'):raise ValueError('reviewed root-gate input union required')
        for c,row in cell['forms']:
            form=np.asarray([c,*row,*([0]*(native_width-width))],dtype=np.int64);v=native_care@form
            if np.any((v!=0)&(v!=1)):raise ValueError('cell input is not Boolean on complete actual care')
            if v[0]:form=np.r_[1-form[0],-form[1:]];v=1-v
            key=bit_column(v)
            if not key or key in seen:continue
            seen[key]=len(F);F.append(list(map(int,form)));values.append(v.astype(np.uint16))
    if extra_control is not None:
        v=a['old'][:,extra_control].copy();form=np.zeros(native_width+1,dtype=np.int64);form[width+1+kept.index(extra_control)]=1
        if v[0]:form=np.r_[1-form[0],-form[1:]];v=1-v
        key=bit_column(v)
        if key and key not in seen:
            seen[key]=len(F);F.append(list(map(int,form)));values.append(v.astype(np.uint16))
    n=len(F)
    if not 1<=n<=maximum_inputs<=9:raise ValueError('bounded actual input union required')
    patterns=sum(v<<j for j,v in enumerate(values));observed=sorted(set(map(int,patterns)))
    H=np.bitwise_xor.reduce(a['old'][:,list(pair)],axis=1);reps=[int(np.flatnonzero(patterns==p)[0])for p in observed]
    if any(np.any(H[patterns==p]!=H[i])for p,i in zip(observed,reps)):raise ValueError('output target is not local to input union')
    onehot=tuple(bit_column(patterns==p)for p in observed);local=BinarySpan(onehot)
    physical=tuple(bit_column(A[:,j])for j in range(A.shape[1]))
    _,_,kernel,_=relation_coset(tuple(local.reduce(c)[0]for c in physical),0)
    # Enumerate the COMPLETE parent-affine/local-function intersection.
    local_codes=[]
    for code in kernel:
        vector=0
        for j,col in enumerate(physical):
            if code>>j&1:vector^=col
        actual=sum((vector>>i&1)<<k for k,i in enumerate(reps))
        if bit_column([(actual>>observed.index(int(p)))&1 for p in patterns])!=vector:raise ValueError('phase intersection did not lift exactly')
        local_codes.append(actual)
    full=(1<<len(observed))-1
    # Complementing the SINGLE new output preserves feasibility/variable count.
    # This symmetry is not used in the fixed-parent-bit counter search.
    anchored=[v^(full if v&1 else 0)for v in local_codes]
    span=BinarySpan(tuple(anchored));basis=[span.basis[p][0]for p in sorted(span.basis)]
    return dict(a=a,meta=meta,pair=tuple(pair),forms=F,inputs=n,patterns=patterns,observed=observed,reps=reps,
        target=np.asarray(H[reps],dtype=np.int64),phase_basis=basis,
        extra_retained_control=extra_control,retained_teacher_indices=kept,native_input_width=native_width,
        complete_parent_affine_local_intersection_rank=len(BinarySpan(tuple(local_codes)).basis),physical_columns=physical)


def exact_cell(coefficients,X,good,wrong):
    energy=X.astype(np.int64)@np.asarray(coefficients,dtype=np.int64)
    return bool(np.all(energy>=0)and np.all(energy[good]==0)and np.all(energy[wrong]>=1))


def recover_LP_exclusion(X,zero,rhs,lower_ray,equality_ray):
    from scripts.probe_conditioned_parent_quadratic_lift import verify_integer_farkas,reconstruct_circuit_farkas
    F=np.vstack([X,zero]);right=np.r_[rhs,0];ray=np.r_[lower_ray,equality_ray];support=np.flatnonzero(abs(ray)>1e-9)
    if not 1<=len(support)<=100:return None
    small=F[support];r=right[support];values=ray[support];count=int(np.sum(support<len(X)));norm=max(abs(values));proof=None
    for scale in(*range(1,65),256,1024,65536):
        w=tuple(map(int,np.rint(values/norm*scale)))
        if verify_integer_farkas(small,r,count,w):proof=dict(weights=[[i,v]for i,v in enumerate(w)if v]);break
    if proof is None:proof=reconstruct_circuit_farkas(small,r,count,values)
    if proof is None:return None
    return dict(rows=[int(support[i])for i,_ in proof['weights']],weights=[int(v)for _,v in proof['weights']],
                exact_GE_and_free_equality_Farkas=True)


def run(source,carry,output,*,seconds=90,maximum_phases=4096,only_pairs=None,extra_controls=False):
    import gurobipy as gp
    started=time.monotonic();deadline=started+seconds
    if not 1<=seconds<=150 or not 1<=maximum_phases<=4096:raise ValueError('finite arbitrary-cell portfolio required')
    if output.exists():raise ValueError('fresh immutable cell portfolio required')
    gate_count=len(json.loads(carry.read_text())['cells'])
    pairs=list(only_pairs)if only_pairs else sorted(combinations(range(gate_count),2),key=lambda p:(6 not in p,p))
    windows=[(pair,c)for pair in pairs for c in(range(gate_count)if extra_controls else(None,))if c not in pair]
    result=dict(format='cryptoqubo.arbitrary-two-gate-cell-portfolio.v1',status='arbitrary_cell_portfolio_unfinished_NOT_infeasibility',
        source_problem_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        windows=[],public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    output.parent.mkdir(parents=True,exist_ok=True);gain=None
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for pair,extra_control in windows:
            if time.monotonic()>=deadline:break
            data=prepare(source,carry,pair,extra_control);n=data['inputs'];observed=data['observed'];basis=data['phase_basis'];d=1<<len(basis)
            record=dict(pair=list(pair),inputs=n,input_forms=data['forms'],observed_patterns=observed,
                extra_retained_control=extra_control,retained_teacher_indices=data['retained_teacher_indices'],native_input_width=data['native_input_width'],
                parent_affine_local_phase_rank=data['complete_parent_affine_local_intersection_rank'],anchored_phase_basis=basis,
                full_phase_count_modulo_output_complement=d,queries=[],complete=False)
            result['windows'].append(record)
            words=np.arange(1<<(n+1),dtype=np.uint64);_,X=features(words,n+1)
            with gp.Model('arbitrary_small_global_boolean_cell',env=env)as model:
                model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5
                model.Params.Method=1;model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9
                q=model.addMVar(X.shape[1],lb=-gp.GRB.INFINITY);lower=model.addConstr(X.astype(float)@q>=np.zeros(len(X)))
                scalar_q=q.tolist();eq=model.addConstr(gp.LinExpr([0.]*X.shape[1],scalar_q)==0);model.setObjective(0)
                for code in range(min(d,maximum_phases)):
                    if time.monotonic()>=deadline:break
                    phase=0
                    for j,v in enumerate(basis):
                        if code>>j&1:phase^=v
                    target=data['target']^np.asarray([phase>>j&1 for j in range(len(observed))],dtype=np.int64)
                    good=np.asarray([p+(int(t)<<n)for p,t in zip(observed,target)],dtype=np.int64)
                    wrong=np.asarray([p+((1-int(t))<<n)for p,t in zip(observed,target)],dtype=np.int64)
                    rhs=np.zeros(len(X),dtype=np.int64);rhs[wrong]=1;lower.RHS=rhs
                    zero=X[good].sum(axis=0,dtype=np.int64)
                    for j,v in enumerate(zero):model.chgCoeff(eq,scalar_q[j],int(v))
                    model.Params.TimeLimit=min(.75,max(.01,deadline-time.monotonic()));model.optimize()
                    entry=dict(phase_code=code,LP_status=int(model.Status))
                    if model.Status==gp.GRB.INFEASIBLE:
                        entry['exact_exclusion']=recover_LP_exclusion(X,zero,rhs,np.asarray(lower.FarkasDual),float(eq.FarkasDual))
                    elif model.SolCount:
                        integer=None
                        for candidate in common_denominator_candidates(q.X,X[good],maximum=1000000,denominator_limit=256):
                            if exact_cell(candidate,X,good,wrong):integer=candidate;break
                        if integer is not None:
                            patterns=data['patterns'];phase_column=bit_column([phase>>observed.index(int(p))&1 for p in patterns])
                            rem,physical_phase=BinarySpan(data['physical_columns']).reduce(phase_column)
                            if rem:raise ValueError('positive cell phase lost parent-affine interface')
                            fullforms=[(f[0],tuple(f[1:])+ (0,))for f in data['forms']]
                            width=data['native_input_width']
                            fullforms.append((0,tuple([0]*width+[1])))
                            compiled,weights=extend_on_affine_forms(integer,fullforms)
                            audit=verify_integer_safe_substitution(integer,fullforms,compiled,weights)
                            gain=dict(replaced_outputs=list(pair),input_forms=data['forms'],primitive_coefficients=list(integer),
                                extra_retained_control=extra_control,retained_teacher_indices=data['retained_teacher_indices'],native_input_width=width,
                                integer_safe_native_coefficients=list(compiled),integer_safe_domain_weights=list(weights),
                                scalar_substitution_audit=audit,physical_affine_phase=[physical_phase>>j&1 for j in range(len(data['physical_columns']))],
                                phase_code=code,source_local_cell_inputs=n,nominal_output_saving=1,
                                requires_complete_native_carry_COPY_decoder_and_unitcoverage=True)
                    record['queries'].append(entry)
                    if gain is not None:break
                record['complete']=len(record['queries'])==d and gain is None
            result['seconds']=time.monotonic()-started;atomic_json(output,result)
            if gain is not None:break
    if gain is not None:result.update(status='integer_safe_arbitrary_pair_cell_REQUIRES_native_compilation',**gain)
    elif len(result['windows'])==len(windows)and all(w['complete']for w in result['windows']):result['status']='all_selected_small_cell_phases_attempted_NOT_general_carry_infeasibility'
    result.update(seconds=time.monotonic()-started,queries=sum(len(w['queries'])for w in result['windows']))
    atomic_json(output,result);print({k:result.get(k)for k in('status','replaced_outputs','queries','seconds')},flush=True);return result


def control(folder,*,extra=False):
    folder.mkdir(parents=True,exist_ok=True)
    carry=folder/'carry.json'
    cells=[dict(kind='and',forms=[[0,[1,0]],[0,[0,1]]]),dict(kind='and',forms=[[0,[0,0]],[0,[0,0]]])]
    if extra:cells.append(dict(kind='majority',forms=[[1,[0,0]],[0,[1,0]],[0,[0,1]]]))
    atomic_json(carry,dict(cells=cells))
    A=np.asarray([[1,*r]for r in[(0,0),(0,1),(1,0),(1,1)]],dtype=np.int64)
    forms=published_teacher_forms(json.loads(carry.read_text()),3)
    np.savez_compressed(folder/'source.npz',A=A,teacher_forms=forms,old=A@forms.T//2,
        metadata=np.asarray(json.dumps(dict(control=True,carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest()))))


def prefix_source(source,parent,output):
    with np.load(source,allow_pickle=False)as f:A=f['A']
    known=json.loads(parent.read_text());cols=len(known['cells'][0]['forms'][0][1])+1;forms=published_teacher_forms(known,cols)
    if not np.array_equal(A[:,:cols]@forms.T//2,A[:,cols:cols+len(forms)]):raise ValueError('projected parent truth does not replay')
    _,indices=np.unique(A[:,:cols],axis=0,return_index=True);prefix=A[np.sort(indices),:cols]
    np.savez_compressed(output,A=prefix,teacher_forms=forms,old=prefix@forms.T//2,
        metadata=np.asarray(json.dumps(dict(control=False,carry_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),
            source_ancestor_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),projected_actual_care_only_REQUIRES_full_native_proof=True))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);p.add_argument('--maximum-phases',type=int,default=4096)
    p.add_argument('--pair',action='append');p.add_argument('--extra-controls',action='store_true')
    a=p.parse_args();run(a.source,a.carry,a.output,seconds=a.seconds,maximum_phases=a.maximum_phases,
        only_pairs=[tuple(map(int,v.split(',')))for v in a.pair]if a.pair else None,extra_controls=a.extra_controls)
