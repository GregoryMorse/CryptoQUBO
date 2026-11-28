"""Direct LP synthesis of collective nonlinear carry-state coordinates.

Factor a rank-ten global GF2 quadratic representative into five products of
affine parities. Enumerate every parity-preserving four-bit linear quotient
of those five product bits (15 kernels per decomposition). These are proposed
output functions,NOT pre-implemented gates or free uncounted inputs.

For each fixed proposal solve unbounded-coefficient Phase I on ALL parent
care patterns times16output codes. Only one chosen code is required zero;
other correct-parity zeros are allowed. Exact integer certificates are needed
for either an exclusion or a conditional cell. Neither is a complete leaf
until off-parent positivity and the arithmetic interfaces are proved.
"""
from pathlib import Path
from itertools import combinations
from random import Random
import argparse,hashlib,json,math,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_carry_quadratic_rank import matrix_rows,matrix_code,rank,wedge
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.verify_collective_release_rechart import verify_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.probe_affine_root_majority_carry import minimum_activation_phase
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates
from scripts.certify_supported_offset_obstruction import integer_obstruction


def factor_alternating(rows,seed=0):
    width=len(rows);code=matrix_code(rows);initial=code;factors=[];rng=Random(seed)
    while code:
        rows=matrix_rows(code,width)
        options=[(i,j)for i,j in combinations(range(width),2)if rows[i]>>j&1]
        i,j=options[0]if seed==0 else rng.choice(options)
        a,b=rows[j],rows[i];plane=wedge(a,b,width);oldrank=rank(rows)
        code^=plane
        if rank(matrix_rows(code,width))!=oldrank-2:raise ValueError('alternating factor failed rank-two drop')
        factors.append((a,b))
    check=0
    for a,b in factors:check^=wedge(a,b,width)
    if check!=initial:raise ValueError('factorization lost exact quadratic coefficient identity')
    return tuple(factors)


def parity_preserving_projection(value,kernel,width=5):
    if not 0<kernel<1<<width or kernel.bit_count()%2 or not 0<=value<1<<width:
        raise ValueError('nonzero even-parity kernel and bounded input code required')
    pivot=(kernel&-kernel).bit_length()-1;p=value>>pivot&1
    return sum(((value>>i&1)^((kernel>>i&1)*p))<<j for j,i in enumerate(i for i in range(width)if i!=pivot))


def transform_parity(mask,expressions):
    n=len(expressions);constant=0;value=(mask>>n&1)<<n
    for i,(c,row)in enumerate(expressions):
        if mask>>i&1:
            constant^=c&1
            for j,a in enumerate(row):value^=(a&1)<<j
    if mask>>(n+1):raise ValueError('old parity outside native+promoted input axes')
    return constant,value


def parity_value(form,word):return form[0]^((form[1]&word).bit_count()&1)


def prepare(reference,old_reference,geometry,rank_report,output,manifest,*,seeds=(0,1,2)):
    target=json.loads(reference.read_text());old=json.loads(old_reference.read_text());chart=json.loads(geometry.read_text())
    saved=json.loads(rank_report.read_text());digest=hashlib.sha256(old_reference.read_bytes()).hexdigest()
    if (target['status']!='complete_integer_leaf_independently_verified'or target['case']['modulus']!=8192
            or chart['source_case']!=old['case']or saved['reference_sha256']!=digest
            or chart['source_face_sha256']!=digest or len(chart['cases'])!=1
            or chart['cases'][0]['case']!=target['case']):raise ValueError('latest/old chart and rank geometry binding failed')
    record=chart['cases'][0];derivation=record['derivations'][0];n=target['case']['width']
    decoder=verify_record(old['case'],derivation['forms'],record);expressions=inverse_expressions(n,derivation)
    base=audited_active_core(target['shared_leaf']);g=promoted_geometry(base)
    if any(base[k]!=target['case'][k]for k in ('width','modulus','left_offset','right_offset')):
        raise ValueError('latest audited native chart changed')
    for side in ('left','right'):
        if tuple(base[side+'_weights'])!=tuple(target['case'][side+'_weights']):raise ValueError('native arithmetic ports changed')
    variants=[];sets=set()
    for seed in seeds:
        factors=factor_alternating(tuple(saved['best_alternating_matrix_rows']),seed)
        if len(factors)!=5:raise ValueError('this finite experiment requires exactly five rank-two factors')
        transformed=tuple((transform_parity(a,expressions),transform_parity(b,expressions))for a,b in factors)
        latent=[];parity=0
        for j,w in enumerate(g['words']):
            code=sum((parity_value(a,w)&parity_value(b,w))<<i for i,(a,b)in enumerate(transformed))
            latent.append(code);parity|=(code.bit_count()&1)<<j
        if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('transferred rank products lost carry modulo physical affine phase')
        phase=minimum_activation_phase(base,g,g['carry']^parity)
        for kernel in range(1,32):
            if kernel.bit_count()%2:continue
            codes=tuple(parity_preserving_projection(v,kernel)for v in latent)
            if any((a.bit_count()^b.bit_count())&1 for a,b in zip(codes,latent)):raise ValueError('output projection changed carry parity')
            if codes in sets:continue
            sets.add(codes);variants.append(dict(seed=seed,kernel=kernel,output_codes=codes,
                transformed_product_parities=transformed,phase=phase,
                port_accounting=promoted_port_accounting(base,phase,4)))
    report=dict(format='cryptoqubo.projected-rank-carry-proposals.v1',reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        old_reference_sha256=digest,geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),
        source=target['shared_leaf'],parent_case=target['case'],source_active_cube_audit=base['independent_active_cube_audit'],
        decoder_transfer_replay=decoder,input_words=g['words'],inputs=n+1,outputs=4,variants=variants,
        all15_even_kernel_projections_per_decomposition_considered=True,
        free_parity_inputs_NOT_allocated_or_assumed_implemented=True,all_four_nonlinear_outputs_counted=True,
        proposals_are_NOT_feasible_QUBOs=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,report);directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    jobs=[dict(name=f'projected_rank_cell{i}',threads=1,args=[
        'scripts/synthesize_projected_rank_carry_cells.py','solve','--source',output.as_posix(),'--case-index',str(i),
        '--output',(directory/f'case{i}.json').as_posix(),'--seconds','45'])for i in range(len(variants))]
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=jobs))
    print(dict(proposals=len(variants),parent_variables=target['disjoint_leaf']['existing_variables'],
        child_port_counts=sorted({v['port_accounting']['child_disjoint_ports']for v in variants})),flush=True);return report


def care_geometry(data,index):
    generic=data['format']=='cryptoqubo.fixed-care-carry-codebook.v1'
    if generic:
        if(type(data['inputs'])is not int or not 1<=data['inputs']<=33 or type(data['outputs'])is not int
                or not 1<=data['outputs']<=8 or data['inputs']+data['outputs']>42):
            raise ValueError('bounded explicit fixed-care codebook required')
    elif (data['format']not in('cryptoqubo.projected-rank-carry-proposals.v1','cryptoqubo.hybrid-projected-carry-proposals.v1','cryptoqubo.extended-latent-carry-proposals.v1')
            or data['inputs']!=26 or data['outputs']not in(4,5)):
        raise ValueError('explicit bounded26-input4/5-output conditional proposal required')
    if type(index)is not int or not 0<=index<len(data['variants']):raise ValueError('actual nonnegative candidate index required')
    record=dict(data['variants'][index]);inputs=data['inputs'];parents=data['input_words']
    if generic and'output_codes'not in record:
        codebook=record.get('base_codebook_index');axis=record.get('xor_input_axis');out=record.get('xor_output_axis')
        if(type(codebook)is not int or not 0<=codebook<len(data.get('base_codebooks',()))or type(axis)is not int
                or not 0<=axis<inputs or type(out)is not int or not 0<=out<data['outputs']):
            raise ValueError('explicit output codes or bounded literal-input XOR gauge required for fixed-care format')
        base=data['base_codebooks'][codebook]
        if len(base)!=len(parents)or any(type(v)is not int or not 0<=v<1<<data['outputs']for v in base):
            raise ValueError('complete bounded base codebook required')
        record['output_codes']=tuple(v^((word>>axis&1)<<out)for word,v in zip(parents,base))
    if 'output_codes'not in record:
        common=data['latent_cases'][record['latent_case_index']];values=common['latent_values'];rows=record['projection_rows']
        from scripts.probe_carry_quadratic_rank import rank
        declared_rank=record.get('output_map_rank',data['outputs']);row_xor=0
        for r in rows:row_xor^=r
        if (len(rows)!=data['outputs']or any(type(r)is not int or not 0<=r<32 for r in rows)
                or type(declared_rank)is not int or not 1<=declared_rank<=data['outputs']or rank(tuple(rows))!=declared_rank or row_xor!=31
                or len(values)!=len(parents)or any(type(v)is not int or not 0<=v<32 for v in values)):
            raise ValueError('complete correctly ranked parity-preserving compact output map required')
        record.update({k:v for k,v in common.items()if k!='latent_values'})
        if record.get('latent_shear')is not None:
            from compiler.parity_state_coordinates import apply_five_state_shear
            values=tuple(apply_five_state_shear(v,record['latent_shear'])for v in values)
        record['output_codes']=tuple(sum(((v&r).bit_count()&1)<<j for j,r in enumerate(rows))for v in values)
    codes=record['output_codes']
    if len(codes)!=len(parents)or len(set(parents))!=len(parents)or not 1<=len(parents)<=(2048 if generic else 1024):raise ValueError('bounded unique complete care inputs required')
    if any(type(w)is not int or not 0<=w<1<<inputs for w in parents)or any(type(v)is not int or not 0<=v<1<<data['outputs']for v in codes):
        raise ValueError('literal parent and output codes required')
    teacher={w+(c<<inputs)for w,c in zip(parents,codes)}
    target={w:c.bit_count()&1 for w,c in zip(parents,codes)}
    return record,teacher,target


def replay_negative(report,data,actual_source_sha256):
    if actual_source_sha256!=report['source_sha256']:raise ValueError('conditional proof source digest changed')
    _,teacher,target=care_geometry(data,report['case_index']);inputs=data['inputs'];width=inputs+data['outputs']
    cert=report['exact_infeasibility'];iw,lam=zip(*cert['inequality_word_weights']);zw,mu=zip(*cert['zero_word_weights'])
    if not set(zw)<=teacher:raise ValueError('unproved conditional teacher zero')
    mask=(1<<inputs)-1;b=[]
    for word in iw:
        if type(word)is not int or not 0<=word<1<<width or word&mask not in target:raise ValueError('inequality outside actual parent care')
        b.append(int(((word>>inputs).bit_count()&1)!=target[word&mask]))
    _,F=features(iw,width);_,Z=features(zw,width)
    proof=integer_obstruction(F,np.asarray(b),Z,lam,mu,cap=1)
    if proof['weighted_coefficient_l1']or proof['rhs']<=0 or proof['rhs']!=cert['positive_rhs']:
        raise ValueError('conditional Farkas cancellation or strict gap failed')
    return dict(status='exact_fixed_collective_teacher_infeasible',positive_rhs=proof['rhs'],
        all_quadratic_moments_zero=True,scope='This projected nonlinear output teacher on this parent care only')


def solve(source,index,output,*,seconds=45):
    import gurobipy as gp
    if not 10<=seconds<=75:raise ValueError('finite direct conditional LP budget required')
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());record,teacher,target=care_geometry(data,index)
    inputs=data['inputs'];outputs=data['outputs'];width=inputs+outputs
    if len(target)*(1<<outputs)*(width*(width+1)//2+1)>50000000:
        raise ValueError('full LP feature matrix would exceed the finite memory guard;use a streamed conditional solver')
    words=np.asarray([w+(out<<inputs)for w in data['input_words']for out in range(1<<outputs)],dtype=np.uint64)
    _,F=features(words,width);F=F.astype(float);zero_words=sorted(teacher);_,Z=features(zero_words,width);Z=Z.astype(float)
    b=np.asarray([int((out.bit_count()&1)!=target[w])for w in data['input_words']for out in range(1<<outputs)],dtype=float)
    report=dict(format='cryptoqubo.projected-rank-carry-LP.v1',status='searching',source=source.as_posix(),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,proposal_seed=record['seed'],projection_kernel=record['kernel'],
        physical_inputs=inputs,new_counted_outputs=outputs,port_accounting=record['port_accounting'],
        parent_care_patterns=len(target),complete_care_output_assignments=len(words),
        coefficient_bound_NOT_used=True,conditional_cell_is_NOT_a_leaf=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('collective_nonlinear_teacher_unbounded_phase_I',env=env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.Method=1;model.Params.SoftMemLimit=1.2
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);slack=model.addVar(lb=0,ub=1)
            constraints=model.addConstr(F@q+slack>=b);equal=model.addConstr(Z@q==0);model.setObjective(slack)
            model.Params.TimeLimit=max(.1,deadline-time.monotonic());model.optimize()
            report.update(solver_status=int(model.Status),solutions=int(model.SolCount))
            if not model.SolCount:report['status']='numeric_failure_or_timeout_NOT_infeasibility';save();return report
            report['phase_I_objective']=float(slack.X);save()
            if slack.X>1e-7:
                report['status']='positive_numeric_phase_I_NOT_exact'
                if model.Status==gp.GRB.OPTIMAL:
                    lam=np.asarray(constraints.Pi);mu=np.asarray(equal.Pi)
                    li=np.flatnonzero(np.abs(lam)>1e-10);zi=np.flatnonzero(np.abs(mu)>1e-10)
                    A=F[li].astype(np.int64);B=Z[zi].astype(np.int64);rhs=b[li].astype(np.int64)
                    for scale in range(1,257):
                        if time.monotonic()>=deadline:break
                        l=np.rint(lam[li]*scale).astype(np.int64);z=np.rint(mu[zi]*scale).astype(np.int64)
                        if np.any(l<0):continue
                        proof=integer_obstruction(A,rhs,B,l,z,cap=1)
                        if proof['weighted_coefficient_l1']or proof['rhs']<=0:continue
                        report['exact_infeasibility']=dict(positive_rhs=proof['rhs'],
                            inequality_word_weights=[(int(words[i]),int(v))for i,v in zip(li,l)if v],
                            zero_word_weights=[(int(zero_words[i]),int(v))for i,v in zip(zi,z)if v],
                            scale_only_proposes_exact_weights=scale)
                        report['independent_replay']=replay_negative(report,data,report['source_sha256'])
                        report['status']='exact_fixed_collective_teacher_infeasible';break
                save();return report
            slack.LB=0;slack.UB=0;radius=model.addVar(lb=0);model.addConstr(q<=radius);model.addConstr(q>=-radius)
            model.setObjective(radius);model.Params.TimeLimit=max(.1,deadline-time.monotonic());model.optimize()
            if not model.SolCount:report['status']='conditional_phase_I_zero_norm_unresolved';save();return report
            point=q.X.copy();report.update(status='numeric_conditional_relation_NOT_integer',numeric_coefficients=point.tolist(),numeric_radius=float(radius.X));save()
            for candidate in common_denominator_candidates(point,Z,maximum=100000,denominator_limit=128):
                if time.monotonic()>=deadline:break
                v=np.asarray(candidate,dtype=np.int64);energy=F.astype(np.int64)@v
                if np.any(energy<b)or np.any(Z.astype(np.int64)@v):continue
                lower=int(v[-1])+sum(int(x)for x in v[:-1]if x<0)
                report.update(status='verified_integer_collective_conditional_cell',integer_cell=dict(coefficients=candidate,
                    actual_parent_care_output_assignments_checked=len(words),all_chosen_codes_zero=True,
                    all_wrong_parity_outputs_have_integer_gap_at_least1=True,maxQ=max(map(abs,candidate)),
                    rigorous_global_energy_lower_bound=lower,safe_parent_penalty_multiplier=max(1,1-lower)),
                    cell_record=dict(source=data['source'],input_axes=tuple(range(inputs)),outputs=outputs,
                        affine_phase=record['phase'],integer_cell=dict(coefficients=candidate),
                        balance_top_phase=record.get('balance_top_phase',False),
                        parity_by_live_pattern=tuple(target.items())),
                    independent_composition_and_off_parent_coefficient_work_STILL_REQUIRED=True);break
    save();print(dict(status=report['status'],phaseI=report.get('phase_I_objective'),seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='mode',required=True)
    a=sub.add_parser('prepare')
    for name in ('reference','old-reference','geometry','rank-report','output','manifest'):a.add_argument('--'+name,type=Path,required=True)
    a.add_argument('--seeds',default='0,1,2')
    b=sub.add_parser('solve');b.add_argument('--source',type=Path,required=True);b.add_argument('--case-index',type=int,required=True)
    b.add_argument('--output',type=Path,required=True);b.add_argument('--seconds',type=float,default=45)
    a=p.parse_args()
    if a.mode=='prepare':prepare(a.reference,a.old_reference,a.geometry,a.rank_report,a.output,a.manifest,seeds=tuple(map(int,a.seeds.split(','))))
    else:solve(a.source,a.case_index,a.output,seconds=a.seconds)
