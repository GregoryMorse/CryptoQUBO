"""Probe a smaller dyadic arithmetic chart, with feasibility before max-Q.

An exact decoder quotient and complete unit coverage are not QUBO results.
After exact zero-space construction, a bounded Phase-I LP separates all
distance-one necessary inequalities. Positive LP values are NUMERICAL only;
R1 feasibility still requires higher shells, integer and whole-cube proofs.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.decoder_parity_quotient import quotient,linear_quotient,project_word,decode
from compiler.decoder_count_quotient import quotient as count_quotient,project_word as count_project_word
from compiler.native_inverse_decoder import valid_core_words,thresholds
from scripts.polish_streaming_fixed_leaf import features,atomic_json
from scripts.extract_full_native_zero_kernel import extract as extract_native_rational_kernel


def one_flip_energies(values,bits,zero_features):
    """Actual neighboring energy, including any nonzero numeric base drift."""
    n=bits.shape[1];matrix=np.zeros((n,n));k=n
    for i in range(n):
        for j in range(i+1,n):matrix[i,j]=matrix[j,i]=values[k];k+=1
    return (zero_features@values)[:,None]+(1-2*bits)*(values[:n]+bits@matrix)


def potential_port_accounting(decoder,core_bits):
    L=decoder['left_weights'];R=decoder['right_weights'];m=decoder['modulus']
    hidden=[i for i in range(core_bits)if not(L[i]%m or R[i]%m)]
    # Two explicit offset ports are a conservative upper count. A state
    # invisible to both arithmetic decoders is STILL a physical QUBO bit.
    ports=2+sum(bool(v%m)for v in(*L,*R))
    return dict(potential_disjoint_ports_if_an_energy_exists=ports,
        native_zero_decoder_state_coordinates=hidden,
        potential_total_variables_including_zero_weight_states=ports+len(hidden))


def run(decoder_path,kernel_path,output,axes=None,seconds=90,direction=None,count_groups=None,count_codes=None,identity=False,skip_exact_kernel=False):
    import gurobipy as gp
    if output.exists()or not 20<=seconds<=120:raise ValueError('fresh bounded quotient probe required')
    start=time.monotonic();deadline=start+seconds;raw=decoder_path.read_bytes();source=json.loads(raw)
    kernel_raw=kernel_path.read_bytes();kernel=json.loads(kernel_raw)
    if source['kernel_sha256']!=hashlib.sha256(kernel_raw).hexdigest():raise ValueError('decoder/kernel mismatch')
    old=source['decoder'];old_n=source['core_bits']
    if count_codes is not None and count_groups is None:raise ValueError('count codes require count groups')
    if identity:
        if axes is not None or direction is not None or count_groups is not None or count_codes is not None:
            raise ValueError('identity control cannot change coordinates')
        reduced=dict(old);mapping=dict(kind='identity_control',core_bits=old_n,original_core_bits=old_n,
            free_high_bits=len(old['left_weights'])-old_n)
        project=lambda word,mapping:int(word)
    elif count_groups is not None:
        if axes is not None or direction is not None:raise ValueError('choose count OR parity coordinates, not both')
        reduced,mapping=count_quotient(old,old_n,count_groups,count_codes);project=count_project_word
    else:
        reduced,mapping=(quotient(old,old_n,axes)if direction is None else linear_quotient(old,old_n,axes,direction));project=project_word
    n=mapping['core_bits']
    original=list(map(int,source['required_core_zero_words']));zeros=sorted(set(project(w,mapping)for w in original))
    if len(zeros)!=len(original)or not np.all(valid_core_words(zeros,reduced,n)):
        raise ValueError('quotient lost distinct required arithmetic witnesses')
    units=set()
    for word in original:
        new=project(word,mapping)
        for high in range(1<<mapping['free_high_bits']):
            before=decode(word|(high<<old_n),old);after=decode(new|(high<<n),reduced)
            if before!=after or after[0]*after[1]%old['modulus']!=1:
                raise ValueError('literal free-orbit affine decoder equivalence failed')
            units.add(after[0])
    if units!=set(range(1,old['modulus'],2)):raise ValueError('odd-unit completeness lost')
    report=dict(format='cryptoqubo.native-equal-column-count-quotient-probe.v1'if count_groups is not None else'cryptoqubo.native-order-two-parity-quotient-probe.v1',
        status='exact_decoder_quotient_prepared_NOT_QUBO',source_decoder_sha256=hashlib.sha256(raw).hexdigest(),
        source_kernel_sha256=hashlib.sha256(kernel_raw).hexdigest(),mapping=mapping,decoder=reduced,
        complete_good_zero_words=zeros,odd_units_covered=len(units),all_free_modes_literally_replayed=True,
        **potential_port_accounting(reduced,n),
        trace=[],public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-start;atomic_json(output,report)
    save();bits,Z=features(zeros,n);Z=Z.astype(np.int64)
    B=None
    if skip_exact_kernel:
        summary=dict(original_real_coefficients=Z.shape[1],zero_rows=len(Z),
            exact_kernel_deferred=True,full_original_zero_equations_used_in_LP=True,
            rational_or_integer_kernel_completeness_NOT_claimed=True)
        report.update(exact_zero_parameterization=summary,
            status='original_zero_equations_prepared_exact_kernel_deferred_NOT_QUBO');save()
    else:
        B,proof=extract_native_rational_kernel(Z)
        summary=dict(original_real_coefficients=Z.shape[1],zero_rows=len(Z),
            exact_zero_rank=proof['zero_rank'],free_real_coefficients=len(B),
            full_rational_quadratic_zero_space_proved=True,
            integer_lattice_saturation_NOT_claimed=True)
        report.update(exact_zero_parameterization=summary,exact_zero_kernel_proof=proof,
                      full_rational_zero_basis=B.tolist(),
                      status='exact_zero_space_prepared_NOT_QUBO');save()
    if B is not None and len(B)==0:
        report['status']='fixed_projected_zero_chart_has_only_zero_quadratic_NOT_all_quotient_charts';save();return
    # Only necessary arithmetic inequalities are used, never stale labels
    # saying that every non-teacher word must be invalid.
    W=np.asarray(zeros,dtype=np.uint64)[:,None]^(np.uint64(1)<<np.arange(n,dtype=np.uint64))[None,:]
    required=np.empty(W.size,dtype=np.int8)
    for offset in range(0,W.size,32768):
        required[offset:offset+32768]=thresholds(W.flat[offset:offset+32768],reduced,n)
    required=required.reshape(W.shape)
    inherited=sorted({project(int(w),mapping)for w in kernel.get('initial_invalid_words',())}-set(zeros))
    report['projected_inherited_word_pool']=len(inherited)
    if len(inherited)>8192:
        inherited=[inherited[int(i)]for i in np.linspace(0,len(inherited)-1,8192,dtype=np.int64)]
    report['inherited_necessary_words_sampled']=len(inherited)
    known=set(inherited)
    known.update(map(int,W.flat[::max(1,W.size//2048)]));known-=set(zeros)
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env,gp.Model(env=env)as model:
        model.Params.Threads=1;model.Params.SoftMemLimit=2;model.Params.Method=1
        model.Params.FeasibilityTol=1e-9;model.Params.DualReductions=0
        q=model.addMVar(Z.shape[1],lb=-gp.GRB.INFINITY);t=model.addVar(lb=0,ub=1)
        model.addMConstr(Z.astype(float),q,'=',np.zeros(len(zeros)));model.setObjective(t)
        active=set()
        def add(words):
            fresh=sorted(set(map(int,words))-active-set(zeros))
            if not fresh:return False
            active.update(fresh);known.update(fresh);_,F=features(fresh,n)
            model.addConstr(F.astype(float)@q+t>=thresholds(fresh,reduced,n).astype(float));return True
        add(known)
        for iteration in range(24):
            if time.monotonic()>=deadline-3:break
            model.Params.TimeLimit=min(8,deadline-time.monotonic()-2);model.optimize()
            row=dict(iteration=iteration,solver_status=int(model.Status),solutions=int(model.SolCount),active_rows=len(active))
            report['trace'].append(row)
            if not model.SolCount:save();continue
            values=q.X.copy();row['phase_I_slack']=float(t.X)
            report['last_numeric_coefficients']=values.tolist();save()
            if t.X>1e-7:
                if model.Status==gp.GRB.OPTIMAL:
                    report['status']='positive_numeric_sampled_Phase_I_NOT_exact_infeasibility';break
                continue
            energies=one_flip_energies(values,bits,Z)
            deficit=required-energies;indices=np.flatnonzero(deficit>1e-7)
            row['violated_R1_rows']=len(indices)
            if not len(indices):
                report.update(status='complete_R1_numeric_feasible_NOT_integer_or_global_QUBO',
                    numeric_R1_coefficients=values.tolist(),R1_rows_checked=W.size);break
            strongest=indices[np.argsort(np.asarray(deficit).ravel()[indices],kind='stable')[-512:]]
            if not add(int(W.flat[int(i)])for i in strongest):
                report['status']='numeric_R1_stall_NOT_infeasibility';break
            save()
    if report['status']in('exact_zero_space_prepared_NOT_QUBO','original_zero_equations_prepared_exact_kernel_deferred_NOT_QUBO'):
        report['status']='bounded_Phase_I_unresolved_NOT_infeasibility'
    report['known_words']=sorted(known);save()
    print(report['status'],n,summary,report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('decoder','kernel','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--axes',type=int,nargs='+');p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--count-groups',type=json.loads)
    p.add_argument('--count-codes',type=json.loads)
    p.add_argument('--identity',action='store_true')
    p.add_argument('--skip-exact-kernel',action='store_true')
    p.add_argument('--direction',type=int)
    a=p.parse_args()
    if a.axes is None and a.count_groups is None and not a.identity:p.error('axes, count-groups or identity required')
    run(a.decoder,a.kernel,a.output,tuple(a.axes)if a.axes is not None else None,a.seconds,a.direction,a.count_groups,a.count_codes,a.identity,a.skip_exact_kernel)
