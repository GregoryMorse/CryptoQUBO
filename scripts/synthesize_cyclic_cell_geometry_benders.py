"""Separate arithmetic radix-labelability from exact quadratic zero geometry."""
from pathlib import Path
import hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.quadratic_zero_implications import rule_from_identity,replay_rule,axis_cube_rules,rule_key
from compiler.decoder_spectator_quotient import lift_candidate,quotient
from scripts.probe_spectator_quotient_ANY import project_exact_conflict
from scripts.polish_streaming_fixed_leaf import features,common_denominator_candidates,atomic_json
from scripts.search_dyadic_sat_lp_any import recover_farkas_conflict
from scripts.probe_small_chart_cube_sat_lp import optimize_until_resolved
from scripts.synthesize_joint_cyclic_inverse_cell import problem,selected_chart,normalized_parent_seed


def build_bank(sources,output,variables=8,cube_limit=512):
    if output.exists():raise ValueError('fresh immutable zero-geometry bank required')
    _,F=features(range(1<<variables),variables);rules=axis_cube_rules(variables,cube_limit)
    seen={rule_key(r)for r in rules};refs=[]
    for source in sources:
        raw=source.read_bytes();data=json.loads(raw);added=0
        if data.get('format')=='cryptoqubo.nonnegative-quadratic-zero-geometry-bank.v1':
            if data['variables']!=variables:raise ValueError('seed geometry bank has another literal cube')
            for rule in data['rules']:
                replay_rule(F,rule);key=rule_key(rule)
                if key not in seen:seen.add(key);rules.append(rule);added+=1
        for row in data.get('records',[]):
            if row.get('engine')in('geometry_benders','geometry_sat'):
                if row['problem']['input_variables']+row['problem']['target_state_digits']!=variables:continue
                for rule in row['learned_zero_implications']:
                    replay_rule(F,rule);key=rule_key(rule)
                    if key not in seen:seen.add(key);rules.append(rule);added+=1
                continue
            if row.get('engine')=='sat_lp'and row.get('quotient_proof',{}).get('reduced_variables')==variables:
                for proof in row['exact_Farkas_conflicts']:
                    rule=rule_from_identity(F,proof);key=rule_key(rule)
                    if key not in seen:seen.add(key);rules.append(rule);added+=1
                continue
            if 'chart'not in row:continue
            chart=row['chart'];entries=[];mandatory=row.get('mandatory_audit',{}).get('proof')
            if mandatory and mandatory.get('kind')=='integer_Farkas_using_only_mandatory_zeros':
                from scripts.audit_small_chart_ANY_obstructions import replay
                if not replay(chart,mandatory):raise ValueError('old mandatory certificate failed')
                entries.append((mandatory['exact_farkas'],mandatory['mandatory_zero_words']))
            fixed=row.get('feasibility')
            if fixed and fixed.get('exact_farkas'):
                from scripts.solve_active_native_chart import replay
                replay(fixed);entries.append((fixed['exact_farkas'],fixed['required_zero_words']))
            if not entries:continue
            reduced=quotient(chart)
            if reduced['proof']['reduced_variables']!=variables:continue
            for p,care in entries:
                full=dict(gap_rows=[w for w,v in p['inequality_weights']],gap_weights=[v for w,v in p['inequality_weights']],
                    zero_rows=[care[i]for i,v in p['equality_weights']],zero_weights=[v for i,v in p['equality_weights']])
                mapped=project_exact_conflict(reduced,full);rule=rule_from_identity(F,mapped);key=rule_key(rule)
                if key not in seen:seen.add(key);rules.append(rule);added+=1
        refs.append(dict(path=source.as_posix(),sha256=hashlib.sha256(raw).hexdigest(),new_rules=added))
        print('ZERO_BANK_SOURCE',source.name,added,flush=True)
    bank=dict(format='cryptoqubo.nonnegative-quadratic-zero-geometry-bank.v1',variables=variables,
        source_refs=refs,cube_rule_limit=cube_limit,rules=rules,NOT_a_radix_catalog_or_feasibility_result=True)
    for r in rules:replay_rule(F,r)
    atomic_json(output,bank);print('ZERO_GEOMETRY_BANK',variables,len(rules),flush=True);return bank


def initial_rules(variables,bank=None,cube_limit=512):
    _,F=features(range(1<<variables),variables)
    if bank is None:return axis_cube_rules(variables,cube_limit),None
    raw=bank.read_bytes();data=json.loads(raw)
    if data['variables']!=variables:raise ValueError('zero-geometry bank has a different literal cube')
    for r in data['rules']:replay_rule(F,r)
    return data['rules'],dict(path=bank.as_posix(),sha256=hashlib.sha256(raw).hexdigest())


def solve_geometry(parent,digits,env,*,seconds=60,fixed_weights=None,seed_parent=False,
        geometry_bank=None,cube_limit=512,maximum_iterations=3000):
    import gurobipy as gp
    if not 1<=seconds<=120 or not 1<=maximum_iterations<=10000:raise ValueError('bounded geometry-Benders budget required')
    started=time.monotonic();deadline=started+seconds;p=problem(parent,digits)
    a=p['input_variables'];order=p['order'];n=a+digits;bits,F=features(range(1<<n),n);F=F.astype(np.int64)
    patterns=np.arange(len(F))&((1<<a)-1);h=np.asarray(p['residual'])[patterns]
    initial,bank_ref=initial_rules(n,geometry_bank,cube_limit);learned=[];seen={rule_key(r)for r in initial}
    seed=normalized_parent_seed(parent,p)if seed_parent else None
    if fixed_weights is not None and(len(fixed_weights)!=digits or list(fixed_weights)!=sorted(fixed_weights)or
        any(type(w)is not int or not 1<=w<=order//2 for w in fixed_weights)):
        raise ValueError('canonical state weights required')
    master_seconds=lp_seconds=certificate_seconds=0.;iterations=0;candidate=None;chosen=None;care=[]
    status='unresolved_or_numeric_negative_NOT_portable_infeasibility';reason='deadline';numeric_status=None;arithmetic_start=False
    with gp.Model('cyclic_labelability_master_without_QUBO_coefficients',env=env)as master:
        master.Params.Threads=1;master.Params.SoftMemLimit=.8;master.Params.MIPFocus=1
        master.Params.IntFeasTol=1e-9;master.Params.FeasibilityTol=1e-9;master.Params.OutputFlag=0
        W=master.addMVar(digits,lb=1,ub=order//2,vtype=gp.GRB.INTEGER)
        if fixed_weights is not None:W.LB=fixed_weights;W.UB=fixed_weights
        for j in range(digits-1):master.addConstr(W[j]<=W[j+1])
        S=master.addMVar(a,lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
        C=master.addVar(lb=0,ub=order-1,vtype=gp.GRB.INTEGER)
        K=master.addMVar(len(F),lb=0,ub=((a+1)*(order-1)+digits*(order//2))//order,vtype=gp.GRB.INTEGER)
        zero=master.addMVar(len(F),vtype=gp.GRB.BINARY);wv=W.tolist();sv=S.tolist()
        for row in range(len(F)):
            expression=C+gp.LinExpr(bits[row,:a].astype(float).tolist(),sv)+gp.LinExpr(bits[row,a:].astype(float).tolist(),wv)-order*K[row]
            master.addGenConstrIndicator(zero[row].item(),True,expression,gp.GRB.EQUAL,int(h[row]))
        for x in range(1<<a):master.addConstr(zero[np.flatnonzero(patterns==x)].sum()>=1)
        def add_rule(rule):
            antecedents=rule['antecedent_zero_words']
            for word in rule['forced_zero_words']:
                master.addConstr(zero[antecedents].sum()-zero[word]<=len(antecedents)-1)
        for rule in initial:add_rule(rule)
        if seed is not None:
            W.Start=seed['weights'];S.Start=seed['shears'];C.Start=seed['base']
            z=F@np.asarray(seed['coefficients'])==0;zero.Start=z.astype(float)
            labels=seed['base']+bits[:,a:]@np.asarray(seed['weights']);K.Start=np.where(z,(labels-h)//order,0)
        elif digits>=order.bit_length()-1:
            # This is only an arithmetic MIP start, never a QUBO certificate.
            initial_weights=(list(fixed_weights)if fixed_weights is not None else
                sorted([1]*(digits-(order.bit_length()-1))+[1<<j for j in range(order.bit_length()-1)]))
            table={}
            for state in range(1<<digits):
                value=sum(w for j,w in enumerate(initial_weights)if state>>j&1)%order
                table.setdefault(value,state)
            if all(value in table for value in h):
                z=np.zeros(len(F),dtype=np.int64)
                for x,value in enumerate(p['residual']):z[x+(table[value]<<a)]=1
                W.Start=initial_weights;S.Start=np.zeros(a);C.Start=0;zero.Start=z
                labels=bits[:,a:]@np.asarray(initial_weights);K.Start=np.where(z,(labels-h)//order,0)
                arithmetic_start=True
        master.setObjective(0)
        while time.monotonic()<deadline and iterations<maximum_iterations:
            master.Params.TimeLimit=max(.01,min(3,deadline-time.monotonic()));t=time.monotonic();master.optimize()
            master_seconds+=time.monotonic()-t;numeric_status=int(master.Status)
            if not master.SolCount:
                if master.Status==gp.GRB.INFEASIBLE:reason='numeric_master_exhaustion_NOT_portable_proof';break
                continue
            values=zero.X;selected=np.flatnonzero(values>.5);care=selected.tolist();bounds=np.ones(len(F),dtype=np.int64);bounds[selected]=0
            readout=dict(weights=np.rint(W.X).astype(np.int64).tolist(),shears=np.rint(S.X).astype(np.int64).tolist(),base=int(round(C.X)))
            labels=readout['base']+bits[:,:a]@np.asarray(readout['shears'])+bits[:,a:]@np.asarray(readout['weights'])
            if np.any((labels[selected]-h[selected])%order):raise ValueError('master returned an invalid modular zero label')
            with gp.Model('full_nonnegative_quadratic_zero_set_oracle',env=env)as theory:
                theory.Params.Threads=1;theory.Params.Method=1;theory.Params.SoftMemLimit=.8;theory.Params.OutputFlag=0
                theory.Params.FeasibilityTol=1e-9;theory.Params.InfUnbdInfo=1;theory.Params.DualReductions=0
                q=theory.addMVar(F.shape[1],lb=-gp.GRB.INFINITY)
                gap=theory.addMConstr(F.astype(float),q,'>',bounds.astype(float))
                eq=theory.addMConstr(F[selected].astype(float),q,'=',np.zeros(len(selected)));theory.setObjective(0)
                t=time.monotonic();optimize_until_resolved(theory,deadline);lp_seconds+=time.monotonic()-t;iterations+=1
                if theory.Status==gp.GRB.INFEASIBLE:
                    t=time.monotonic();proof=recover_farkas_conflict(F,bounds,F,selected,gap.FarkasDual,eq.FarkasDual,
                        kernel_support_limit=128,kernel_feature_limit=128)
                    if proof is None:reason='unrecovered_numeric_ray_NOT_a_cut';break
                    rule=rule_from_identity(F,proof);certificate_seconds+=time.monotonic()-t
                    key=rule_key(rule)
                    if key in seen:raise AssertionError('a master assignment violates an already installed exact zero implication')
                    seen.add(key);learned.append(rule);add_rule(rule)
                elif theory.SolCount:
                    chart=selected_chart(parent,p,readout['weights'],readout['shears'],readout['base'])
                    axes=[p['kept'].index(i)for i in p['spectators']]
                    for point in common_denominator_candidates(q.X,F[selected],maximum=10**7,denominator_limit=4096):
                        energy=F@np.asarray(point,dtype=np.int64)
                        if np.any(energy<bounds)or np.any(energy[selected]):continue
                        try:candidate=lift_candidate(chart,list(point),axes)
                        except ValueError:continue
                        chosen=readout;break
                    if candidate is not None:status='independently_integer_verified_joint_inverse_cell';reason='integer_verified'
                    else:reason='continuous_positive_without_integer_recovery'
                    break
                else:reason='unresolved_theory_LP_NOT_infeasibility';break
        else:reason='iteration_budget'if iterations>=maximum_iterations else'deadline'
    return dict(status=status,candidate=candidate,problem=p,chosen_readout=chosen,reduced_selected_zero_words=care,
        fixed_weights=fixed_weights,normalized_verified_parent_seed_supplied=seed is not None,numeric_status=numeric_status,
        numeric_solutions=int(candidate is not None),runtime=time.monotonic()-started,seconds=time.monotonic()-started,
        engine='geometry_benders',geometry_bank=bank_ref,initial_axis_cube_limit=cube_limit,
        arithmetic_only_start_supplied_NOT_a_QUBO_certificate=arithmetic_start,
        initial_rules=len(initial),learned_zero_implications=learned,LPs_solved=iterations,
        master_seconds=master_seconds,LP_seconds=lp_seconds,certificate_seconds=certificate_seconds,stop_reason=reason,
        coefficient_cap_before_feasibility=False,semantic_rows_may_have_multiple_correct_zeros=True,
        master_has_no_QUBO_coefficients=True,all_cuts_rechecked_as_exact_decoder_independent_identities=True)


def replay_geometry(row,source_loader=None):
    n=row['problem']['input_variables']+row['problem']['target_state_digits'];_,F=features(range(1<<n),n)
    ref=row.get('geometry_bank')
    if ref is None:initial=axis_cube_rules(n,row['initial_axis_cube_limit'])
    else:
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('zero-geometry bank changed')
        bank=json.loads(raw)
        if bank['variables']!=n:raise ValueError('zero-geometry bank cube changed')
        initial=bank['rules']
    if len(initial)!=row['initial_rules']:raise ValueError('initial geometry rule count changed')
    for rule in [*initial,*row['learned_zero_implications']]:replay_rule(F,rule)
    if row.get('engine')=='geometry_sat':
        from compiler.cnf_cyclic_zero_master import build_master,zero_rule_clauses,cnf_digest
        from scripts.search_dyadic_sat_lp_any import verify_rup_proof
        p=row['problem'];cnf,ids=build_master(p['input_variables'],p['target_state_digits'],p['order'],p['residual'],row['fixed_weights'],
            encoding_version=row.get('arithmetic_CNF_encoding_version',1))
        if cnf_digest(cnf.clauses)!=row['arithmetic_CNF_sha256']or cnf.variables!=row['arithmetic_CNF_variables']:
            raise ValueError('arithmetic SAT master changed')
        if row['status']=='exact_infeasible_within_joint_cyclic_decoder_grammar':
            clauses=cnf.clauses+[c for r in [*initial,*row['learned_zero_implications']]for c in zero_rule_clauses(ids,r)]
            verify_rup_proof(clauses,row['master_SAT_RUP_lines'])
    return dict(exact_zero_implications_replayed=len(initial)+len(row['learned_zero_implications']),
        numeric_master_exhaustion_is_NOT_a_portable_negative=True)
