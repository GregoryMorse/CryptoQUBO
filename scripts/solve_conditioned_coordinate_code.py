"""Bounded exact-weight decoding of a complete finite conditional function bank.

Choose ANY <=7 coordinate functions,not a small replacement of the old eight.
The selected truth columns must XOR to the carry modulo physical affine
phase. Both backends solve only this finite binary code,not QUBO coefficients.
All positive selections are replayed on original integer truth columns and
compiled through the already verified local-cell construction.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.sparse_coordinate_code import compact_coordinates,sparse_checks
from scripts.polish_streaming_fixed_leaf import atomic_json


def members(mask):
    while mask:
        low=mask&-mask;yield low.bit_length()-1;mask^=low


def solve_gurobi(rows,rhs,count,bound,seconds):
    import gurobipy as gp
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',2);env.start()
        with gp.Model('finite_carry_minimum_weight_code',env=env)as m:
            m.Params.OutputFlag=0;m.Params.Threads=2;m.Params.TimeLimit=seconds;m.Params.SoftMemLimit=2
            m.Params.MIPFocus=1;m.Params.Heuristics=.2;m.Params.Presolve=2;m.Params.Cuts=2;m.Params.Seed=0
            x=m.addVars(count,vtype=gp.GRB.BINARY,name='coordinate')
            for i,(mask,r)in enumerate(zip(rows,rhs)):
                axes=list(members(mask));p=m.addVar(vtype=gp.GRB.INTEGER,lb=0,ub=min(len(axes)//2,bound//2),name=f'parity{i}')
                m.addConstr(gp.quicksum(x[j]for j in axes)-2*p==r)
            weight=gp.quicksum(x.values());m.addConstr(weight<=bound);m.setObjective(weight);m.optimize()
            result=dict(status='Gurobi_timeout_or_unresolved_NOT_infeasibility',solver_status=int(m.Status),solutions=int(m.SolCount))
            if m.SolCount:
                values=[x[j].X for j in range(count)]
                if any(abs(v-round(v))>1e-6 for v in values):raise ValueError('reported selector point is not integer')
                result.update(status='candidate_codeword_REQUIRES_exact_truth_replay',selected=[j for j,v in enumerate(values)if round(v)])
            elif m.Status==gp.GRB.INFEASIBLE:result['status']='solver_reported_finite_code_bound_UNSAT_NOT_independent_certificate'
            return result


def solve_sat(rows,rhs,count,bound,seconds):
    from pysat.card import CardEnc,EncType
    from pysat.solvers import Solver
    cnf=CardEnc.atmost(list(range(1,count+1)),bound=bound,encoding=EncType.seqcounter);next_var=cnf.nv
    started=time.monotonic();deadline=started+seconds
    with Solver(name='g4',bootstrap_with=cnf.clauses)as solver:
        for mask,r in zip(rows,rhs):
            axes=[j+1 for j in members(mask)];current=axes[0]
            for value in axes[1:]:
                next_var+=1;out=next_var
                for clause in((current,value,-out),(-current,-value,-out),(-current,value,out),(current,-value,out)):solver.add_clause(clause)
                current=out
            solver.add_clause([current if r else-current])
        solver.set_phases([-(j+1)for j in range(count)])
        while time.monotonic()<deadline:
            solver.conf_budget(5000);answer=solver.solve_limited()
            if answer is None:continue
            if not answer:return dict(status='solver_reported_finite_code_bound_UNSAT_NOT_independent_certificate',solver_variables=next_var)
            model={j for j in solver.get_model()if j>0}
            return dict(status='candidate_codeword_REQUIRES_exact_truth_replay',selected=[j for j in range(count)if j+1 in model],solver_variables=next_var)
    return dict(status='SAT_timeout_NOT_infeasibility',solver_variables=next_var)


def materialize(saved,selected,output):
    from scripts.search_sparse_care_relation_atoms import load_atlas,hydrate,compile_solution
    from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
    from compiler.conditional_six_cell_functions import ConditionalSixCellFunctions
    from scripts.mine_conditioned_facet_carry_coordinates import bit_column
    data=json.loads((ROOT/saved['source']).read_text());bank=saved['coordinate_bank'];groups=saved['coordinate_feature_groups']
    if hashlib.sha256((ROOT/saved['source']).read_bytes()).hexdigest()!=saved['source_sha256']:raise ValueError('actual care source changed')
    atlas=load_atlas(ROOT/'compiler/data/six_coordinate_facets.npz');inputs=data['inputs'];words=data['input_words']
    carry=bit_column(data['carry_bits']);phase_column=carry;columns=[];items=[];libraries={}
    for i,j in enumerate(selected):
        entry=bank[j];column=entry['column'];columns.append(column);phase_column^=column;item=dict(entry['item'],output_axes=[i])
        if item['kind']=='compiled_six_cell':
            domain=item['function_domain']
            if domain not in libraries:libraries[domain]=ConditionalSixCellFunctions(atlas,domain)
            item.update(libraries[domain].construct(item['function_id']))
        items.append(item)
    affine=BinarySpan(((1<<len(words))-1,*(sum(((w>>j)&1)<<i for i,w in enumerate(words))for j in range(inputs))))
    rem,phase=affine.reduce(phase_column)
    if rem:raise ValueError('selected coordinate functions do not implement the actual affine carry')
    phases=[phase>>j&1 for j in range(inputs+1)];codes=[sum((column>>i&1)<<j for j,column in enumerate(columns))for i in range(len(words))]
    candidate=dict(data,outputs=len(selected),atoms=items,feature_groups=groups,phase_hint=phases,label_hint=codes,known_eight_gate_positive_control=False)
    atoms,F=hydrate(candidate,atlas);solution=dict(selected_atoms=list(range(len(selected))),labels=codes,affine_phase=phases)
    compiled=compile_solution(candidate,atlas,atoms,F,solution)
    result=dict(status='exact_coordinate_codeword_and_integer_carry_verified_REQUIRES_complete_leaf',candidate_codebook=candidate,solution=solution,compiled_carry=compiled)
    atomic_json(output,result);return result


def run(source,output,*,backend='gurobi',seconds=45,bound=7):
    started=time.monotonic();saved=json.loads(source.read_text());bank=saved['coordinate_bank'];columns=[e['quotient']for e in bank]
    basis,compact,target=compact_coordinates(columns,saved['target_affine_quotient']);rows,rhs,checks=sparse_checks(compact,target,len(basis))
    result=dict(format='cryptoqubo.finite-conditioned-carry-code-solve.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),backend=backend,
        coordinate_functions=len(bank),maximum_outputs=bound,any_coordinate_basis_allowed=True,
        fixed_old_output_subset_NOT_required=True,checks=checks,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    answer=(solve_gurobi if backend=='gurobi'else solve_sat)(rows,rhs,len(bank),bound,max(1,seconds-(time.monotonic()-started)));result.update(answer)
    if 'selected'in answer:
        chosen=answer['selected'];value=0
        for j in chosen:value^=columns[j]
        if len(chosen)>bound or value!=saved['target_affine_quotient']:raise ValueError('finite codeword failed original exact quotient replay')
        result['exact_original_truth_column_replay']=True
        result['candidate_carry']=materialize(saved,chosen,output.with_suffix('.carry.json'))
        result['status']='verified_smaller_carry_REQUIRES_complete_modular_leaf'
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result[k]for k in('status','coordinate_functions','maximum_outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--backend',choices=('gurobi','sat'),default='gurobi');p.add_argument('--seconds',type=float,default=45);p.add_argument('--bound',type=int,choices=(6,7),default=7);a=p.parse_args()
    run(a.source,a.output,backend=a.backend,seconds=a.seconds,bound=a.bound)
