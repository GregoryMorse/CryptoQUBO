"""Test a larger one-output integer-root alphabet,not just AND2/Maj3.

Any integer affine S in[0,3] on care gives one counted output y=floor(S/2)
using (S-2y)(S-2y-1)/2,globally nonnegative on ALL integer inputs.
Its quadratic GF2 part is the clique on odd input coefficients of S and
can have rank>2. An exact Boolean quadratic master first asks whether such
a clique can replace two or more old carry outputs,modulo the FULL care
relations. Only then is the small bounded integer-affine range problem solved.
This is a sufficient cell family,not all possible QUBO relation cells.
"""
from pathlib import Path
from itertools import combinations
from threading import Timer
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.profile_composed_next_carry import composed_base_identity
from scripts.certify_affine_root_enumeration import replay_rup,explicit_empty_step
from scripts.polish_streaming_fixed_leaf import atomic_json


def geometry_master(quadratic,old,width,outputs=1,fix_all=False,minimum_selected=None):
    """Exact CNF for clique(a)=XOR(selected old columns),>=2 selected."""
    if not 1<=outputs<=8:raise ValueError('bounded independent quaternary output budget required')
    pairs=list(combinations(range(width),2));m=len(old);pstart=outputs*width+m+1;last=pstart+outputs*len(pairs)-1;clauses=[]
    for out in range(outputs):
        for j,(i,k)in enumerate(pairs):
            p=pstart+out*len(pairs)+j;x=out*width+i+1;y=out*width+k+1;clauses.extend(([-p,x],[-p,y],[p,-x,-y]))
    selected=list(range(outputs*width+1,outputs*width+m+1))
    if fix_all:
        clauses.extend([v]for v in selected)
    else:
        minimum=outputs+1 if minimum_selected is None else minimum_selected
        if type(minimum)is not int or minimum<1 or (minimum_selected is not None and minimum>len(old)+1):
            raise ValueError('bounded positive selected-column minimum required')
        if minimum>m:clauses.append([])
        else:clauses.extend(list(group)for group in combinations(selected,m-minimum+1))
    # Output permutations preserve the family. Order parity masks to remove
    # the k! gauge without fixing any coordinate or output truth function.
    for out in range(outputs-1):
        last+=1;prefix=last;clauses.append([prefix])
        for bit in reversed(range(width)):
            a=out*width+bit+1;b=(out+1)*width+bit+1;last+=1;next_prefix=last
            clauses.extend(([-prefix,-a,b],[-next_prefix,prefix],[-next_prefix,-a,b],[-next_prefix,a,-b],
                [-prefix,-a,-b,next_prefix],[-prefix,a,b,next_prefix]));prefix=next_prefix
    dimension=max((v.bit_length()for v in(*quadratic,*old)),default=0)
    def xor_zero(values):
        nonlocal last
        if not values:return
        current=values[0]
        for v in values[1:]:
            last+=1;s=last;clauses.extend(([-current,-v,-s],[current,v,-s],[current,-v,s],[-current,v,s]));current=s
        clauses.append([-current])
    for bit in range(dimension):xor_zero([pstart+out*len(pairs)+j for out in range(outputs)for j,v in enumerate(quadratic)if v>>bit&1]
        +[outputs*width+1+j for j,v in enumerate(old)if v>>bit&1])
    if len(clauses)>1500000 or last>400000:raise ValueError('finite quadratic geometry master cap exceeded')
    return clauses,last


def bounded_affine_lift(C,inverse,parity,*,seconds=5):
    import gurobipy as gp
    n=C.shape[1]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('quaternary_affine_root_labelability',env=env)as model:
            model.Params.Threads=1;model.Params.TimeLimit=seconds;model.Params.SoftMemLimit=1.;model.Params.SolutionLimit=1
            b=model.addMVar(n,lb=0,ub=3,vtype=gp.GRB.INTEGER)
            natural_wraps=(3*np.abs(inverse[1:]).sum(axis=1)+1)//2+1
            wraps=model.addMVar(n-1,lb=-natural_wraps,ub=natural_wraps,vtype=gp.GRB.INTEGER)
            model.addConstr(C.astype(float)@b>=0);model.addConstr(C.astype(float)@b<=3)
            model.addConstr(inverse[1:].astype(float)@b==np.asarray(parity,dtype=float)+2*wraps)
            model.setObjective(0);model.optimize();info=dict(status=int(model.Status),solutions=int(model.SolCount))
            if not model.SolCount:return None,info
            values=np.rint(b.X).astype(np.int64);coeff=inverse@values;care=C@values
            if np.any(care<0)or np.any(care>3)or any(int(a)%2!=v for a,v in zip(coeff[1:],parity)):raise ValueError('quaternary lift failed exact integer replay')
            return tuple(map(int,coeff)),info


def run(source,carry,problem,output,*,seconds=50,control=False,outputs=1,fix_all=False):
    from pysat.solvers import Solver
    started=time.monotonic()
    if not 5<=seconds<=90:raise ValueError('bounded affine-cell geometry test required')
    if control:
        width=3;words=list(range(8));B=np.asarray([[(w>>i)&1 for i in range(width)]for w in words],dtype=np.int64)
        span=BinarySpan(((1<<8)-1,*(bit_column(B[:,j])for j in range(width))));quadratic=[span.reduce(bit_column(B[:,i]&B[:,j]))[0]for i,j in combinations(range(width),2)];old=quadratic
        from scripts.export_current_affine_root_problem import root_problem
        A,minor,inverse,C=root_problem(words,width);data=None
    else:
        data=json.loads(source.read_text());known=json.loads(carry.read_text());g=promoted_geometry(data['parent_base']);width=data['inputs'];words=data['input_words']
        if(data['source_parent_carry_sha256']!=known['parent_carry_sha256']or composed_base_identity(data['parent_base'])!=composed_base_identity(known['parent_base'])):
            raise ValueError('known carry and actual care use different composed parents')
        if tuple(g['words'])!=tuple(words)or bit_column(data['carry_bits'])!=g['carry']:raise ValueError('complete actual arithmetic care required')
        B=np.asarray([[(w>>i)&1 for i in range(width)]for w in words],dtype=np.int64);span=g['span']
        quadratic=[span.reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(width),2)]
        old=[span.reduce(bit_column(sum(c+B@np.asarray(row,dtype=np.int64)for c,row in cell['forms'])>=2))[0]for cell in known['cells']]
        if __import__('functools').reduce(int.__xor__,old,0)!=span.reduce(g['carry'])[0]:raise ValueError('known cells do not implement the actual full carry')
        with np.load(problem,allow_pickle=False)as f:C=f['C'];inverse=f['inverse'];A=f['A'];minor=f['minor_rows'];meta=json.loads(str(f['metadata']))
        if meta['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()or not np.array_equal(A,np.column_stack((np.ones(len(B),dtype=np.int64),B))):raise ValueError('exact root problem has different care')
    space=BinarySpan(quadratic);pivots=sorted(space.basis)
    def compact(v):return sum((v>>p&1)<<i for i,p in enumerate(pivots))
    if len(BinarySpan(compact(v[0])for v in space.basis.values()).basis)!=len(pivots):raise ValueError('quadratic care projection not injective')
    if any(space.reduce(v)[0]for v in old):raise ValueError('old carry columns outside quadratic care space')
    clauses,variables=geometry_master([compact(v)for v in quadratic],[compact(v)for v in old],width,outputs=outputs,fix_all=fix_all)
    result=dict(format='cryptoqubo.quaternary-affine-carry-cell.v1',status='geometry_unresolved_NOT_infeasibility',control=control,
        source_sha256=None if control else hashlib.sha256(source.read_bytes()).hexdigest(),care_rank=len(pivots),inputs=width,
        CNF_variables=variables,CNF_clauses=len(clauses),complete_care_rows=len(words),outputs=outputs,fixed_all_old_outputs=fix_all,
        alphabet='one integer-affine S in[0,3],one counted y=floor(S/2),global adjacent-root penalty',
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as solver:
        timer=Timer(max(.01,seconds-(time.monotonic()-started)-5*outputs),solver.interrupt);timer.start()
        try:answer=solver.solve_limited(expect_interrupt=True)
        finally:timer.cancel()
        if answer is False:
            proof=explicit_empty_step(solver.get_proof());output.with_suffix('.drup').write_text('\n'.join(proof)+'\n');checked=replay_rup(clauses,proof,variables)
            result.update(status='exact_quaternary_affine_cell_geometry_excluded_ON_THIS_CARE',independent_RUP_replay=checked,
                proof_sha256=hashlib.sha256(output.with_suffix('.drup').read_bytes()).hexdigest())
        elif answer:
            assignment={abs(v):int(v>0)for v in solver.get_model()};parities=[[assignment[out*width+i+1]for i in range(width)]for out in range(outputs)]
            selected=[i for i in range(len(old))if assignment[outputs*width+1+i]]
            target=0;value=0
            for i in selected:target^=old[i]
            for parity in parities:
                for (i,j),col in zip(combinations(range(width),2),quadratic):
                    if parity[i]and parity[j]:value^=col
            if target!=value or len(selected)<outputs+1:raise ValueError('quadratic master failed complete care geometry replay')
            coeffs=[];lifts=[]
            for parity in parities:
                coeff,lift=bounded_affine_lift(C,inverse,parity,seconds=max(.1,min(5,(seconds-(time.monotonic()-started))/max(1,outputs-len(coeffs)))))
                lifts.append(lift)
                if coeff is None:break
                coeffs.append(coeff)
            result.update(status='exact_quadratic_geometry_found_range_lift_unresolved',input_coefficient_parities=parities,replaced=selected,integer_range_solvers=lifts)
            if len(coeffs)==outputs:
                column=0
                for coeff in coeffs:
                    S=A@np.asarray(coeff,dtype=np.int64);column^=bit_column(S//2)
                actual=0
                for i in selected:actual^=old[i]
                # old[] contains affine-reduced columns,so reducing once again
                # is harmless and retains the physical phase for the new cell.
                remainder,phase=span.reduce(column^actual)
                if remainder:raise ValueError('bounded quaternary root lost target carry parity')
                result.update(status='verified_quaternary_affine_replacement_REQUIRES_compilation',integer_affine_forms=coeffs,
                    affine_phase=[phase>>i&1 for i in range(width+1)],all_care_integer_values_in_0_to_3=True,new_outputs=len(old)-len(selected)+outputs)
    if control and result['status']!='verified_quaternary_affine_replacement_REQUIRES_compilation':raise ValueError('known three-AND to MAJ control not reproduced')
    result['seconds']=time.monotonic()-started;atomic_json(output,result);print({k:result.get(k)for k in('status','new_outputs','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','carry','problem'):p.add_argument('--'+name,type=Path)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=50);p.add_argument('--control',action='store_true')
    p.add_argument('--outputs',type=int,default=1);p.add_argument('--fix-all',action='store_true')
    a=p.parse_args();run(a.source,a.carry,a.problem,a.output,seconds=a.seconds,control=a.control,outputs=a.outputs,fix_all=a.fix_all)
