"""Explain a verified inverse QUBO by globally nonnegative integer-root cells.

For every integer affine u, u(u-1)/2>=0 on the whole Boolean cube. Transfer
known root relations through the EXACT unimodular coordinate map; include
old coordinate literals, whose now nontrivial penalties repair integer
domains. Test coefficientwise nonnegative-cone membership. Only exact rational
identities or exact separating functionals count as results. A cone exclusion
is NOT QUBO infeasibility or an all-width obstruction. No catalog mutation.
"""
from pathlib import Path
import argparse,hashlib,json,math,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from scripts.rechart_collective_release_states import root_form,transform_word
from scripts.verify_collective_release_rechart import verify_record
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.analyze_collective_alias_quotient import exact_row_quotient
from compiler.affine_root_qubo import adjacent_root_penalty


def root_penalty(constant,row):
    return adjacent_root_penalty(constant,row)


def inverse_expressions(width,derivation):
    pivots=derivation['pivots'];forms=derivation['forms'];order=derivation['kept_old_axes']
    if len(pivots)!=2 or derivation['retired_axes'] or sorted(order)!=list(range(width)):
        raise ValueError('two-root unimodular map without retirement required')
    i,j=pivots;(c,A),(d,B)=forms;det=A[i]*B[j]-A[j]*B[i]
    if abs(det)!=1:raise ValueError('unimodular pivot matrix required')
    expressions=[(0,tuple(int(k==axis) for k in range(width))) for axis in range(width)]
    for axis,(a,b) in zip(pivots,((B[j]//det,-A[j]//det),(-B[i]//det,A[i]//det))):
        row=[-a*x-b*y for x,y in zip(A,B)];row[i]=a;row[j]=b
        expressions[axis]=(-a*c-b*d,tuple(row))
    return tuple((c,tuple(row[k] for k in order)) for c,row in expressions)


def transfer_root(form,expressions):
    c,row=form;n=len(row);out=[0]*n
    if len(expressions)!=n:raise ValueError('aligned inverse expressions required')
    for a,(offset,values) in zip(row,expressions):
        c+=a*offset
        for j,b in enumerate(values):out[j]+=a*b
    other=(1-c,tuple(-a for a in out));return min((c,tuple(out)),other)


def prepare(proof,construction,face,cells,weighted_directory):
    target=json.loads(proof.read_text());built=json.loads(construction.read_text());oldface=json.loads(face.read_text());library=json.loads(cells.read_text())
    digest=hashlib.sha256(face.read_bytes()).hexdigest()
    if (library['source_face_sha256']!=digest or built['source_face_sha256']!=digest
            or target['case']!=built['record']['case'] or target['status']!='complete_integer_leaf_independently_verified'):
        raise ValueError('matching independently verified chart and root sources required')
    old=dict(oldface['core_decoder'],selected=oldface['zero_face']['selected_zero_words']);n=old['width']
    if (len(target['core_coefficients'])!=n*(n+1)//2+1 or any(type(v) is not int for v in target['core_coefficients'])):
        raise ValueError('exact aligned integer target coefficients required')
    record=built['record'];d=record['derivations'][0]
    decoder=verify_record(old,d['forms'],record);inverse=inverse_expressions(n,d)
    # n+1 evaluations prove the inverse affine identities on ALL integer inputs.
    for w in (0,*(1<<i for i in range(n))):
        bits=[w>>i&1 for i in range(n)];current=bits.copy()
        for axis,(c,row) in zip(d['pivots'],d['forms']):current[axis]=c+sum(a*b for a,b in zip(row,bits))
        current=[current[i] for i in d['kept_old_axes']]
        if any(c+sum(a*b for a,b in zip(row,current))!=bits[i] for i,(c,row) in enumerate(inverse)):
            raise ValueError('inverse affine map failed scalar identity replay')
    oldcells=list(library['old_chart_zero_cells'])
    for axis in range(n):
        data=json.loads((weighted_directory/f'anchor{axis}.json').read_text())
        if data['source_face_sha256']!=digest or data['status']!='complete_anchor':raise ValueError('different or incomplete weighted cells')
        oldcells.extend(data['old_chart_zero_cells'])
    forms=[(root_form(c,n),dict(kind=c['kind'],axes=c['axes'])) for c in oldcells]
    forms.extend(((0,tuple(int(i==j) for i in range(n))),dict(kind='old_coordinate_domain',axis=j)) for j in range(n))
    unique={};zero_cells=0;mask=(1<<n)-1
    mapped=[transform_word(w,d['pivots'],d['forms'],d['kept_old_axes']) for w in old['selected']]
    for oldform,origin in forms:
        c,row=transfer_root(oldform,inverse);q=root_penalty(c,row)
        if not any(q):zero_cells+=1;continue
        divisor=math.gcd(*q);q=tuple(v//divisor for v in q)
        equal=True;complemented=True
        for oldword,newword in zip(old['selected'],mapped):
            a=oldform[0]+sum(v*(oldword>>i&1) for i,v in enumerate(oldform[1]))
            b=c+sum(v*(newword>>i&1) for i,v in enumerate(row))
            if a not in (0,1) or b not in (0,1):raise ValueError('root image lost a required zero')
            equal=equal and a==b;complemented=complemented and b==1-a
        if not (equal or complemented):raise ValueError('root image is not a single globally oriented affine identity')
        if q not in unique:unique[q]=dict(root=(c,row),positive_divisor=divisor,coefficients=q,origins=[])
        unique[q]['origins'].append(origin)
    return dict(case=target['case'],core_coefficients=target['core_coefficients'],cells=list(unique.values()),
        original_root_count=len(forms),zero_polynomial_roots_omitted=zero_cells,
        exact_inverse_affine_expressions=inverse,decoder_replay=decoder,
        all_cells_globally_nonnegative_by_integer_root_lemma=True,
        all_required_zeros_replayed=True,target_proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),
        construction_sha256=hashlib.sha256(construction.read_bytes()).hexdigest(),source_face_sha256=digest)


def span_certificate(C,q):
    proof=exact_row_quotient(C,np.asarray([q],dtype=np.int64));residue=proof['quotients'][0]
    if not any(residue):return None,proof['exact_rank']
    j=next(i for i,v in enumerate(residue) if v);free=proof['free_columns'][j];w=[0]*len(q)
    w[free]=proof['denominator']
    for pivot,row in zip(proof['pivot_columns'],proof['integer_reduced_rows']):w[pivot]=-row[free]
    divisor=math.gcd(*w);w=[v//divisor for v in w]
    products=[sum(int(a)*b for a,b in zip(row,w)) for row in C]
    target=sum(int(a)*b for a,b in zip(q,w))
    if any(products) or not target:raise ValueError('exact span separator failed')
    return dict(integer_functional=w,cell_products=products,target_product=target,
        every_library_cell_annihilated_exactly=True),proof['exact_rank']


def solve_prepared(report,output,*,seconds=40,started=None):
    import gurobipy as gp
    import sympy as sp
    if not 1<=seconds<=90:raise ValueError('finite root-cone solve required')
    started=time.monotonic() if started is None else started
    for key in ('span_separator','cone_separator','decomposition','solver_status','exact_cell_linear_span_rank'):report.pop(key,None)
    for cell in report['cells']:
        c,row=cell['root'];divisor=cell['positive_divisor']
        if type(divisor) is not int or divisor<1 or root_penalty(c,row)!=tuple(divisor*v for v in cell['coefficients']):
            raise ValueError('root-cell polynomial/divisor does not match its exact analytic certificate')
        if any(c+sum(a*(w>>i&1) for i,a in enumerate(row)) not in (0,1) for w in report['case']['selected']):
            raise ValueError('root cell is not zero on every required source witness')
    C=np.asarray([c['coefficients'] for c in report['cells']],dtype=np.int64);q=np.asarray(report['core_coefficients'],dtype=np.int64)
    report.update(format='cryptoqubo.verified-root-cell-cone.v1',status='prepared',
        public_catalog_mutated=False,uniform_compiler_proved=False,seconds=0)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save();certificate,rank=span_certificate(C,q);report['exact_cell_linear_span_rank']=rank
    if certificate is not None:
        report.update(status='exact_target_OUTSIDE_known_root_cell_LINEAR_SPAN_NOT_QUBO_infeasibility',span_separator=certificate)
        save();print(dict(status=report['status'],cells=len(C),rank=rank,seconds=report['seconds']),flush=True);return report
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('exact_known_root_cone',env=env) as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.8
            model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9
            model.Params.TimeLimit=max(.1,seconds-(time.monotonic()-started))
            weights=model.addMVar(len(C),lb=0);constraint=model.addConstr(C.T.astype(float)@weights==q.astype(float));model.setObjective(weights.sum());model.optimize()
            report['solver_status']=int(model.Status)
            if model.SolCount:
                support=list(map(int,np.flatnonzero(weights.X>1e-8)));M=sp.Matrix(C[support].T.tolist());v=sp.Matrix(q.tolist())
                solution,params=M.gauss_jordan_solve(v)
                if params.rows:raise ValueError('LP support is not an independent exact decomposition basis')
                if any(x<0 for x in solution) or M*solution!=v:raise ValueError('exact nonnegative decomposition failed')
                report.update(status='exact_nonnegative_known_root_cell_decomposition',
                    decomposition=[dict(cell=i,numerator=int(x.p),denominator=int(x.q)) for i,x in zip(support,solution)])
            elif model.Status==gp.GRB.INFEASIBLE:
                ray=np.asarray(constraint.FarkasDual,dtype=float)
                for sign in (1,-1):
                    for power in range(4,25,2):
                        w=tuple(map(int,np.rint(sign*ray/max(1e-30,float(np.max(np.abs(ray))))*(1<<power))))
                        cellproducts=[sum(int(a)*b for a,b in zip(row,w)) for row in C];target=sum(int(a)*b for a,b in zip(q,w))
                        if min(cellproducts)>=0 and target<0:
                            report.update(status='exact_known_root_CONE_exclusion_NOT_QUBO_infeasibility',cone_separator=dict(integer_functional=w,cell_products=cellproducts,target_product=target));break
                    if 'cone_separator' in report:break
                if 'cone_separator' not in report:report['status']='numeric_cone_infeasible_NOT_exact_proof'
            else:report['status']='finite_cone_solve_unresolved'
    save();print(dict(status=report['status'],cells=len(C),rank=rank,seconds=report['seconds']),flush=True);return report


def run(proof,construction,face,cells,weighted_directory,output,*,seconds=40):
    started=time.monotonic();report=prepare(proof,construction,face,cells,weighted_directory)
    return solve_prepared(report,output,seconds=seconds,started=started)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('proof','construction','face','cells','weighted-directory','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=40);a=p.parse_args()
    run(a.proof,a.construction,a.face,a.cells,a.weighted_directory,a.output,seconds=a.seconds)
