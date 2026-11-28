"""Complete affine-root networks on a FIXED full-rank source zero code.

Enumerate every real-affine function Boolean on that code (up to NOT),
then retain its root product only if it is nonnegative on the WHOLE cube.
Completeness requires affine rank n+1, so each truth function has one
coefficient representation. This tests frustration-free sums of univariate
quadratic affine-root penalties, not all quadratic energies or other ANY
representatives. No new states, decoder changes, or catalog mutations.
"""
from pathlib import Path
import argparse,copy,json,math,sys,time
from fractions import Fraction
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.propose_Boolean_affine_decoder_merges import Boolean_affine_family
from scripts.probe_small_NAE_merge_charts import cube,chart_for_new_separator
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import (
    compile_shared_inverse_leaf,verify_shared_leaf,metrics,inverse_leaf_fingerprint)


def affine_root_polynomial(numerator,denominator):
    """Constant-last multilinear coefficients of A*(A-D), without floats."""
    if type(denominator)is not int or denominator<=0 or any(type(a)is not int for a in numerator):
        raise ValueError('exact rational affine root required')
    c,*a=numerator;n=len(a)
    return tuple(map(int,_zero_auxiliary_vector(c*(c-denominator),
        [v*v+(2*c-denominator)*v for v in a],
        {(i,j):2*a[i]*a[j]for i in range(n)for j in range(i+1,n)})))


def complete_library(n,words):
    if type(n)is not int or not 1<=n<=12 or not words or any(type(w)is not int or not 0<=w<1<<n for w in words):
        raise ValueError('bounded nonempty exact source code required')
    words=sorted(set(words));bits=((np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1)
    family,metadata=Boolean_affine_family(bits)
    if not metadata['coefficient_representations_complete']:
        raise ValueError('full affine rank n+1 required for complete root enumeration')
    all_bits=((np.arange(1<<n,dtype=np.int64)[:,None]>>np.arange(n))&1)
    cells={};discarded_mixed=discarded_zero=0
    for coefficients,_ in family:
        raw=list(map(int,coefficients));D=int(metadata['coefficient_denominator'])
        g=math.gcd(D,*raw);A=[v//g for v in raw];D//=g
        q=affine_root_polynomial(A,D)
        if sum(map(abs,q))>=2**60:raise ValueError('unsafe exact root-energy arithmetic envelope')
        values=A[0]+all_bits@np.asarray(A[1:],dtype=np.int64)
        if max(map(abs,map(int,values)),default=0)**2*4>=2**62:
            raise ValueError('unsafe exact root-value arithmetic envelope')
        energy=values*(values-D)
        if np.any(energy[words]):raise AssertionError('root lost a source zero')
        if not np.any(energy):discarded_zero+=1;continue
        sign=1 if np.all(energy>=0)else -1 if np.all(energy<=0)else 0
        if not sign:discarded_mixed+=1;continue
        divisor=math.gcd(*q);q=tuple(sign*v//divisor for v in q)
        cells.setdefault(q,dict(root_numerators=A,root_denominator=D,
            polynomial_sign=sign,positive_divisor=divisor,coefficients=list(q)))
    return list(cells.values()),dict(metadata,
        retained_distinct_nonnegative_root_polynomials=len(cells),
        identically_zero_polynomials_omitted=discarded_zero,
        globally_indefinite_root_polynomials_omitted=discarded_mixed,
        all_affine_root_functions_enumerated_up_to_NOT=True,
        affine_squares_vanishing_on_this_full_rank_code_are_identically_zero=True)


def rational_vectors(values):
    for bound in (64,4096,1048576):
        r=[Fraction(float(v)).limit_denominator(bound)for v in values]
        D=math.lcm(*(v.denominator for v in r));a=[int(v*D)for v in r]
        g=math.gcd(D,*a);yield [v//g for v in a],D//g


def exact_cone_certificate(A,target,values,*,dual=False):
    """A has one coefficient vector per row; numeric output is never proof."""
    for a,D in rational_vectors(values):
        if dual:
            for sign in (1,-1):
                y=[sign*v for v in a]
                products=[sum(int(v)*w for v,w in zip(row,y))for row in A]
                rhs=sum(int(v)*w for v,w in zip(target,y))
                if min(products,default=0)>=0 and rhs<0:
                    return dict(integer_functional=y,nonnegative_cell_products=products,negative_target_product=rhs)
        elif all(v>=0 for v in a):
            products=[sum(int(A[i,j])*a[i]for i in range(len(a)))for j in range(len(target))]
            if products==[D*int(v)for v in target]:
                return dict(integer_cell_weights=a,denominator=D)
    return None


def analyze(parent,env=None,seconds=8):
    started=time.monotonic();audit=verify_shared_leaf(parent);n=parent['variables']
    cells,enumeration=complete_library(n,audit['all_zero_words'])
    _,F,_,valid=cube(parent);F=F.astype(np.int64)
    common=np.ones(len(F),dtype=bool)
    for cell in cells:
        energy=F@np.asarray(cell['coefficients'],dtype=np.int64)
        if np.any(energy<0)or np.any(energy[audit['all_zero_words']]):raise AssertionError('root polynomial replay failed')
        common&=energy==0
    missing=np.flatnonzero(common&~valid).tolist()
    row=dict(modulus=parent['modulus'],variables=n,source_parent=copy.deepcopy(parent),
        source_fingerprint=inverse_leaf_fingerprint(parent),source_zeroes=len(audit['all_zero_words']),
        complete_root_enumeration=enumeration,cells=cells,
        invalid_words_undetectable_by_every_compatible_root=missing,
        fixed_code_frustration_free_root_network_exists=not missing,
        candidate=None,source_energy_decomposition=None,source_energy_cone_exclusion=None,
        other_quadratic_cells_and_different_ANY_representatives_NOT_excluded=True)
    if cells:
        A=np.asarray([c['coefficients']for c in cells],dtype=np.int64)
        target=np.asarray(parent['coefficients'],dtype=np.int64)
        if not missing:
            total=A.sum(axis=0);g=math.gcd(*map(int,total))
            candidate=chart_for_new_separator(parent)
            # Existing exact construction identities belong to the old energy.
            for key in ('integer_affine_constructor_certificate','integer_affine_source_parent'):
                if key in candidate:candidate['source_'+key+'_before_new_root_network']=candidate.pop(key)
            candidate.update(coefficients=[int(v)//g for v in total],
                construction_type='complete_fixed_zero_code_affine_root_network',
                affine_root_network=cells,affine_root_network_integer_normalization=g,
                coefficient_solver_used=False,global_minimality_proved=False,
                global_coefficient_minimality_proved=False,uniform_linear_recurrence_proved=False,
                source_polynomial_restriction_claimed=False)
            candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
            row['candidate']=candidate
        if env is not None:
            import gurobipy as gp
            with gp.Model('complete_compatible_affine_root_cone',env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=seconds
                model.Params.Method=1;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                w=model.addMVar(len(A),lb=0);eq=model.addMConstr(A.T.astype(float),w,'=',target.astype(float))
                model.setObjective(w.sum());model.optimize();row['numeric_cone_solver_status']=int(model.Status)
                if model.SolCount:row['source_energy_decomposition']=exact_cone_certificate(A,target,w.X)
                elif model.Status==gp.GRB.INFEASIBLE:
                    row['source_energy_cone_exclusion']=exact_cone_certificate(A,target,eq.FarkasDual,dual=True)
    row.update(status='finite_complete_fixed_code_affine_root_network_diagnostic_complete',seconds=time.monotonic()-started)
    return row


def literal_facet_completion(root_report,env=None,seconds=8):
    """All native six-axis placements of the existing verified facet cache.

    No affine substitution or fresh state is permitted. Negative coverage
    concerns this exact library and this complete good code, not ANY choices.
    """
    from itertools import combinations
    from compiler.finite_relation_cells import FiniteRelationCellCatalog
    from sat_qubo.shared_inverse_leaf import restrict_coefficients
    parent=root_report['source_parent'];n=parent['variables']
    if not 6<=n<=12:raise ValueError('six through12 native coordinates required')
    audit=verify_shared_leaf(parent);words=audit['all_zero_words']
    catalog=FiniteRelationCellCatalog();Q,Z=catalog.cells(6)
    candidates={tuple(c['coefficients']):dict(kind='affine_root',cell=c)for c in root_report['cells']}
    placed=0
    for axes in combinations(range(n),6):
        care=sum(1<<w for w in {sum((word>>axis&1)<<j for j,axis in enumerate(axes))for word in words})
        indices=np.flatnonzero((Z&np.uint64(care))==np.uint64(care))
        placed+=len(indices)
        for index in indices:
            aliases=tuple((axis,0,1)for axis in axes)
            q=tuple(map(int,restrict_coefficients(tuple(map(int,Q[index])),aliases,n)))
            candidates.setdefault(q,dict(kind='six_literal_facet',native_support=list(axes),
                catalog_index=int(index),local_coefficients=list(map(int,Q[index]))))
        if len(candidates)>20000:raise ValueError('bounded fixed-code facet inventory exceeded; no completeness claim emitted')
    definitions=list(candidates.values());A=np.asarray(list(candidates),dtype=np.int64)
    _,F,_,valid=cube(parent);F=F.astype(np.int64);common=np.ones(len(F),dtype=bool)
    for start in range(0,len(A),256):
        energy=F@A[start:start+256].T
        if np.any(energy<0)or np.any(energy[words]):raise AssertionError('complete facet/root library replay failed')
        common&=np.all(energy==0,axis=1)
    missing=np.flatnonzero(common&~valid).tolist()
    result=dict(modulus=parent['modulus'],variables=n,source_fingerprint=inverse_leaf_fingerprint(parent),
        all_six_axis_subsets_tested=math.comb(n,6),published_cache_cells=len(Q),
        cache_sha256=catalog.metadata['full_cache_sha256'],compatible_literal_placements=placed,
        distinct_root_and_literal_polynomials=len(A),definitions=definitions,coefficient_vectors=A.tolist(),
        complete_library_enumeration=True,undetectable_invalid_words=missing,
        candidate=None,source_energy_decomposition=None,source_energy_cone_exclusion=None,
        different_ANY_representatives_and_larger_or_frustrated_cells_NOT_excluded=True)
    if len(A):
        if not missing:
            # First include the root family, then greedily cover only its residual.
            remaining=np.zeros(len(F),dtype=bool)
            remaining[root_report['invalid_words_undetectable_by_every_compatible_root']]=True
            selected=[i for i,c in enumerate(definitions)if c['kind']=='affine_root']
            while np.any(remaining):
                remaining_words=np.flatnonzero(remaining);energies=F[remaining_words]@A.T
                gains=np.count_nonzero(energies>0,axis=0);best=int(np.argmax(gains))
                if not gains[best]:raise AssertionError('facet coverage and exact common zeros disagree')
                selected.append(best);remaining[remaining_words[energies[:,best]>0]]=False
            total=A[selected].sum(axis=0);g=math.gcd(*map(int,total))or 1
            candidate=chart_for_new_separator(parent)
            candidate.update(coefficients=[int(v)//g for v in total],
                fixed_code_root_and_literal_facet_network=[definitions[i]for i in selected],
                root_and_literal_facet_network_integer_normalization=g,
                coefficient_solver_used=False,uniform_linear_recurrence_proved=False,
                global_minimality_proved=False,global_coefficient_minimality_proved=False)
            candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
            result['candidate']=candidate
        if env is not None:
            import gurobipy as gp
            with gp.Model('complete_root_plus_literal_facet_cone',env=env)as model:
                model.Params.Threads=1;model.Params.TimeLimit=seconds;model.Params.Method=1
                model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
                w=model.addMVar(len(A),lb=0);eq=model.addMConstr(A.T.astype(float),w,'=',np.asarray(parent['coefficients'],dtype=float))
                model.setObjective(w.sum());model.optimize();result['numeric_cone_solver_status']=int(model.Status)
                if model.SolCount:result['source_energy_decomposition']=exact_cone_certificate(A,parent['coefficients'],w.X)
                elif model.Status==gp.GRB.INFEASIBLE:
                    result['source_energy_cone_exclusion']=exact_cone_certificate(A,parent['coefficients'],eq.FarkasDual,dual=True)
    return result


def run(output,moduli,with_literal_facets=False,source=None):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh immutable root-family diagnostic required')
    source_points=[]
    if source is not None:
        from sat_qubo.shared_inverse_leaf import shared_leaf_rank
        data=json.loads(source.read_bytes())
        source_points=[r['candidate']for r in data['records']if r.get('candidate')is not None]
    records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for m in moduli:
            choices=[point for point in source_points if point['modulus']==m]
            if source is not None and not choices:raise ValueError('requested verified source point missing')
            parent=min(choices,key=shared_leaf_rank)if choices else compile_shared_inverse_leaf(m)
            row=analyze(parent,env)
            if with_literal_facets and row['variables']>=6:
                row['six_literal_facet_completion']=literal_facet_completion(row,env)
            records.append(row);atomic_json(output,dict(status='in_progress',records=records))
            print(m,row['complete_root_enumeration']['retained_distinct_nonnegative_root_polynomials'],
                'undetected',len(row['invalid_words_undetectable_by_every_compatible_root']),
                'exact_cone',row['source_energy_decomposition']is not None,
                'exact_dual',row['source_energy_cone_exclusion']is not None,flush=True)
    atomic_json(output,dict(status='finite_complete_affine_root_network_portfolio_complete',records=records,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,
        fixed_zero_code_diagnostic_NOT_general_QUBO_infeasibility=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',default=[13,17,19,37]);p.add_argument('--with-literal-facets',action='store_true')
    p.add_argument('--source',type=Path)
    a=p.parse_args();run(a.output,a.moduli,a.with_literal_facets,a.source)
