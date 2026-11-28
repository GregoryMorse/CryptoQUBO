"""Exact distinction between GF2 phase equivalence and reusable integer charts."""
from pathlib import Path
from itertools import combinations
import argparse,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_all_retained_count import load_case,sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,output):
    args=(base/'round902/atoms7.json',base/'round970/root_problem.npz',base/'round948/carry8.json',base/'round1025/enriched_costs.npz',base/'round1026/mip.json')
    pub,A,N,minor,pforms,pold,_=load_case(*args,teacher='published');tech,_,_,_,tforms,told,_=load_case(*args,teacher='technology')
    difference=pold^told;phase=N@difference[minor]%2
    if not np.array_equal(A@phase%2,difference):raise ValueError('technology classes are not the same free-phase output cosets')
    states=[];different=[]
    for j in range(len(pforms)):
        delta=told[:,j]-pold[:,j];beta=N@delta[minor];same=np.array_equal(A@beta,delta)
        if not same:different.append(j)
        states.append(dict(state=j,changed_care_rows=int(difference[:,j].sum()),GF2_phase_support=np.flatnonzero(phase[:,j]).tolist(),
            exact_integer_affine_difference=same,integer_affine_difference_coefficients=list(map(int,beta))if same else None))
    witness=[];paths=[base/'round1049/mask96.npz',base/'round1049/mask9.npz',*sorted((base/'round1051').glob('*/*.npz'))]
    for path in paths:
        with np.load(path,allow_pickle=False)as f:
            meta=json.loads(str(f['metadata']));B=f['Bfull'][:,f['active_columns']];M=f['inverse_numerator'];D=int(f['denominator']);rows=f['count_minor'];retained=meta['retained_teacher_indices']
            if not np.array_equal(f['teacher_forms'],tforms):raise ValueError('legacy model was not the technology teacher')
            if not np.array_equal(M@B[rows],D*np.eye(len(M),dtype=np.int64)):raise ValueError('legacy inverse not exact')
            fit=M@pold[rows][:,retained];residual=D*pold[:,retained]-B@fit;hits=np.argwhere(residual!=0)
            if not len(hits):raise ValueError('legacy/public retained-span difference claim failed')
            i,j=map(int,hits[0]);witness.append(dict(removed_mask=meta['removed_mask'],model_sha256=sha(path),
                retained_state=retained[j],care_row=i,residual_numerator=int(residual[i,j]),minor_denominator=D,
                exact_minorrow_fit_contradicted_on_another_row=True))
    if len(witness)!=28 or len({v['removed_mask']for v in witness})!=28:raise ValueError('all28legacy pair charts not covered')
    cases=[]
    for i,j in combinations(range(len(pforms)),2):
        mask=(1<<i)|(1<<j);axes=[a for a in different if not(mask>>a&1)];alltech=sum(1<<a for a in axes)
        for subset in range(1<<len(axes)):
            chart=sum(1<<a for k,a in enumerate(axes)if subset>>k&1)
            cases.append(dict(removed_mask=mask,teacher_chart=chart,already_checked_endpoint=chart in(0,alltech)))
    fresh=[c for c in cases if not c['already_checked_endpoint']]
    fresh.sort(key=lambda c:(c['removed_mask']not in(24,72,80),c['removed_mask'],c['teacher_chart']))
    result=dict(format='cryptoqubo.retained-teacher-chart-audit.v1',status='GF2_class_substitution_changes_reusable_real_affine_geometry_verified',
        published_teacher_forms_sha256=pub['retained_teacher_forms_sha256'],technology_teacher_forms_sha256=tech['retained_teacher_forms_sha256'],
        state_comparison=states,states_not_related_by_integer_affine_difference=different,
        all28legacy_retained_real_spans_differ_witnesses=witness,effective_two_representative_teacher_charts=1<<len(different),
        unique_pair_chart_templates=len(cases),unchecked_pair_chart_templates=len(fresh),fresh_cases=fresh,
        exact_gauge_pruning='If u_new=u_old+A*beta with literal integer beta,any integer count inAand retainedu is transported by subtracting beta-times-the-oldcountcoefficient. The carry parity changes only by an allowed parent-affine phase. Removed-output representative choices also disappear modulo free phase. This preserves feasibility/variables,NOTmaxQorNNZ.',
        previous_negatives_still_valid_ON_technology_teacher_ONLY=True,public_catalog_certificates_NOT_invalidated=True,
        scope='Two known count representatives perstate,not all possible nonlinear coordinate systems.',public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print({k:result[k]for k in('status','states_not_related_by_integer_affine_difference','unique_pair_chart_templates','unchecked_pair_chart_templates')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.base,a.output)
