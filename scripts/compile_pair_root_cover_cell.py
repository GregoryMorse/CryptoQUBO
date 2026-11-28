"""Try a globally nonnegative one-output relation using existing-state reuse.

For Boolean U,V,z,the integer root penalty for U+V-z vanishes precisely
when AND(U,V)<=z<=OR(U,V). A valid atom fixes z where U=V and is indifferent
otherwise. Covering every actual care row gives a real one-output cell.
Roots may reuse the six RETAINED current outputs,not only old input bits.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.prepare_hybrid_projected_carry import substitute_form
from scripts.verify_collective_release_rechart import verify_record
from compiler.integer_gate_roots import compose_gate_roots
from compiler.affine_root_qubo import adjacent_root_penalty,affine_count_gate_penalty
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import verify_common_half


def pair_cover(U,V,target,universe):
    equal=universe^(U^V)
    return equal if not equal&(U^target)else 0


def primitive_quality(c,row):
    values=(*row,-1);absolute=sorted(map(abs,values),reverse=True);diagonal=[c*a+a*(a-1)//2 for a in values];constant=c*(c-1)//2
    peak=max(abs(constant),*(abs(v)for v in diagonal),absolute[0]*absolute[1])
    active=sum(v!=0 for v in values);nnz=sum(v!=0 for v in diagonal)+active*(active-1)//2+int(constant!=0)
    L1=sum(map(abs,diagonal))+abs(constant)+(sum(absolute)**2-sum(v*v for v in values))//2
    return peak,nnz,L1


def run(reference,old_reference,geometry,census,parent_carry,parent_proof,actual_carry,source,index,output):
    started=time.monotonic();fresh=prepare(reference,parent_carry,parent_proof,output.with_suffix('.parent-preflight.json'))
    base=fresh['source_base'];g=promoted_geometry(base);data=json.loads(source.read_text());actual=json.loads(actual_carry.read_text())
    record,teacher,target=care_geometry(data,index);parent=json.loads(parent_carry.read_text())
    if(data['inputs']!=33 or data['outputs']!=7 or record['xor_output_axis']!=6 or actual['outputs']!=8
            or data['carry_sha256']!=hashlib.sha256(actual_carry.read_bytes()).hexdigest()
            or composed_base_identity(data['parent_case'])!=composed_base_identity(base)
            or tuple(data['input_words'])!=g['words']):raise ValueError('actual source-bound seven-output coordinate proposal required')
    pair=tuple(i for i in range(8)if record['kernel']>>i&1);kept=tuple(i for i in range(8)if i not in pair)
    if len(pair)!=2:raise ValueError('two-output merge required')
    codes=record['output_codes'];prefix_words=tuple(w+((c&63)<<33)for w,c in zip(g['words'],codes));labels=tuple(c>>6&1 for c in codes)
    prefix=39;width=40;universe=(1<<len(codes))-1;Z=sum(v<<i for i,v in enumerate(labels))
    retained=[actual['cells'][i]for i in kept];qret=[0]*(prefix*(prefix+1)//2+1)
    for j,cell in enumerate(retained):qret=[a+b for a,b in zip(qret,affine_count_gate_penalty(cell['forms'],33+j,prefix))]
    checked=audit_affine_root_care(qret,33,6,retained,tuple((w,(c&63).bit_count()%2)for w,c in zip(g['words'],codes)))
    if any(checked['zero_output_words_by_live_pattern'][w]!=(c&63,)for w,c in zip(g['words'],codes)):
        raise ValueError('retained current outputs differ from proposed codebook')
    ref=json.loads(reference.read_text());old=json.loads(old_reference.read_text());chart=json.loads(geometry.read_text());oldroots=json.loads(census.read_text())
    if(oldroots['reference_sha256']!=hashlib.sha256(old_reference.read_bytes()).hexdigest()or oldroots['case']!=old['case']or chart['source_case']!=old['case']):
        raise ValueError('matching exact ancestor root transport required')
    matches=[r for r in chart['cases']if r['case']==ref['case']]
    if len(matches)!=1:raise ValueError('unique reviewed affine transport required')
    ccase=matches[0];raw=ccase['pre_gauge_record'];d=raw['derivations'][0]
    verify_record(old['case'],d['forms'],raw);verify_common_half(raw['case'],ccase['case'],ccase['common_half_gauge_phase'])
    inverse=inverse_expressions(25,d);forms=[]
    for form in oldroots['root_functions']:
        c,row=substitute_form(form,inverse);forms.append((c,(*row,*([0]*(prefix-25)))))
    forms.extend((0,tuple(int(i==j)for i in range(prefix)))for j in range(prefix))
    for j,cell in enumerate(parent['cells']):forms.extend(compose_gate_roots(cell['kind'],cell['forms'],26+j,prefix))
    for j,cell in enumerate(retained):forms.extend(compose_gate_roots(cell['kind'],cell['forms'],33+j,prefix))
    roots={0:(0,(0,)*prefix)}
    for c,row in forms:
        support=[(i,a)for i,a in enumerate(row)if a];values=[c+sum(a*(w>>i&1)for i,a in support)for w in prefix_words]
        if any(v not in(0,1)for v in values):raise ValueError('reused affine root is not Boolean on the full retained-gate care')
        value=sum(v<<i for i,v in enumerate(values));form=(c,tuple(row))
        if universe^value<value:value^=universe;form=(1-c,tuple(-a for a in row))
        quality=lambda f:sum(abs(v)for v in(f[0],*f[1]))
        if value not in roots or quality(form)<quality(roots[value]):roots[value]=form
    items=sorted(roots.items())
    if len(items)>512:raise ValueError('finite512root cell-library guard exceeded')
    atoms={};covered=0;tested=0
    for i,j in combinations_with_replacement(range(len(items)),2):
        for a,b in((0,0),(0,1),(1,0),(1,1)):
            tested+=1;U=items[i][0]^(universe if a else 0);V=items[j][0]^(universe if b else 0)
            cover=pair_cover(U,V,Z,universe)
            if not cover:continue
            c,A=items[i][1];d,B=items[j][1]
            if a:c,A=1-c,tuple(-v for v in A)
            if b:d,B=1-d,tuple(-v for v in B)
            row=tuple(x+y for x,y in zip(A,B));constant=c+d;quality=primitive_quality(constant,row)
            candidate=dict(constant=constant,coefficients=(*row,-1),coverage=cover,root_indices=(i,j),literal_phases=(a,b),quality=quality)
            if cover not in atoms or quality<atoms[cover]['quality']:atoms[cover]=candidate
            covered|=cover
    report=dict(format='cryptoqubo.existing-state-pair-root-cover-cell.v1',status='finite_known_pair_root_library_does_not_cover_all_care',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),case_index=index,actual_carry_sha256=hashlib.sha256(actual_carry.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),root_count=len(items),pair_literal_choices_tested=tested,
        distinct_valid_atom_coverages=len(atoms),covered_care_rows=covered.bit_count(),total_care_rows=len(codes),
        uncovered_care_indices=[i for i in range(len(codes))if not covered>>i&1],
        root_functions=items,prefix_words=prefix_words,target_output_column=Z,
        retained_outputs_reused_without_new_states=6,retained_root_sum_certificate=checked['integer_affine_root_sum_certificate'],
        arbitrary_roots_or_general_QUBO_infeasibility_NOT_claimed=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    if covered==universe:
        remaining=universe;chosen=[];choices=list(atoms.values())
        while remaining:
            atom=min(choices,key=lambda a:(-(a['coverage']&remaining).bit_count(),a['quality']))
            if not atom['coverage']&remaining:raise ValueError('cover union and greedy witness disagree')
            chosen.append(atom);remaining&=~atom['coverage']
            if len(chosen)>128:raise ValueError('finite128atom proof-size guard reached')
        terms=[];q=[0]*(width*(width+1)//2+1)
        for j,cell in enumerate(retained):
            c=sum(v[0]for v in cell['forms']);row=[0]*width
            for _,values in cell['forms']:
                for i,a in enumerate(values):row[i]+=a
            row[33+j]=-2;terms.append(dict(constant=c,coefficients=row))
        terms.extend({k:atom[k]for k in('constant','coefficients')}for atom in chosen)
        for term in terms:q=[a+b for a,b in zip(q,adjacent_root_penalty(term['constant'],term['coefficients']))]
        oracle=CareOutputOracle(data,index);E=oracle.energies(q,integer=True)
        if (E-oracle.rhs<0).any()or any(E[i,c]for i,c in enumerate(codes)):raise ValueError('root cover failed complete exact care/output energy audit')
        report.update(status='verified_globally_nonnegative_seven_output_root_cover_REQUIRES_compilation',selected_pair_atoms=chosen,
            globally_nonnegative_integer_root_terms=terms,integer_cell=dict(coefficients=q,maxQ=max(map(abs,q)),NNZ=sum(v!=0 for v in q),L1=sum(map(abs,q))),
            all262144care_output_assignments_checked=True,
            cell_record=dict(source=data['source'],input_axes=tuple(range(33)),outputs=7,affine_phase=record['phase'],
                integer_cell=dict(coefficients=q),nonnegative_integer_root_terms=terms,balance_top_phase=True,parity_by_live_pattern=tuple(target.items())),
            proposed_disjoint_ports=56,parent_penalty_multiplier=1)
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print({k:report.get(k)for k in('status','root_count','distinct_valid_atom_coverages','covered_care_rows','total_care_rows','seconds')},flush=True)
    if covered==universe:print(dict(selected_atoms=len(chosen),maxQ=report['integer_cell']['maxQ']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','old-reference','geometry','census','parent-carry','parent-proof','actual-carry','source','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,required=True);a=p.parse_args()
    run(a.reference,a.old_reference,a.geometry,a.census,a.parent_carry,a.parent_proof,a.actual_carry,a.source,a.case_index,a.output)
