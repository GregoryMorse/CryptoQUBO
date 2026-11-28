"""Independent Boolean-moment replay and complete840-class coverage audit."""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.synthesize_projected_rank_carry_cells import care_geometry
from scripts.prepare_hybrid_projected_carry import projection_rows,parity_preserving_output_bases
from scripts.polish_streaming_fixed_leaf import atomic_json


def independent_moments(data,index,certificate):
    _,teacher,target=care_geometry(data,index);inputs=data['inputs'];width=inputs+data['outputs']
    word=certificate['wrong_word'];D=certificate['positive_wrong_weight'];zeroes=certificate['zero_word_weights']
    if (type(word)is not int or not 0<=word<1<<width or type(D)is not int or D<=0
            or word&((1<<inputs)-1)not in target or (word>>inputs).bit_count()%2==target[word&((1<<inputs)-1)]
            or len({w for w,a in zeroes})!=len(zeroes)
            or any(w not in teacher or type(a)is not int for w,a in zeroes)):
        raise ValueError('incorrect domain or zero/strict-wrong labels')
    points=[(word,-D),*zeroes]
    # Different implementation from the producer:direct weighted Boolean
    # monomials,not feature_word(),matrix multiplication,or modular ranks.
    masks=[0,*(1<<i for i in range(width)),*((1<<i)|(1<<j)for i in range(width)for j in range(i+1,width))]
    if any(sum(a for w,a in points if w&mask==mask)for mask in masks):
        raise ValueError('independent integer Boolean moments do not cancel')
    return len(masks)


def run(earlier_source,earlier_results,full_source,full_results,output):
    started=time.monotonic();old=json.loads(earlier_source.read_text());full=json.loads(full_source.read_text())
    if (not full['all_parity_preserving_linear_output_bases_up_to_permutation']
            or any(old[k]!=full[k]for k in('reference_sha256','partials_sha256','parent_case','input_words','source'))):
        raise ValueError('same verified parent and latent-state snapshots required')
    expected={tuple(sorted(rows))for _,rows in parity_preserving_output_bases()};classes=set();artifacts=[];count=0
    for path,data,directory in((earlier_source,old,earlier_results),(full_source,full,full_results)):
        digest=hashlib.sha256(path.read_bytes()).hexdigest();files=list(directory.glob('case*.json'))
        if len(files)!=len(data['variants']):raise ValueError('missing or duplicate result files')
        seen=set()
        for file in files:
            proof=json.loads(file.read_text());i=proof['case_index']
            if (proof['source_sha256']!=digest or proof['status']!='exact_fixed_collective_teacher_zero_closure_infeasible'
                    or type(i)is not int or not 0<=i<len(data['variants'])or i in seen):
                raise ValueError('incomplete or differently bound exact negative result')
            seen.add(i);independent_moments(data,i,proof['certificate']);count+=1
            artifacts.append((path.name,i,hashlib.sha256(file.read_bytes()).hexdigest()))
            v=data['variants'][i]
            if(v['partial_index'],v['seed'])!=(0,0):continue
            rows=tuple(v.get('projection_rows',projection_rows(v['kernel'])));canonical=tuple(sorted(rows))
            if canonical in classes:raise ValueError('duplicate output-basis class in claimed coverage')
            classes.add(canonical)
            if data is old:
                common=full['latent_cases'][0];codes=v['output_codes'];permutation=tuple(rows.index(r)for r in canonical)
                for latent,code in zip(common['latent_values'],codes):
                    expected_code=sum(((latent&r).bit_count()&1)<<j for j,r in enumerate(canonical))
                    permuted=sum((code>>axis&1)<<j for j,axis in enumerate(permutation))
                    if expected_code!=permuted:raise ValueError('old exclusion is not the same function up to output permutation')
    if classes!=expected or len(classes)!=840:raise ValueError('complete840-class coverage not established')
    result=dict(format='cryptoqubo.independent-complete-hybrid-output-basis-exclusion.v1',
        status='all840_fixed_latent_linear_output_bases_exactly_excluded',replayed_certificates=count,
        exact_output_basis_classes=len(classes),additional_other_partial_teacher_exclusions=count-len(classes),
        finite_family='First two-majority/rank-six hybrid state,partial0,factorization seed0;all parity-preserving surjective linear5to4maps modulo output permutations',
        all_quad_Boolean_moments_replayed_with_Python_integers=True,earlier_source_sha256=hashlib.sha256(earlier_source.read_bytes()).hexdigest(),
        full_source_sha256=hashlib.sha256(full_source.read_bytes()).hexdigest(),
        artifact_index_sha256=hashlib.sha256(json.dumps(sorted(artifacts)).encode()).hexdigest(),
        arbitrary_nonlinear_compressions_or_other_latent_choices_NOT_excluded=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('earlier-source','earlier-results','full-source','full-results','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.earlier_source,a.earlier_results,a.full_source,a.full_results,a.output)
