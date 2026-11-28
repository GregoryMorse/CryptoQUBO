"""Extend a verified fixed latent state to redundant linear output maps.

Four exposed outputs need not be independent. This enumerates ALL sorted
four-row multisets over GF2^5 whose XOR is31 and rank is1,2,or3. Arithmetic
carry parity is replayed,not inferred from a source verification flag.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_carry_quadratic_rank import rank
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.prepare_hybrid_projected_carry import projection_rows
from compiler.parity_state_coordinates import apply_five_state_shear,five_state_shears,canonical_four_output_truth
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def redundant_linear_maps():
    answer=[];counts=Counter()
    for a,b,c in combinations_with_replacement(range(32),3):
        d=31^a^b^c
        if not c<=d<32:continue
        rows=(a,b,c,d);r=rank(rows)
        if r==4:continue
        null=tuple(h for h in range(1,32)if all((h&v).bit_count()%2==0 for v in rows))
        if not 1<=r<=3 or len(null)!=(1<<(5-r))-1 or any(h.bit_count()%2 for h in null):
            raise ValueError('redundant map rank/kernel/parity audit failed')
        answer.append(dict(rows=rows,rank=r,kernel_words=null));counts[r]+=1
    if counts!=Counter({1:2,2:90,3:700}):raise ValueError('complete792-class encoder count differs')
    return tuple(answer)


def nonlinear_shear_maps():
    """Finite nonlinear pilot,not all nonlinear maps or all bases per shear."""
    seen=set();answer=[];linear_skipped=0
    for shear in five_state_shears():
        for kernel in range(1,32):
            if kernel.bit_count()%2:continue
            rows=projection_rows(kernel)
            transformed=tuple(apply_five_state_shear(v,shear)for v in range(32))
            codes=tuple(sum(((v&r).bit_count()&1)<<i for i,r in enumerate(rows))for v in transformed)
            if len(set(codes))!=16 or any((code.bit_count()^v.bit_count())%2 for v,code in enumerate(codes)):
                raise ValueError('nonlinear codebook lost surjectivity or carry parity')
            direction=sum(1<<i for i in shear['flipped_axes'])
            if kernel==direction:linear_skipped+=1;continue
            key=canonical_four_output_truth(codes)
            if key in seen:continue
            seen.add(key);answer.append(dict(rows=rows,rank=4,kernel_words=(kernel,),latent_shear=shear,
                canonical_output_truth=key,encoder_kind='nonlinear-parity-preserving-shear'))
    if linear_skipped!=40 or not answer:raise ValueError('finite shear-pilot accounting differs')
    return tuple(answer)


def validate_source(data,reference,reference_digest):
    case=reference['case']
    if (reference['status']!='complete_integer_leaf_independently_verified'or data['reference_sha256']!=reference_digest
            or data['parent_case']!=case or data['source']!=reference['shared_leaf']
            or data['inputs']!=26 or data['outputs']!=4 or case['modulus']!=8192 or case['width']!=25
            or len(data['latent_cases'])!=1):raise ValueError('explicit verified25-state8192 latent source required')
    words=data['input_words'];common=data['latent_cases'][0];values=common['latent_values'];phase=common['phase']
    if (len(words)!=1024 or len(set(words))!=1024 or len(values)!=len(words)or len(phase)!=27
            or set(words)!={w|(u<<25)for w in case['selected']for u in(0,1)}
            or any(type(v)is not int or not 0<=v<32 for v in values)
            or any(type(v)is not int or v not in(0,1)for v in phase)):
        raise ValueError('complete actual care inputs,latent values,and affine phase required')
    H=case['modulus']//8;m=case['modulus']
    for word,value in zip(words,values):
        old=word&((1<<25)-1);u=word>>25
        x=case['left_offset']+sum(v*(old>>i&1)for i,v in enumerate(case['left_weights']))-H*u
        y=case['right_offset']+sum(v*(old>>i&1)for i,v in enumerate(case['right_weights']))+H*u
        if x*y%m!=1:raise ValueError('source word is not an actual inverse-prefix input')
        actual=((x*y-1)//m)&1;affine=(phase[0]+sum(v*(word>>i&1)for i,v in enumerate(phase[1:])))&1
        if actual!=affine^(value.bit_count()&1):raise ValueError('latent parity lost the actual lifted carry')
    return common


def prepare(source,reference,output,manifest,*,batch_size=8,family='redundant-linear'):
    if not 1<=batch_size<=16:raise ValueError('bounded batch size1..16required')
    started=time.monotonic()
    data=json.loads(source.read_text());ref=json.loads(reference.read_text());digest=hashlib.sha256(reference.read_bytes()).hexdigest()
    validate_source(data,ref,digest)
    if family not in('redundant-linear','nonlinear-shear','identity-five'):raise ValueError('explicit finite encoder family required')
    outputs=5 if family=='identity-five'else 4
    maps=(redundant_linear_maps()if family=='redundant-linear'else nonlinear_shear_maps()if family=='nonlinear-shear'else
        (dict(rows=(1,2,4,8,16),rank=5,kernel_words=()),))
    variants=[]
    for v in maps:
        record=dict(seed=0,partial_index=0,latent_case_index=0,kernel=(v['kernel_words']or(0,))[0],kernel_words=v['kernel_words'],
            projection_rows=v['rows'],output_map_rank=v['rank'],balance_top_phase=True)
        record.update({k:v[k]for k in('latent_shear','canonical_output_truth','encoder_kind')if k in v})
        variants.append(record)
    common=dict(data['latent_cases'][0]);common['port_accounting']=balance_promoted_top_phase(data['parent_case'],tuple(common['phase']),outputs)
    result=dict(data,variants=variants,latent_cases=[common],outputs=outputs,
        format='cryptoqubo.extended-latent-carry-proposals.v1'if outputs==5 else data['format'],
        all_parity_preserving_linear_output_bases_up_to_permutation=False,
        all_rank_deficient_parity_preserving_linear_output_maps_up_to_permutation=family=='redundant-linear',
        nonlinear_shear_pilot=family=='nonlinear-shear',all_nonlinear_encoders_NOT_enumerated=True,
        all_four_nonlinear_outputs_counted=outputs==4,all_new_outputs_counted=True,counted_new_outputs=outputs,
        extension_kind=family,excluded_previously_tested_output_bases=0,
        extension_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),output_map_rank_counts=dict(Counter(v['rank']for v in maps)),
        source_carry_parity_replayed_on_all1024_actual_inputs=True,
        redundant_coordinates_are_NOT_assumed_feasible=True,seconds=time.monotonic()-started)
    atomic_json(output,result);directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    jobs=[]
    for start in range(0,len(variants),batch_size):
        indices=tuple(range(start,min(start+batch_size,len(variants))))
        jobs.append(dict(name=f'redundant_encoder_batch{start}',threads=1,args=[
            'scripts/filter_projected_teacher_zero_closure.py','--source',output.as_posix(),
            '--case-indices',','.join(map(str,indices)),'--output-directory',directory.as_posix(),'--seconds','30']))
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=jobs))
    print(dict(encoders=len(variants),rank_counts=dict(Counter(v['rank']for v in maps)),batches=len(jobs)),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','reference','output','manifest'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--batch-size',type=int,default=8);p.add_argument('--family',choices=('redundant-linear','nonlinear-shear','identity-five'),default='redundant-linear');a=p.parse_args()
    if not 1<=a.batch_size<=16:p.error('bounded batch size1..16required')
    prepare(a.source,a.reference,a.output,a.manifest,batch_size=a.batch_size,family=a.family)
