"""Prepare collective projections of an ACTUALLY feasible eight-state carry.

The identity codebook has a freshly checked nonnegative gate polynomial.
Each of28pair-XOR projections counts seven outputs and preserves carry
parity on every actual parent care word. Those proposals are NOT QUBOs.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.profile_composed_next_carry import run as prepare,composed_base_identity
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.compile_conditional_promoted_carry import audit_affine_root_care
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def merge_pair(code,pair,width=8):
    a,b=pair
    if(type(code)is not int or not 0<=code<1<<width or not 0<=a<b<width):raise ValueError('bounded literal output code and distinct pair required')
    kept=tuple(i for i in range(width)if i not in pair)
    return sum((code>>i&1)<<j for j,i in enumerate(kept))+(((code>>a^code>>b)&1)<<len(kept))


def prepare_sources(reference,parent_carry,parent_proof,carry,identity,merges,manifest):
    started=time.monotonic();profile=prepare(reference,parent_carry,parent_proof,identity.with_suffix('.parent-preflight.json'))
    base=profile['source_base'];g=promoted_geometry(base);saved=json.loads(carry.read_text());record=saved['cell_record']
    if(saved['parent_proof_sha256']!=hashlib.sha256(parent_proof.read_bytes()).hexdigest()
            or saved['status']!='verified_composed_root_carry_REQUIRES_compilation'
            or composed_base_identity(saved['parent_base'])!=composed_base_identity(base)
            or record['outputs']!=8 or tuple(record['input_axes'])!=tuple(range(33))):
        raise ValueError('source-bound actual eight-output33-input carry required')
    audit=audit_affine_root_care(tuple(record['integer_cell']['coefficients']),33,8,
        record['nonnegative_affine_root_sum'],record['parity_by_live_pattern'])
    words=g['words'];codes=tuple(audit['zero_output_words_by_live_pattern'][w][0]for w in words);phase=tuple(record['affine_phase'])
    if len(phase)!=34:raise ValueError('complete literal affine carry phase required')
    for i,(word,code)in enumerate(zip(words,codes)):
        bit=(phase[0]+sum(a*(word>>j&1)for j,a in enumerate(phase[1:])))&1
        if bit^(code.bit_count()&1)!=g['carry']>>i&1:raise ValueError('known gate codebook lost exact arithmetic carry')
    header=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=33,input_words=words,
        source=json.loads(parent_proof.read_text())['shared_leaf'],parent_case=base,
        parent_proof_sha256=hashlib.sha256(parent_proof.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        ancestor_reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        all_actual_care_rows_reconstructed_from_parent_proof=True,all_new_outputs_counted=True,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    identity_data=dict(header,outputs=8,identity_positive_control=True,
        variants=[dict(seed=0,kernel=0,phase=phase,output_codes=codes,balance_top_phase=True,
            port_accounting=balance_promoted_top_phase(base,phase,8))],
        known_integer_coefficients=record['integer_cell']['coefficients'],
        known_nonnegative_root_sum=record['nonnegative_affine_root_sum'],fresh_identity_gate_audit=audit)
    atomic_json(identity,identity_data)
    variants=[]
    for pair in combinations(range(8),2):
        proposed=tuple(merge_pair(code,pair)for code in codes)
        if any((a.bit_count()^b.bit_count())%2 for a,b in zip(codes,proposed)):raise ValueError('pair-XOR quotient changed parity')
        variants.append(dict(seed=0,kernel=sum(1<<i for i in pair),merged_pair=pair,phase=phase,output_codes=proposed,
            balance_top_phase=True,port_accounting=balance_promoted_top_phase(base,phase,7)))
    atomic_json(merges,dict(header,outputs=7,identity_positive_control=False,variants=variants,
        candidate_family='All28single pair-XOR merges of this actual8output teacher;not all7output teachers',
        candidate_QUBO_feasibility_NOT_assumed=True))
    directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    jobs=[dict(name='identity_positive_control',threads=1,args=['scripts/filter_projected_teacher_zero_closure.py',
        '--source',identity.as_posix(),'--case-index','0','--output',(directory/'identity_filter.json').as_posix(),
        '--seconds','45','--maximum-wrong-words','128'])]
    jobs.extend(dict(name=f'actual_pair_merge{i}',threads=1,args=['scripts/filter_projected_teacher_zero_closure.py',
        '--source',merges.as_posix(),'--case-index',str(i),'--output',(directory/f'case{i}.json').as_posix(),'--seconds','45'])for i in range(28))
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=jobs))
    result=dict(status='actual_identity_and28parity_preserving_pair_merges_prepared',inputs=33,care_rows=len(words),
        identity_outputs=8,identity_ports=57,candidate_outputs=7,candidate_ports=56,
        identity_polynomial_and_global_nonnegative_component_proof_freshly_checked=True,
        identity_source_sha256=hashlib.sha256(identity.read_bytes()).hexdigest(),merges_source_sha256=hashlib.sha256(merges.read_bytes()).hexdigest(),
        seconds=time.monotonic()-started)
    atomic_json(identity.parent/'preparation.json',result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','parent-carry','parent-proof','carry','identity','merges','manifest'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();prepare_sources(a.reference,a.parent_carry,a.parent_proof,a.carry,a.identity,a.merges,a.manifest)
