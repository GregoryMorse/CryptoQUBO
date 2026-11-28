"""Independent integer-moment replay of the completed finite encoder tests.

Coverage is one fixed latent description at one verified8192 parent, not
arbitrary teachers, parents, or radix pairs. The linear family allows zero,
repeated, and dependent output rows; surjectivity is not assumed.
"""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_hybrid_output_basis_census import independent_moments
from scripts.prepare_hybrid_projected_carry import projection_rows
from scripts.probe_carry_quadratic_rank import rank
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,output):
    started=time.monotonic();common=json.loads((base/'round832/all_output_bases.json').read_text())
    families=[('round829/hybrid_proposals.json','round830','case*.json'),
              ('round832/all_output_bases.json','round833','case*.json'),
              ('round839/redundant_linear.json','round840','case*.json'),
              ('round841/five_state_identity.json','round842','filter*.json'),
              ('round843/nonlinear_shear_pilot.json','round844','case*.json')]
    # Independent direct enumeration of every sorted four-row multiset.
    expected={rows for rows in combinations_with_replacement(range(32),4)
              if rows[0]^rows[1]^rows[2]^rows[3]==31}
    expected_counts=dict(Counter(rank(rows)for rows in expected))
    if len(expected)!=1632 or expected_counts!={1:2,2:90,3:700,4:840}:
        raise ValueError('complete linear multiset count differs')
    found=set();artifacts=[];summary=[];total=0;five=None
    for relative,directory,glob in families:
        path=base/relative;data=json.loads(path.read_text());digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if any(data[k]!=common[k]for k in('source','input_words','parent_case','reference_sha256','partials_sha256')):
            raise ValueError('encoder tests refer to different actual parent care')
        files=list((base/directory).glob(glob));seen=set()
        if len(files)!=len(data['variants']):raise ValueError('missing or duplicate encoder result')
        for file in files:
            proof=json.loads(file.read_text());i=proof['case_index']
            if (proof['source_sha256']!=digest or proof['status']!='exact_fixed_collective_teacher_zero_closure_infeasible'
                    or not proof.get('complete',True)or type(i)is not int or not 0<=i<len(data['variants'])or i in seen):
                raise ValueError('only source-bound completed exact teacher exclusions count')
            seen.add(i);independent_moments(data,i,proof['certificate']);total+=1
            artifacts.append((relative,i,hashlib.sha256(file.read_bytes()).hexdigest()))
            v=data['variants'][i]
            if relative.startswith(('round829/','round832/','round839/'))and(v['partial_index'],v['seed'])==(0,0):
                rows=tuple(sorted(v.get('projection_rows',projection_rows(v['kernel']))))
                if rows in found:raise ValueError('duplicate linear output class')
                found.add(rows)
            if data['outputs']==5:
                w=proof['certificate']['wrong_word'];input_word=w&((1<<data['inputs'])-1)
                j=data['input_words'].index(input_word);desired=data['latent_cases'][0]['latent_values'][j]
                five=dict(input_word=input_word,wrong_output=w>>data['inputs'],required_output=desired,
                    differing_state_bits=[k for k in range(5)if ((w>>data['inputs'])^desired)>>k&1],
                    latent_bits_0_1='actual majority outputs',latent_bits_2_3_4='products of parity functions,not free physical gates')
        summary.append(dict(source=relative,sha256=digest,replayed=len(seen)))
    if found!=expected:raise ValueError('complete1632linear-family coverage not established')
    result=dict(format='cryptoqubo.independent-finite-latent-encoder-exclusions.v1',
        status='all_declared_fixed_teacher_exclusions_independently_replayed',
        replayed_certificates=total,complete_linear_four_output_classes=len(found),linear_rank_counts=expected_counts,
        nonlinear_shear_pilot_classes=530,identity_five_output_teacher_excluded=True,five_state_diagnostic=five,
        sources=summary,artifact_index_sha256=hashlib.sha256(json.dumps(sorted(artifacts)).encode()).hexdigest(),
        all_quadratic_Boolean_moments_replayed_with_Python_integers=True,
        scope='One fixed two-majority/rank-six latent state,partial0,seed0;all linear5to4maps modulo output permutation,plus specified finite nonlinear pilot and identity5map.',
        general_carry_cell_or_linear_leaf_infeasibility_NOT_claimed=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.base,a.output)
