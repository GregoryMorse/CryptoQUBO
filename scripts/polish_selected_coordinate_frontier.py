"""Bounded maxQ/NNZ/L1 polish of already fully verified coordinate leaves."""
from pathlib import Path
import argparse,copy,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import shared_leaf_rank,inverse_leaf_fingerprint,verify_shared_leaf
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.probe_small_NAE_merge_charts import solve_chart,cube
from scripts.polish_streaming_fixed_leaf import atomic_json


def ranked_seeds(points,modulus,maximum=1):
    if not 1<=maximum<=8:raise ValueError('bounded verified seed portfolio required')
    unique={inverse_leaf_fingerprint(p):p for p in points if p['modulus']==modulus}
    return sorted(unique.values(),key=shared_leaf_rank)[:maximum]


def teacher_words_in_current_frame(seed,verified_zeros):
    """Transport explicitly pre-complement care, never guess a new section."""
    care=seed.get('mapped_source_zero_words',verified_zeros)
    transport=dict(source_field='mapped_source_zero_words',complement_word=0)
    if seed.get('cell_chart_is_before_complement')and 'selected_complement_gauge_word'in seed:
        mask=seed['selected_complement_gauge_word']
        if type(mask)is not int or not 0<=mask<1<<seed['variables']:raise ValueError('invalid saved complement transport')
        field='separator_required_zero_words_before_final_complement'
        before=seed.get(field,care)
        care=sorted({w^mask for w in before})
        transport=dict(source_field=field if field in seed else'mapped_source_zero_words',complement_word=mask)
    if not set(care)<=set(verified_zeros):raise ValueError('teacher care is not in the current seed frame')
    return care,transport


def run(sources,output,moduli,seconds=10,*,maximum_per_modulus=1,teacher_care=False):
    import gurobipy as gp
    if output.exists()or not 3<=seconds<=40:raise ValueError('fresh bounded selected-face polish required')
    points=[r['candidate']for path in sources for r in json.loads(path.read_bytes())['records']if r['candidate']is not None]
    records=[]
    with gp.Env(params={'OutputFlag':0,'ThreadLimit':1})as env:
        for modulus in moduli:
            seeds=ranked_seeds(points,modulus,maximum_per_modulus)
            if not seeds:raise ValueError('requested modulus has no verified seed')
            for seed in seeds:
                vector=verify_shared_leaf(seed);scalar=gray_audit(seed)
                if scalar['all_zero_words']!=vector['all_zero_words']:
                    raise AssertionError('independent seed oracles disagree')
                chart=copy.deepcopy(seed)
                care,transport=(teacher_words_in_current_frame(seed,vector['all_zero_words'])if teacher_care else
                    (vector['all_zero_words'],dict(source_field='verified_complete_zero_set',complement_word=0)))
                if not set(care)<=set(vector['all_zero_words']):raise ValueError('teacher care is not in the current seed frame')
                chart['mapped_source_zero_words']=care
                _,_,X,valid=cube(chart)
                if any(not valid[w]for w in care)or len({int(X[w])for w in care})!=vector['unit_pairs']:
                    raise ValueError('teacher care does not cover every unit pair')
                if 'coordinate_canonicalization'in chart:
                    chart['coefficient_polish_ancestral_canonicalization']=chart.pop('coordinate_canonicalization')
                chart['coefficient_polish_parent_fingerprint']=inverse_leaf_fingerprint(seed)
                chart['coefficient_polish_parent_native_frame']=copy.deepcopy(seed)
                chart['coefficient_polish_teacher_transport']=transport
                result=solve_chart(chart,env,time.monotonic()+seconds,seed=seed,secondary=True,maxQ_seconds=max(1,seconds-2))
                result.update(status='verified_fixed_zero_face_lexicographic_polish_result',verified_seed=seed,
                    required_zero_scope='original_teacher_care'if teacher_care else'all_verified_seed_zeros',
                    strict_improvement=shared_leaf_rank(result['candidate'])<shared_leaf_rank(seed))
                records.append(result)
                atomic_json(output,dict(status='in_progress',records=records))
                print(modulus,result['strict_improvement'],result['candidate']['metrics'],flush=True)
    atomic_json(output,dict(status='finite_selected_coordinate_face_polish_complete',records=records,
        sources_sha256={path.as_posix():hashlib.sha256(path.read_bytes()).hexdigest()for path in sources},
        public_catalog_mutated=False,global_optimality_NOT_claimed=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sources',type=Path,nargs='+',required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--moduli',type=int,nargs='+',required=True)
    p.add_argument('--seconds',type=float,default=10)
    p.add_argument('--maximum-per-modulus',type=int,default=1)
    p.add_argument('--teacher-care',action='store_true')
    a=p.parse_args();run(a.sources,a.output,a.moduli,a.seconds,
        maximum_per_modulus=a.maximum_per_modulus,teacher_care=a.teacher_care)
