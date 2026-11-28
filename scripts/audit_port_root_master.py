"""Replay exact coefficient bounds and LP exclusions without a solver.

MILP negatives without an external certificate remain explicitly unresolved
at this proof layer. Scope is one-coordinate unit-pivot maps of two FIXED
zero teachers, not arbitrary radices, auxiliaries, transversals or widths.
"""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_port_root_master import load_case,master_matrix,replay_box_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay_bounds(case,proof):
    from sympy import Matrix,eye
    n=case['width'];words=tuple(case['selected']);mask=(1<<n)-1;selected=set(words)
    if any(mask^w not in selected for w in selected):raise ValueError('teacher is not antipodal')
    indices=proof['independent_word_indices']
    if len(indices)!=n or len(set(indices))!=n or any(not 0<=i<len(words) for i in indices):raise ValueError('distinct square minor required')
    if tuple(words[i] for i in indices)!=tuple(proof['independent_words']):raise ValueError('independent minor word labels differ')
    S=np.asarray([[2*(w>>i&1)-1 for i in range(n)] for w in words],dtype=np.int64)
    inverse=Matrix(proof['inverse_integer_numerator']);denominator=proof['inverse_denominator']
    if type(denominator) is not int or denominator<=0 or inverse.shape!=(n,n) or inverse*Matrix(S[list(indices)].tolist())!=denominator*eye(n):
        raise ValueError('exact inverse minor identity failed')
    bounds=tuple(sum(abs(int(v)) for v in inverse.row(i))//denominator for i in range(n))
    if bounds!=tuple(proof['integer_absolute_bounds']):raise ValueError('coefficient bound is not derived from the inverse minor')
    return S,bounds


def run(directory,output):
    started=time.monotonic();seen={};records=[];pending=[]
    for path in sorted(list(directory.glob('original*.json'))+list(directory.glob('current*.json'))):
        d=json.loads(path.read_text());reference=ROOT/d['reference']
        if d['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest():raise ValueError('frozen source changed')
        case,_=load_case(reference)
        if case!=d['source_case']:raise ValueError('source decoder or teacher differs from explicit positive proof')
        S,bounds=replay_bounds(case,d['root_coefficient_bound_proof']);tag='original' if path.name.startswith('original') else 'current'
        for r in d['records']:
            key=(tag,r['pivot'])
            if key in seen:raise ValueError('duplicate source/pivot record')
            seen[key]=r['status']
            if r['status']=='exact_LP_root_master_infeasible':
                A,b,lo,hi,*_=master_matrix(case,S,bounds,r['pivot'],d['maximum_counted'])
                replay=replay_box_farkas(A,b,lo,hi,r['exact_proof'])
                records.append(dict(source=tag,pivot=r['pivot'],proof_source=path.as_posix(),**replay))
            else:pending.append(dict(source=tag,pivot=r['pivot'],status=r['status']))
    if set(seen)!={(s,i) for s in ('original','current') for i in range(25)}:raise ValueError('not all50requested pivots returned')
    report=dict(format='cryptoqubo.independent-root-master-replay.v1',status='exact_bounds_and_available_exclusions_replayed',
        exact_LP_exclusions=records,unresolved_at_independent_proof_layer=pending,
        original_all25_pivots_exactly_excluded=all(seen['original',i]=='exact_LP_root_master_infeasible' for i in range(25)),
        current_all25_pivots_exactly_excluded=all(seen['current',i]=='exact_LP_root_master_infeasible' for i in range(25)),
        bounds_assume_no_arbitrary_coefficient_alphabet=True,
        scope='No <=40-port one-coordinate INTEGER unit-pivot rechart of the stated fixed teacher for each certified pivot; NOT a global modular encoding lower bound',
        public_catalog_mutated=False,uniform_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(exact=len(records),pending=pending,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.directory,a.output)
