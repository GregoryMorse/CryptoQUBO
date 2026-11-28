"""Independent literal monomial replay of a global native LP cut history."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.audit_full_native_coefficients import design
from scripts.polish_streaming_fixed_leaf import atomic_json


def verify(data,zeros,P,n):
    words=data['invalid_words'];index={w:i for i,w in enumerate(words)};zero_set=set(zeros)
    if (not 1<=n<=40 or not 1<=len(zeros)<=2048 or len(words)>65536 or len(index)!=len(words)
            or any(type(w)is not int or not 0<=w<1<<n or w in zero_set for w in words)):
        raise ValueError('literal bounded disjoint domains required')
    F=design(words,n);Z=design(zeros,n);parent=F@np.asarray(P,dtype=np.int64)
    known=set(data['inherited_invalid_words']);events=[]
    for e in data['global_counterexamples']:events.append((e['iteration'],'global',e))
    for e in data['retained_radius_two_counterexamples']:events.append((e['iteration'],'radius2',e))
    events.sort(key=lambda e:e[0])
    if len(events)>256 or len({e[0]for e in events})!=len(events)or not known<=set(words):
        raise ValueError('bounded monotone master iterations required')
    counts=dict(global_witnesses=0,radius_two_witnesses=0,primal_vectors=0);distances=[]
    def check_point(numerator,D,active):
        if (len(numerator)!=n*(n+1)//2+1 or any(type(v)is not int for v in numerator)
                or type(D)is not int or not 1<=D<=10**9 or sum(map(abs,numerator))>=1<<60):
            raise ValueError('literal exact rational native point required')
        q=np.asarray(numerator,dtype=np.int64)
        if np.any(Z@q)or np.any(F[[index[w]for w in active]]@q<D):
            raise ValueError('submitted point lost a required zero or earlier cut')
        return F@q
    for iteration,kind,e in events:
        D=e['denominator'];energy=check_point(e['numerator_coefficients'],D,known);counts['primal_vectors']+=1
        witnesses=[e]if kind=='global'else e['words']
        for witness in witnesses:
            word=witness['word']
            if word in known or word not in index or int(energy[index[word]])!=witness['energy_numerator']or energy[index[word]]>=D:
                raise ValueError('new exact counterexample is malformed or not violated')
            distance=min((word^z).bit_count()for z in zeros)
            if kind=='global':
                if parent[index[word]]<1 or int(parent[index[word]])!=witness['parent_energy']or distance<3:
                    raise ValueError('global counterexample lies in parent/local care or has changed energy')
                counts['global_witnesses']+=1;distances.append(distance)
            else:
                if not 1<=distance<=2:raise ValueError('radius-two witness has another distance')
                counts['radius_two_witnesses']+=1
            known.add(word)
    if known!=set(words):raise ValueError('unaccounted or lost master constraints')
    if data.get('exact_finite_LP_start'):
        start=data['exact_finite_LP_start'];active=data.get('exact_finite_LP_start_words',data['inherited_invalid_words'])
        check_point(start['numerator_coefficients'],start['denominator'],active)
    if data.get('numerator_coefficients'):
        active=data['point_invalid_words']if data.get('last_point_has_pending_cuts')else known
        check_point(data['numerator_coefficients'],data['denominator'],active)
    return dict(**counts,retained_words=len(words),global_minimum_Hamming_distances=distances,
                all_recorded_rational_zeros_and_predecessor_inequalities_exact=True,
                all_recorded_counterexamples_replayed_by_literal_monomials=True,
                no_Gurobi_or_producer_flip_energy_routine_used=True,
                final_point_has_pending_new_constraints=data.get('last_point_has_pending_cuts'),
                global_positivity_NOT_proved=True)


def run(source,kernel,parent,output):
    began=time.monotonic();raw=source.read_bytes();d=json.loads(raw);k=json.loads(kernel.read_text());p=json.loads(parent.read_text())
    if output.exists()or d['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or d['source_sha256']['parent']!=hashlib.sha256(parent.read_bytes()).hexdigest():
        raise ValueError('fresh source-bound global master audit required')
    report=verify(d,k['complete_good_zero_words'],p['parent_coefficients'],k['core_variables'])
    report.update(status='global_native_rational_cut_history_independently_verified',source_sha256=hashlib.sha256(raw).hexdigest(),
                  seconds=time.monotonic()-began,catalog_mutated=False)
    atomic_json(output,report);print(report['status'],report['global_witnesses'],report['radius_two_witnesses'],report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','kernel','parent','output'):p.add_argument('--'+name,type=Path,required=True)
    v=p.parse_args();run(v.source,v.kernel,v.parent,v.output)
