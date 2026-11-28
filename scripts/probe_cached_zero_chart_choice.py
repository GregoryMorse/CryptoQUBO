"""Feasibility-preserving cached-zero chart changes before coefficient polish.

Every chosen row is an ACTUAL zero of the verified integer source. Enumerate
the small Cartesian product of its ambiguous semantic groups. This can change
the required zero-row span without changing radices,variable count,auxiliaries,
or unbounded feasibility. No temporary catalog or guessed witness is used.
"""
from pathlib import Path
from itertools import product
from math import prod
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import side_residues,features,polish,separate,score,atomic_json
from scripts.probe_collective_rechart_teacher import exact_zero_parameterization


def cached_choices(entry,modulus):
    L,R=entry[2:4];left,right=side_residues(L,modulus),side_residues(R,modulus);groups={}
    for a,b,c in entry[5]:
        if c:raise ValueError('fixed-product zero expected')
        pair=(int(left[a]),int(right[b]));groups.setdefault(pair,set()).add(int(a)|(int(b)<<len(L)))
    pairs=sorted(groups);choices=[sorted(groups[p],key=lambda w:(w.bit_count(),w)) for p in pairs]
    if prod(map(len,choices))>256:raise ValueError('small256choice cached-zero grammar only')
    return pairs,list(product(*choices)),[p for p,c in zip(pairs,choices) if len(c)>1]


def run(catalog,modulus,index,output,*,seconds=20):
    started=time.monotonic();entry=load_modular_cache(catalog)[modulus,1,False];pairs,charts,ambiguous=cached_choices(entry,modulus)
    if not 0<=index<len(charts):raise ValueError('actual cached witness chart required')
    selected=sorted(charts[index]);n=entry[0]+entry[1];_,Z=features(selected,n);_,summary,proof=exact_zero_parameterization(Z)
    L,R=entry[2:4];left,right=side_residues(L,modulus),side_residues(R,modulus);source=tuple(entry[6])
    bad,audit=separate(source,left,right,modulus,1,exact=True)
    if bad or audit['status']!='verified' or np.any(Z.astype(np.int64)@np.asarray(source,dtype=np.int64)):raise ValueError('source global feasibility or cached chosen zeros invalid')
    data=dict(format='cryptoqubo.catalog-zero-lattice-profile.v1',status='cached_integer_leaf_and_full_rational_zero_kernel_verified',
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),modulus=modulus,k=1,left_basis=L,right_basis=R,variables=n,auxiliary_bits=0,
        baseline_score=score(source),selected_words=selected,source_coefficients=source,source_integer_cube_audit=audit,source_actual_boolean_assignments=1<<n,
        exact_zero_parameterization=summary,exact_zero_kernel_proof=proof,physical_coefficient_shift=[0]*len(source),
        already_disjoint_ports_NOT_the_high_orbit_COPY_adapter=True,cached_zero_chart_index=index,cached_zero_charts=len(charts),
        ambiguous_cached_semantic_pairs=ambiguous,selected_chart_complement_closed={w^((1<<n)-1) for w in selected}==set(selected),
        every_selected_word_is_actual_cached_integer_zero=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    profile_path=output.with_name(output.stem+'.profile.json');atomic_json(profile_path,data)
    temporary=list(entry);mask=(1<<entry[0])-1;temporary[5]=tuple((w&mask,w>>entry[0],0) for w in selected)
    result=polish(modulus,1,tuple(temporary),output,timeout=seconds,threads=1,lp_only=True)
    result.update(cached_zero_chart_index=index,source_profile=profile_path.as_posix(),selected_chart_complement_closed=data['selected_chart_complement_closed'],
        exact_zero_row_rank=summary['exact_zero_rank'],all_cached_choices_count=len(charts),source_catalog_sha256=data['catalog_sha256'])
    atomic_json(output,result);print(dict(modulus=modulus,chart=index,rank=summary['exact_zero_rank'],complement_closed=data['selected_chart_complement_closed'],
        score=result['score'],LP_radii=[max(map(abs,a['continuous_coefficients'])) for a in result['attempts'] if a.get('continuous_coefficients')],seconds=time.monotonic()-started),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--catalog',type=Path,required=True);p.add_argument('--modulus',type=int,required=True);p.add_argument('--index',type=int,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=20);a=p.parse_args();run(a.catalog,a.modulus,a.index,a.output,seconds=a.seconds)
