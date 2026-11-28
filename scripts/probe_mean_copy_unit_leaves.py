"""Try compact maxQ2 mean-copy compilations of existing verified unit leaves."""
from pathlib import Path
from collections import Counter
from math import gcd
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.mean_copy_qubo import parts,solve_multiplicities,divide_radix
from scripts.rechart_square_auxiliary_signs import gauge
from sat_qubo.modular_cache import load_modular_cache
from scripts.polish_streaming_fixed_leaf import atomic_json,score


def run(catalog,output,seconds=90):
    if output.exists():raise ValueError('fresh mean-copy probe required')
    began=time.monotonic();deadline=began+seconds;cache=load_modular_cache(catalog);records=[]
    for(p,k,square),entry in sorted(cache.items()):
        if square or k!=1 or entry[7]or max(map(abs,entry[6]))<=2:continue
        L,R=list(entry[2]),list(entry[3]);n=len(L)+len(R);budget=3*(p-1).bit_length()+2
        if n>budget or any(not w%p for w in L+R):continue
        q=tuple(map(int,entry[6]));weights=[(w,0)for w in L]+[(0,w)for w in R]
        words=sorted(set(int(a)|(int(b)<<len(L))for a,b,_ in entry[5]))
        if len(words)>96:words=[words[int(i)]for i in np.linspace(0,len(words)-1,96,dtype=int)]
        record=dict(modulus=p,source_variables=n,variable_budget=budget,source_score=list(score(q)),gauges=[],best=None,
            no_source_zero_edges_by_unit_arithmetic_and_nonzero_digit_weights=True)
        for word in words:
            if time.monotonic()>=deadline:break
            flip=[word>>i&1 for i in range(n)];gauged=gauge(q,flip);_,linear,pairs,c=parts(gauged)
            if c or any(v<=0 for v in linear):raise ValueError('source witness/isolated-zero hypothesis failed')
            common=gcd(*(abs(v)for v in pairs.values()if v))
            if common!=1:record['gauges'].append(dict(word=word,unsupported_coupling_gcd=common));continue
            result=solve_multiplicities(gauged,weights,p,budget,seconds=min(.25,max(.01,deadline-time.monotonic())))
            compact={key:value for key,value in result.items()if key!='best'};compact['word']=word;record['gauges'].append(compact)
            candidate=result['best']
            if candidate is None:continue
            m=candidate['proof']['multiplicities'];newL=[];newR=[]
            for i,count in enumerate(m):
                original=(L+R)[i];signed=(1-2*flip[i])*original
                new=(divide_radix(signed,count,p),)*count
                (newL if i<len(L)else newR).extend(new)
            left_offset=sum(w*flip[i]for i,w in enumerate(L))%p
            right_offset=sum(w*flip[len(L)+i]for i,w in enumerate(R))%p
            point=dict(modulus=p,target=1,relation='fixed_product',left_basis=newL,right_basis=newR,left_offset=left_offset,right_offset=right_offset,
                coefficients=candidate['coefficients'],variables=len(newL)+len(newR),auxiliary_bits=0,score=list(score(candidate['coefficients'])),
                source_zero_word=word,source_literal_flip_mask=flip,mean_copy_proof=candidate['proof'],
                arithmetic_division_identities_verified=True,source_catalog_nonnegativity_certificate_REQUIRED=True,
                independent_global_new_leaf_audit_REQUIRED=True,zero_offsets_NOT_assumed=True)
            if record['best']is None or(point['variables'],point['score'])<(record['best']['variables'],record['best']['score']):record['best']=point
        records.append(record);atomic_json(output,dict(status='mean_copy_unit_catalog_probe_in_progress',records=records))
        if time.monotonic()>=deadline:break
    report=dict(status='bounded_mean_copy_unit_catalog_probe_finished',catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),records=records,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        scope='Sampled zero-origin literal gauges of existing exact source QUBOs,uniform arithmetic-mean groups and nonnegative half-weight matching corrections.',seconds=time.monotonic()-began)
    atomic_json(output,report);print([(r['modulus'],r['source_variables'],r['best']['variables']if r['best']else None)for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=90);a=p.parse_args();run(a.catalog,a.output,a.seconds)
