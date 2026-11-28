"""Independently bind decoder obstructions to literal legacy-energy zero cubes."""
from pathlib import Path
from itertools import combinations,product
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from compiler.square_decoder_equations import verify_contradiction
from scripts.polish_streaming_fixed_leaf import atomic_json


def literal_cube(entry,p):
    nx=len(entry[2]);ny=len(entry[4]);na=len(entry[7]);original=nx+ny;n=original+na
    if n>18:raise ValueError('bounded independent cube audit required')
    q=list(map(int,entry[6]));zeros=[]
    for start in range(0,1<<n,4096):
        words=np.arange(start,min(start+4096,1<<n),dtype=np.uint64)
        bits=((words[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
        E=np.full(len(words),q[-1],dtype=np.int64);at=0
        for i in range(original):E+=q[at]*bits[:,i];at+=1
        for i,j in combinations(range(original),2):E+=q[at]*bits[:,i]*bits[:,j];at+=1
        for k in range(na):
            for i in range(original):E+=q[at]*bits[:,i]*bits[:,original+k];at+=1
        for k in range(na):E+=q[at]*bits[:,original+k];at+=1
        for i,j in combinations(range(na),2):E+=q[at]*bits[:,original+i]*bits[:,original+j];at+=1
        if at!=len(q)-1:raise ValueError('literal legacy coefficient cursor mismatch')
        x=bits[:,:nx]@np.asarray(entry[2],dtype=np.int64)%p
        y=bits[:,nx:original]@np.asarray(entry[4],dtype=np.int64)%p
        if np.any(E<(x*x%p!=y).astype(int)):
            raise ValueError('source fails independent full integer gap audit')
        zeros.extend(map(int,words[E==0]))
    x=[sum((word>>i&1)*int(w)for i,w in enumerate(entry[2]))%p for word in zeros]
    if set(x)!=set(range(p)):raise ValueError('source misses square input residues')
    return zeros,x,n


def scalar_quadrics(words,p,normalized,unknown,output,H):
    """Convolve the affine square literally; do not call producer equations."""
    variables=1+len(unknown)
    quadratic=[]
    for a in range(variables):
        for b in range(a,variables):
            powers=[0]*variables;powers[a]+=1;powers[b]+=1;quadratic.append(tuple(powers))
    affine=[]
    for a in range(variables):
        powers=[0]*variables;powers[a]=1;affine.append(tuple(powers))
    ms=quadratic+affine+[(0,)*variables];positions={m:i for i,m in enumerate(ms)}
    B=[[1,*[word>>i&1 for i in output]]for word in words]
    if any(len(row)!=len(words)for row in H):raise ValueError('annihilator dimension mismatch')
    equations=[]
    for row in H:
        if any(sum(int(a)*b[j]for a,b in zip(row,B))%p for j in range(len(output)+1)):
            raise ValueError('output annihilator is not exact on source zeros')
        polynomial=[0]*len(ms)
        for word,factor in zip(words,row):
            z=word>>normalized&1;G=[1,*[word>>i&1 for i in unknown]]
            polynomial[-1]+=int(factor)*z*z
            for a in range(variables):
                polynomial[len(quadratic)+a]+=int(factor)*2*z*G[a]
                for b in range(a,variables):
                    powers=[0]*variables;powers[a]+=1;powers[b]+=1
                    polynomial[positions[tuple(powers)]]+=int(factor)*G[a]*G[b]*(1 if a==b else 2)
        equations.append([v%p for v in polynomial])
    return equations


def replay_query(query,words,p,normalized,unknown,output):
    E=scalar_quadrics(words,p,normalized,unknown,output,query['output_annihilator'])
    if E!=query['equations']:raise ValueError('independently convolved decoder equations differ')
    answer=query.get('algebra',query)
    if 'certificate'not in answer:
        return dict(status='equations_independently_rebuilt_NO_polynomial_exclusion_certificate',
                    discovery_status=answer['status'])
    cert=answer['certificate']
    if(cert['equation_rows']!=E or cert['prime']!=p or cert['variables']!=len(unknown)+1
       or cert.get('required_nonzero_axes')!=list(range(1,len(unknown)+1))):
        raise ValueError('certificate did not bind the nonzero radix-weight domain')
    return verify_contradiction(cert)


def run(catalog,base,output):
    if output.exists():raise ValueError('fresh independent audit output required')
    began=time.monotonic();sha=hashlib.sha256(catalog.read_bytes()).hexdigest()
    cache=load_modular_cache(catalog);sources={};reports=[]
    def source(p):
        if p not in sources:sources[p]=literal_cube(cache[p,-1,True],p)
        return sources[p]
    for filename in('round1387/square_decoders.json','round1388/square29.json','round1388/square31.json',
                     'round1389/square29.json','round1389/square31.json'):
        path=base/filename;d=json.loads(path.read_bytes())
        if d['catalog_sha256']!=sha:raise ValueError('changed source catalog')
        verdicts=[]
        if filename.startswith('round1387'):
            for r in d['records']:
                p=r['modulus'];zeros,x,n=source(p)
                if zeros!=r['source_complete_zero_words']:raise ValueError('source complete zero words differ')
                query=dict(r);query['equations']=r['equations']
                verdicts.append(replay_query(query,zeros,p,r['normalized_auxiliary_axis'],
                    r['input_unknown_axes'],r['output_axes']))
        else:
            p=d['modulus'];zeros,x,n=source(p)
            if zeros!=d['source_complete_zero_words']:raise ValueError('source complete zero words differ')
            transversals=None
            if filename.startswith('round1389'):
                groups=[[w for w,v in zip(zeros,x)if v==value]for value in range(p)]
                if groups!=d['source_groups']:raise ValueError('transversal groups differ')
                transversals=list(product(*groups))
            for q in d['queries']:
                I=q['input_axes'];O=q['output_axes']
                if sorted((*I,*O))!=list(range(n))or len(set(I)|set(O))!=n:
                    raise ValueError('ports lost or shared an original physical coordinate')
                words=zeros if transversals is None else transversals[q['transversal_index']]
                verdicts.append(replay_query(q,words,p,I[0],I[1:],O))
        exact=sum(v['status']=='exact_required_nonzero_monomial_identity_replayed'
                  or v['status']=='exact_polynomial_identity_one_replayed'for v in verdicts)
        reports.append(dict(path=filename,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            independently_bound_queries=len(verdicts),exact_polynomial_certificates=exact,
            no_polynomial_certificate_queries=len(verdicts)-exact))
    atomic_json(output,dict(status='square_decoder_boundaries_independently_bound_to_legacy_integer_cubes',
        catalog_sha256=sha,reports=reports,
        source_full_cube_assignments={p:1<<r[2]for p,r in sources.items()},
        public_catalog_mutated=False,no_general_auxiliary_lower_bound_claimed=True,
        seconds=time.monotonic()-began))
    print([(r['path'],r['independently_bound_queries'],r['exact_polynomial_certificates'])for r in reports],flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','base','output'):a.add_argument('--'+name,type=Path,required=True)
    v=a.parse_args();run(v.catalog,v.base,v.output)
