"""Independent legacy parsing,Gray energies,and full zero/auxiliary rebuilding."""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache,_entry_record,_record_entry
from scripts.generate_qubo_mod_cache import cache_entry_score
from scripts.polish_streaming_fixed_leaf import atomic_json


def terms(entry):
    original=len(entry[2])+len(entry[3])+len(entry[4]);na=len(entry[7]);n=original+na
    q=list(map(int,entry[6]));linear=q[:original]+[0]*na;pairs={};at=original
    for i,j in combinations(range(original),2):pairs[i,j]=q[at];at+=1
    for j in range(na):
        for i in range(original):pairs[i,original+j]=q[at];at+=1
    linear[original:]=q[at:at+na];at+=na
    for i,j in combinations(range(na),2):pairs[original+i,original+j]=q[at];at+=1
    if at!=len(q)-1:raise ValueError('legacy coefficient cursor mismatch')
    return linear,pairs,q[-1]


def energy(entry,word):
    linear,pairs,c=terms(entry)
    return c+sum(v*(word>>i&1)for i,v in enumerate(linear))+sum(v*(word>>i&1)*(word>>j&1)for(i,j),v in pairs.items())


def gray_audit(entry,key):
    p,k,square=key;nx=len(entry[2]);R=entry[4]if square else entry[3]
    original=nx+len(R);n=original+len(entry[7]);linear,pairs,c=terms(entry)
    if n>20:raise ValueError('reviewed complete cube width guard')
    adjacency=[[]for _ in range(n)]
    for(i,j),v in pairs.items():
        if v:adjacency[i].append((j,v));adjacency[j].append((i,v))
    fields=linear.copy();E=c;word=0;x=y=0;zeros=[];semantic=set();minimum=None;invalid_min=None
    for step in range(1<<n):
        if step:
            bit=(step&-step).bit_length()-1;delta=1 if not(word>>bit&1)else -1
            E+=delta*fields[bit]
            for j,v in adjacency[bit]:fields[j]+=delta*v
            word^=1<<bit
            if bit<nx:x=(x+delta*entry[2][bit])%p
            elif bit<original:y=(y+delta*R[bit-nx])%p
        valid=x*x%p==y if square else x*y%p==k
        if E<int(not valid):raise ValueError(f'legacy arithmetic gap failure at{word}')
        minimum=E if minimum is None else min(minimum,E)
        if not valid:invalid_min=E if invalid_min is None else min(invalid_min,E)
        if E==0:zeros.append(word);semantic.add((x,y))
    expected={(a,a*a%p)for a in range(p)}if square else{(a,pow(a,-1,p))for a in range(1,p)if __import__('math').gcd(a,p)==1}
    if semantic!=expected:raise ValueError('complete square/input/unit coverage lost')
    return dict(status='verified',integer_arithmetic=True,assignments=1<<n,minimum_energy=minimum,
        minimum_invalid_energy=invalid_min,all_zero_words=sorted(zeros),covered_semantics=len(semantic))


def rebuild(entry,key,zero_words):
    p,k,square=key;nx=len(entry[2]);original=nx+len(entry[3])+len(entry[4]);na=len(entry[7]);witnesses={}
    for word in zero_words:
        original_word=word&((1<<original)-1);aux=word>>original
        witnesses[original_word]=min(aux,witnesses.get(original_word,aux))
    mterms=[];supports=[set()for _ in range(na)]
    for word,aux in sorted(witnesses.items()):
        left=word&((1<<nx)-1);right=word>>nx
        row=(left,0,right)if square else(left,right,0);mterms.append(row)
        for j in range(na):
            if aux>>j&1:supports[j].add(row)
    out=list(entry);out[5]=tuple(mterms);out[7]=supports
    return out


def audit_record(row,old,key):
    if _entry_record(key,old)!=row['source_entry']:raise ValueError('source record differs')
    candidate_key,candidate=_record_entry(row['proposed_entry'])
    if candidate_key!=key:raise ValueError('relation changed')
    n=len(old[2])+len(old[3])+len(old[4])+len(old[7]);mask=row['literal_flip_mask'];nx=len(old[2])
    R=old[4]if key[2]else old[3]
    if(sum(w*(mask>>i&1)for i,w in enumerate(old[2]))%key[0]
       or sum(w*(mask>>(i+nx)&1)for i,w in enumerate(R))%key[0]):raise ValueError('nonzero offset gauge')
    if list(candidate[2])!=[w*(1-2*(mask>>i&1))%key[0]for i,w in enumerate(old[2])]:raise ValueError('left decoder changed incorrectly')
    if list(candidate[4]if key[2]else candidate[3])!=[w*(1-2*(mask>>(i+nx)&1))%key[0]for i,w in enumerate(R)]:raise ValueError('right/output decoder changed incorrectly')
    for support in[(),*((i,)for i in range(n)),*combinations(range(n),2)]:
        word=sum(1<<i for i in support)
        if energy(candidate,word)!=energy(old,word^mask):raise ValueError('literal whole-polynomial identity failed')
    A,P,c=terms(old);B,Q,d=terms(candidate);sign=[1-2*(mask>>i&1)for i in range(n)]
    h=[2*v for v in A];g=[2*v for v in B]
    for(i,j),v in P.items():h[i]+=v;h[j]+=v
    for(i,j),v in Q.items():g[i]+=v;g[j]+=v
    if any(g[i]!=sign[i]*h[i]for i in range(n))or any(Q[i,j]!=sign[i]*sign[j]*v for(i,j),v in P.items()):
        raise ValueError('claimed Ising gauge invariants failed')
    source=gray_audit(old,key);after=gray_audit(candidate,key)
    if {word^mask for word in source['all_zero_words']}!=set(after['all_zero_words']):raise ValueError('complete zero-set gauge failed')
    rebuilt=rebuild(candidate,key,after['all_zero_words'])
    if cache_entry_score(rebuilt)>=cache_entry_score(old):raise ValueError('not a strict catalog-policy improvement')
    return dict(key=list(key),old_score=cache_entry_score(old),new_score=cache_entry_score(rebuilt),
        source_legacy_Gray_audit=source,candidate_legacy_Gray_audit=after,
        literal_flip_mask=mask,quadratic_identity_points=1+n+n*(n-1)//2,
        absolute_Ising_fields_couplers_and_graph_unchanged=True,
        rebuilt_entry=_entry_record(key,rebuilt),source_entry=_entry_record(key,old))


def run(catalog,candidates,output):
    if output.exists():raise ValueError('fresh source-bound gauge audit required')
    began=time.monotonic();raw=candidates.read_bytes();data=json.loads(raw);cache=load_modular_cache(catalog)
    if data['catalog_sha256']!=hashlib.sha256(catalog.read_bytes()).hexdigest():raise ValueError('catalog changed')
    audited=[audit_record(row,cache[tuple(row['key'])],tuple(row['key']))for row in data['records']]
    report=dict(format='cryptoqubo.independent-zero-offset-gauge-audit.v1',status='all_candidates_independently_integer_verified',
        source_catalog_sha256=data['catalog_sha256'],candidate_report_sha256=hashlib.sha256(raw).hexdigest(),
        records=audited,production_catalog_mutated=False,physical_Ising_improvement_claimed=False,seconds=time.monotonic()-began)
    atomic_json(output,report);print([(r['key'],r['old_score'],r['new_score'])for r in audited],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','candidates','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.catalog,a.candidates,a.output)
