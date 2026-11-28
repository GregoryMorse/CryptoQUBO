"""Rebuild the square interfaces and check every emitted Hall/trade/Farkas cut."""
from pathlib import Path
from itertools import combinations,chain
from functools import cache
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit_query(r):
    p=r['modulus'];L=r['left_basis'];R=r['right_basis'];a=r['left_offset'];b=r['right_offset'];nx=len(L);n=nx+len(R)
    def value(weights,offset,word):return(offset+sum(v*(word>>i&1)for i,v in enumerate(weights)))%p
    left=[value(L,a,w)for w in range(1<<nx)];right=[value(R,b,w)for w in range(1<<len(R))]
    def valid(word):return left[word&((1<<nx)-1)]**2%p==right[word>>nx]
    hall=r['pair_sum_necessary_test'];hall_checked=0
    if hall['status']=='exact_pair_sum_Hall_obstruction':
        squares=hall['Hall_square_values'];neighbors=set()
        if len(set(squares))!=len(squares):raise ValueError('duplicate Hall class')
        for q in squares:
            Y=[j for j,y in enumerate(right)if y==q];roots=[x for x in range(p)if x*x%p==q]
            if len(Y)!=1 or len(roots)!=2 or not q:raise ValueError('Hall class does not force a same-output root pair')
            X0=[j for j,x in enumerate(left)if x==roots[0]];X1=[j for j,x in enumerate(left)if x==roots[1]]
            if not X0 or not X1:raise ValueError('incomplete Hall input interface')
            neighbors.update((u&v,u^v)for u in X0 for v in X1)
        if neighbors!={tuple(v)for v in hall['Hall_pair_signatures']}or len(neighbors)>=len(squares):raise ValueError('Hall neighbor set/cardinality certificate failed')
        hall_checked=1
    @cache
    def feature(word):
        bits=[word>>i&1 for i in range(n)]
        return bits+[bits[i]*bits[j]for i,j in combinations(range(n),2)]+[1]
    @cache
    def packed_feature(word):
        # Base8 is an exact, carry-free encoding of four 0/1 feature
        # vectors. This is not a hash or probabilistic fingerprint.
        return sum(value<<(3*j)for j,value in enumerate(feature(word)))
    trade_checked=0
    for t in chain(r.get('preloaded_trade_blocks',[]),r['exact_trade_blocks']):
        positive=t['zero_words'];negative=t['swapped_words']
        if len(positive)!=4 or len(negative)!=4:raise ValueError('four-term trade required for carry-free packing')
        if any(not valid(w)for w in positive)or not any(not valid(w)for w in negative):raise ValueError('trade semantic support invalid')
        if sum(map(packed_feature,positive))!=sum(map(packed_feature,negative)):raise ValueError('quadratic trade feature identity failed')
        trade_checked+=1
    farkas_checked=0
    for proof in r['exact_Farkas_blocks']:
        acc=[0]*(n*(n+1)//2+1);rhs=0
        for word,weight in proof['base_words_and_weights']:
            if type(weight)is not int or weight>0:raise ValueError('Farkas GE multiplier sign invalid')
            f=feature(word);acc=[s+weight*v for s,v in zip(acc,f)];rhs+=weight*int(not valid(word))
        zeros=set()
        for word,weight in proof['negative_zero_words_and_weights']:
            if type(weight)is not int or weight>0 or not valid(word):raise ValueError('Farkas zero multiplier invalid')
            f=feature(word);acc=[s-weight*v for s,v in zip(acc,f)];zeros.add(word)
        if any(acc)or rhs>=0 or rhs!=proof['exact_rhs']or zeros!=set(proof['zero_words']):raise ValueError('Farkas exact contradiction failed')
        farkas_checked+=1
    return hall_checked,trade_checked,farkas_checked


def run(results,output):
    started=time.monotonic();totals=np.zeros(3,dtype=np.int64);records=[]
    for path in sorted(results.glob('square*.json')):
        report=json.loads(path.read_text());counts=np.zeros(3,dtype=np.int64)
        for query in report['queries']:counts+=audit_query(query)
        totals+=counts;records.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),queries=len(report['queries']),
            Hall=int(counts[0]),trades=int(counts[1]),Farkas=int(counts[2]),numerical_only_blocks_NOT_certified=sum(q['numerical_heuristic_blocks']for q in report['queries'])))
        atomic_json(output,dict(status='square_witness_conflict_audit_in_progress',records=records,
            Hall=int(totals[0]),trades=int(totals[1]),Farkas=int(totals[2]),seconds=time.monotonic()-started))
    atomic_json(output,dict(status='all_submitted_square_witness_conflicts_independently_checked',records=records,
        Hall=int(totals[0]),trades=int(totals[1]),Farkas=int(totals[2]),seconds=time.monotonic()-started,
        scope='Each submitted cut on the exact specified interface. Unresolved LP searches and numerical heuristic blockers remain unproved;NO global square impossibility.'))
    print('independent cuts',list(map(int,totals)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('results','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.results,a.output)
