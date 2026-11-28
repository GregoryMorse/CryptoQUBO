"""Scalar replay of fixed-section conflicts, without an LP or dense cube."""
from pathlib import Path
import argparse
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha


def replay(result):
    chart=result['chart'];proof=result['exact_farkas'];n=chart['variables'];m=chart['modulus']
    if not 1<=n<=17 or not 2<=m<=65536 or chart['target']!=1:
        raise ValueError('explicit medium native arithmetic profile required')
    care=set(result['care_words']);size=n*(n+1)//2+1;identity=[0]*size;contradiction=0
    def features(word):
        if type(word)is not int or not 0<=word<1<<n:raise ValueError('original native word required')
        bits=[word>>i&1 for i in range(n)]
        return [*bits,*[bits[i]*bits[j]for i in range(n)for j in range(i+1,n)],1]
    def valid(word):
        values=[(chart[s+'_offset']+sum(a*(word>>i&1)for i,a in enumerate(chart[s+'_weights'])))%m
                for s in('left','right')]
        return values[0]*values[1]%m==1
    for prefix in('gap','zero'):
        rows=proof[prefix+'_rows'];weights=proof[prefix+'_weights']
        if len(rows)!=len(weights)or len(rows)>512 or len(set(rows))!=len(rows):
            raise ValueError('bounded literal unique certificate row support required')
        for word,weight in zip(rows,weights):
            if type(weight)is not int or(prefix=='gap'and weight<0):raise ValueError('invalid exact dual sign')
            row=features(word)
            if prefix=='zero'and(word not in care or not valid(word)):
                raise ValueError('zero equality is not bound to the designated valid source section')
            if prefix=='gap':contradiction+=weight*int(not valid(word))
            for i,value in enumerate(row):identity[i]+=weight*value
    if any(identity)or contradiction<=0 or contradiction!=proof['strict_integer_contradiction']:
        raise ValueError('exact feature identity or strict arithmetic contradiction failed')
    return dict(status='independent_scalar_fixed_section_conflict_replayed',modulus=m,variables=n,
        literal_original_rows=len(proof['gap_rows'])+len(proof['zero_rows']),strict_integer_contradiction=contradiction,
        scope='ONLYthearchivedfixedzerosection;NOTANYencodinginfeasibility',dense_cube_allocated=False)


def run(sources,output):
    if output.exists():raise ValueError('fresh immutable scalar replay receipt required')
    report=dict(status='all_archived_fixed_section_conflicts_scalar_replayed',sources={},records=[])
    for source in sources:
        data=json.loads(source.read_bytes());report['sources'][source.relative_to(ROOT).as_posix()]=sha(source)
        for i,row in enumerate(data['records']):
            result=row['result']
            if result.get('exact_farkas')is None:continue
            report['records'].append(dict(source=source.relative_to(ROOT).as_posix(),record=i,audit=replay(result)))
    atomic_json(output,report);print('SCALAR_COORDINATE_CONFLICTS_REPLAYED',len(report['records']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,action='append',required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    run([s.resolve()for s in a.source],a.output.resolve())
