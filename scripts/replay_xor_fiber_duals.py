"""Replay conditional XOR-boundary exclusions without numerical optimization."""
from itertools import combinations
from pathlib import Path
import argparse,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import _zero_auxiliary_terms
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog


def replay(path):
    validate_current_catalog();data=json.loads(path.read_bytes());total=0
    if data['status']!='complete' or data['source_catalog_sha256']!=EXPECTED:
        raise ValueError('terminal same-epoch XOR results required')
    for row in data['records']:
        leaf=compile_shared_inverse_leaf(row['modulus']);n=leaf['variables']
        constant,linear,edges=_zero_auxiliary_terms(leaf['coefficients'],n)
        for proof in row['separator_certificates']:
            direction=proof['direction'];pivot=proof['pivot'];boundary=proof['boundary']
            affected={i for i in range(n) if direction>>i&1}
            expected=(affected|{i for edge,v in edges.items() if v and affected.intersection(edge) for i in edge})-{pivot}
            if set(boundary)!=expected:raise ValueError('wrong boundary')
            def pack(w):return sum((w>>j&1)<<i for i,j in enumerate(boundary))
            care={pack(w^(direction if w>>pivot&1 else 0)) for w in leaf['verification']['all_zero_words']}
            y={int(i):v for i,v in proof['dual'].items()}
            if any(type(v) is not int or not 0<=i<(1<<len(boundary)) or (v<0 and i not in care) for i,v in y.items()):
                raise ValueError('invalid conditional multiplier support')
            for degree in range(3):
                for axes in combinations(range(len(boundary)),degree):
                    mask=sum(1<<j for j in axes)
                    if sum(v for i,v in y.items() if i&mask==mask):raise ValueError('quadratic moment did not vanish')
            elsewhere=[i for i in range(n) if i not in expected and i!=pivot]
            rest_terms=[(1<<i,v) for i,v in enumerate(linear) if i not in affected and v]
            rest_terms.extend(((1<<i)|(1<<j),v) for (i,j),v in edges.items() if i not in affected and j not in affected and v)
            offsets=[0]
            for i in elsewhere:offsets += [w|(1<<i) for w in offsets]
            gap=0
            for pattern,v in y.items():
                fixed=sum((pattern>>b&1)<<j for b,j in enumerate(boundary))
                h=constant+min(sum(a for mask,a in rest_terms if (fixed|w)&mask==mask) for w in offsets)
                gap+=v*(int(pattern not in care)-h)
            if gap<=0 or gap!=proof['contradiction_lower_bound']:raise ValueError('nonpositive or mismatched exact contradiction')
            total+=1
    print('REPLAYED_XOR_CONDITIONAL_DUALS',total,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path)
    replay(p.parse_args().path)
