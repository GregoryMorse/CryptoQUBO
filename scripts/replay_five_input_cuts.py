"""Independently replay geometric and signed quadratic cuts from a five-input run."""
from itertools import combinations
from pathlib import Path
import argparse,json,sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from compiler.finite_relation_cells import FiniteRelationCellCatalog
from compiler.semantic_cell_replacement import prepare_projection
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.arithmetic_polish_refresh_source import EXPECTED,validate_current_catalog


def replay(path):
    validate_current_catalog();d=json.loads(path.read_bytes());cells=None;facets=duals=0
    if d['status']!='complete' or d['source_catalog_sha256']!=EXPECTED:
        raise ValueError('terminal current-epoch results required')
    for record in d['records']:
        a=record['solve']
        for cut in a.get('slice_implication_certificates',()):
            if cells is None:cells=list(map(int,FiniteRelationCellCatalog().Z))
            required=sum(1<<w for w in cut['required_zero_points']);implied=1<<cut['implied_zero_point']
            if any(mask&required==required and not mask&implied for mask in cells):
                raise ValueError('six-native facet implication fails independent replay')
            facets+=1
        if not a['seven_native_certificates']:continue
        if a['care_signed']:
            p=prepare_projection(compile_shared_inverse_leaf(record['modulus']),record['axes'],joint=True)
            inputs=[*record['anchor'],record['extra_input']]
            on_care={sum(int(row[j])<<i for i,j in enumerate(inputs)) for row in p['bits']}
        else:on_care=set(range(32))
        for cut in a['seven_native_certificates']:
            y={int(w):c for w,c in cut['certificate'].items()}
            if any(type(c) is not int or not 0<=w<128 or (w&31) not in on_care for w,c in y.items()):
                raise ValueError('dual used a non-certified energy row')
            negative={w for w,c in y.items() if c<0};positive={w for w,c in y.items() if c>0}
            if (negative!=set(cut['required_zero_points']) or positive!=set(cut['implied_zero_points'])
                    or not set(cut['contradicting_positive_points']) or not set(cut['contradicting_positive_points'])<=positive):
                raise ValueError('dual support mismatch')
            for degree in range(3):
                for term in combinations(range(7),degree):
                    mask=sum(1<<i for i in term)
                    if sum(c for w,c in y.items() if w&mask==mask):
                        raise ValueError('integer dual does not annihilate all quadratic features')
            duals+=1
    print('REPLAYED',path.name,'six-native',facets,'seven-native',duals,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('result',nargs='+',type=Path)
    for path in p.parse_args().result:replay(path)
