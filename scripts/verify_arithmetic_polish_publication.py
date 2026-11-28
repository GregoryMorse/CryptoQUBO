"""Final published default/cap API and original large-certificate replay."""
from pathlib import Path
import argparse
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.arithmetic_polish_refresh_source import validate_current_catalog,load,LEAF49_FP,LOW49_FP
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,inverse_leaf_fingerprint,metrics


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--large',action='store_true');a=p.parse_args()
    validate_current_catalog()
    if a.large:
        state=load()
        print('UNCHANGED_LARGE_CONTEXT_REPLAYED',state['leaf']['variables'],state['parent']['variables'],flush=True)
    else:
        point=compile_shared_inverse_leaf(49);low=compile_shared_inverse_leaf(49,coefficient_cap=39)
        if inverse_leaf_fingerprint(point)!=LEAF49_FP or inverse_leaf_fingerprint(low)!=LOW49_FP:
            raise ValueError('polished default or lower-coefficient fallback changed')
        print('PUBLISHED49_API',point['variables'],metrics(point)['maxQ'],low['variables'],metrics(low)['maxQ'],flush=True)
