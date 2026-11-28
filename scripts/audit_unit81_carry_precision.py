"""Export the exact current-state affine precision obstruction, without a solver."""
from pathlib import Path
import argparse
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import unit81_product_precision_certificate
from scripts.polish_streaming_fixed_leaf import atomic_json

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise ValueError('fresh exact precision receipt required')
    proof=unit81_product_precision_certificate();atomic_json(a.output,proof)
    print(proof['status'],proof['unique_affine_product_mod3'],proof['witness_defect_pairing_mod3'],flush=True)
