"""LP-first lift of the all-eight-words free mod9 parent, no hidden auxiliaries."""
from pathlib import Path
import argparse
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import free_signed_unit9_leaf
from scripts.probe_shared_prime_power_lift import run

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--shears',type=int,choices=(0,1,2),default=0)
    p.add_argument('--center',action='store_true');p.add_argument('--seconds',type=float,default=18)
    a=p.parse_args()
    if a.output.exists():raise ValueError('fresh finite free-parent lift required')
    run(free_signed_unit9_leaf(),a.output,prime=3,chart='balanced',seconds=a.seconds,
        cap=0,shears=a.shears,domain='full_cube',center_child=a.center)
