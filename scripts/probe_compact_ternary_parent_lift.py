"""Feasibility-first Hensel experiments from compact, not copied, parents."""
from pathlib import Path
import argparse
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_unit_chart import compact_signed_unit27_leaf
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.probe_shared_prime_power_lift import run

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--parent',type=int,choices=(27,243),default=27)
    p.add_argument('--chart',choices=('canonical','balanced'),default='balanced')
    p.add_argument('--uncentered',action='store_true');p.add_argument('--seconds',type=float,default=25)
    a=p.parse_args()
    if a.output.exists():raise ValueError('fresh compact parent lift required')
    parent=compact_signed_unit27_leaf()if a.parent==27 else compile_shared_inverse_leaf(243)
    run(parent,a.output,prime=3,chart=a.chart,seconds=a.seconds,cap=0,
        domain='full_cube'if a.parent==27 else'semantic_parent',center_child=not a.uncentered)
