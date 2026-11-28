"""Short exact span filter,then unbounded streamed LP only if unresolved."""
from pathlib import Path
import argparse,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.filter_projected_teacher_zero_closure import run as screen
from scripts.solve_streamed_carry_codebook import run as solve


def run(source,index,directory):
    result=screen(source,index,directory/f'filter{index}.json',seconds=15,maximum_wrong_words=128)
    if result['status']=='exact_fixed_collective_teacher_zero_closure_infeasible':return result
    return solve(source,index,directory/f'LP{index}.json',seconds=45)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--case-index',type=int,required=True)
    p.add_argument('--output-directory',type=Path,required=True);a=p.parse_args();run(a.source,a.case_index,a.output_directory)
