"""Carry-to-sum coordinate recoding, not another fixed-parent carry scan."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round246'
    jobs=[dict(name='sum_coordinate_native_controls',threads=1,args=['-m','pytest','-q','tests/test_parent_sum_coordinate_lifts.py']),
          dict(name='known256_sum_model_control',threads=1,args=[
            'scripts/search_parent_sum_coordinate_lifts.py','--parent-r','7','--mode','control',
            '--seconds','15','--output',f'{directory}/control256.json'])]
    for r,mode,seconds in ((8,'single_pair',30),(9,'single_pair',60),(10,'single_pair',120),(11,'nested_equal',150)):
        jobs.append(dict(name=f'sum_recode_r{r}',threads=1,args=[
            'scripts/search_parent_sum_coordinate_lifts.py','--parent-r',str(r),'--mode',mode,
            '--seconds',str(seconds),'--output',f'{directory}/r{r}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round246_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Exact carry-to-sum affine INTEGER decoder recoding with nested majority identities. '
          'Release changed state meanings and gates using changed inputs; all remaining-domain semantic '
          'inequalities, selected zeros, pure unbounded LP first. Integer/full shared cube and allunit '
          'verification before SAT. Partial/numerical negatives are not global UNSAT. Authorized.78only; '
          '16GiBaggregate hard RAM,12GiBhigh,swap0,6GiBchildAS,two workers,six-coreaffinity, '
          'available-RAM emergency stop. No public catalog writes.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
