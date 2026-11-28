"""Finite parent high-bit lift scans, no free-representative MILP restarts."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round243'
    jobs=[dict(name='parent_lift_native_controls',threads=1,args=['-m','pytest','-q',
         'tests/test_aggregate_inverse_radix.py','tests/test_affine_parent_state_lifts.py'])]
    for r in range(7,12):
        jobs.append(dict(name=f'parent_r{r}_all_one_high_state_lifts',threads=1,args=[
            'scripts/scan_affine_parent_state_lifts.py','--parent-r',str(r),'--seconds','150',
            '--lp-seconds','2','--polish-seconds','10','--output',f'{directory}/parent_r{r}.json']))
    path=ROOT/'research_results/compact_campaign_20261001/round243_manifest.json'
    atomic_json(path,dict(output_directory=directory,jobs=jobs,scope=
        'All2^k high-bit weight lifts of verified majority parent seeds; preserve ALLparent zeros and append '
        'one half-weight state. Pure unbounded LP feasibility first; no free-representative MILP. '
        'Numeric negatives exclude only this seeded grammar,not allradixes. Exact integer local/physical '
        'cube and everyunit required before SAT. Only.78;16GiBaggregatehardRAM,swap0,6GiBchildAS, '
        'sixcores,two workers,low-available-memory emergency stop. No automatic promotion.'))
    print(dict(output=str(path),jobs=len(jobs)))


if __name__=='__main__':main()
