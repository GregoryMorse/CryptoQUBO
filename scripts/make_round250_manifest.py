"""Small decoded-semantic243to729 tests; never use .80."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round250'
    jobs=[dict(name='shared_hensel_independent_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_shared_prime_power_lift.py','tests/test_shared_ternary243_leaf.py']),
        dict(name='binary_conditional_LP_positive_control',threads=1,args=[
        'scripts/probe_shared_prime_power_lift.py','--control','--seconds','10','--output',f'{directory}/control.json'])]
    for chart in ('canonical','balanced'):
        jobs.append(dict(name=f'shared729_ANY_{chart}',threads=1,args=[
            'scripts/probe_shared_prime_power_lift.py','--chart',chart,'--seconds','75','--cap','32',
            '--output',f'{directory}/729_{chart}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round250_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
            'Verified243shared14portparent, four added ternary digit bits, child18physical0aux. '
            'All486unit groups verified in4096conditional rows first. Five unbounded fixed-face LPs '
            'before an ANY-zero joint conditional feasibility model in coefficient envelope32. '
            'Exact integer repair outside parent domain; full262144assignment verification before '
            'acceptance. These are two selected decoder lifts, not global infeasibility or a uniform '
            'linear theorem. .78only,16GiBhard/12GiBhigh/swap0/6GiBchildAS/two workers/sixcores.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
