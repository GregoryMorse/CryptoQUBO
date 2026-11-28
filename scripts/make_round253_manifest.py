"""Correct the old parent zero-chart restriction before expanding widths."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round253'
    jobs=[dict(name='full_semantic_domain_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_shared_prime_power_lift.py']),
        dict(name='full_cube_indicator_binary_control',threads=1,args=[
        'scripts/probe_shared_prime_power_lift.py','--control','--joint-only','--cap','0',
        '--domain','full_cube','--seconds','10','--output',f'{directory}/control.json'])]
    for chart in ('canonical','balanced'):
        jobs.append(dict(name=f'shared729_complete_ANY_{chart}',threads=1,args=[
            'scripts/probe_shared_prime_power_lift.py','--chart',chart,'--seconds','90','--cap','0',
            '--domain','full_cube','--output',f'{directory}/729_{chart}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round253_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
            '243decoded parent has1096valid physical words, not just256oldzero words. '
            'Search18physical0aux two729decoder lifts on the COMPLETE262144assignmentcube; '
            'all decoded valid child words allowed in ANYunit groups. No parent penalty or '
            'old zero-chart restriction. Raw int8feature matrix43MiB / float solver input344MiB; '
            'n<=18and64MiBraw caps, GurobiSoftMem2GiB, exact recovered integer full-cube proof. '
            'Five unbounded face LPs then unbounded native indicator master; no invented big-M. '
            'No general UNSAT/linear theorem from solver reports. .78only,16GiBhard/12GiBhigh/ '
            'swap0/6GiBchildAS/two workers/sixcores. Prepared round252orbit probe deferred.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
