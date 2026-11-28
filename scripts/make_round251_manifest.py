"""Remove the coefficient envelope from the two small729 ANY-zero checks."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round251'
    jobs=[dict(name='unbounded_indicator_binary_control',threads=1,args=[
        'scripts/probe_shared_prime_power_lift.py','--control','--joint-only','--cap','0',
        '--seconds','10','--output',f'{directory}/control.json'])]
    for chart in ('canonical','balanced'):
        jobs.append(dict(name=f'shared729_ANY_unbounded_{chart}',threads=1,args=[
            'scripts/probe_shared_prime_power_lift.py','--chart',chart,'--seconds','75','--cap','0',
            '--output',f'{directory}/729_{chart}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round251_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
            'Same verified18physical0aux two selected729 decoder lifts, complete486unitgroups. '
            'Unbounded face LPs then native indicator ANY-zero feasibility with unrestricted real '
            'coefficients, no artificial big-M; explicit known binary indicator-path control first. '
            'Exact integer rational recovery and full-cube parent penalty repair gate every result. '
            'Solver infeasibility is family-specific and not an exported exact proof. '
            '.78only,16GiBhard/12GiBhigh/swap0/6GiBchildAS/two workers/sixcores.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
