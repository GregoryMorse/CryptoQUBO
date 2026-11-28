"""Memory-efficient complete729semantics: rich valid master + full-cube cuts."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round254'
    jobs=[dict(name='semantic_streaming_native_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_shared_prime_power_lift.py']),
        dict(name='semantic_streaming_binary_control',threads=1,args=[
        'scripts/probe_shared_prime_power_lift.py','--control','--joint-only','--cap','0',
        '--domain','semantic_parent','--seconds','10','--output',f'{directory}/control.json'])]
    for chart in ('canonical','balanced'):
        jobs.append(dict(name=f'shared729_streaming_ANY_{chart}',threads=1,args=[
            'scripts/probe_shared_prime_power_lift.py','--chart',chart,'--seconds','90','--cap','0',
            '--domain','semantic_parent','--output',f'{directory}/729_{chart}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round254_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
            'Complete729semantics without a262144rowdenseLP. Master includes ALL1096valid '
            'parent decoded words times16highdigits, all5820/5913validchild representatives '
            'in486ANYgroups. Outside-parent words are necessarily invalid; global streamed '
            '1024word oracle adds256worst violated rows per round, at most24rounds. '
            'No old zero-chart restriction or unsafe parent penalty. Unbounded face LPs and '
            'unbounded native-indicator master, integer full-cube audits before acceptance. '
            'SoftMem2GiB unchanged; .78only16GiBhard/12GiBhigh/swap0/6GiBchildAS/two workers/sixcores.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
