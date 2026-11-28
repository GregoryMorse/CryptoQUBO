"""Test small inverse-orbit radix bits, not a larger blind radix scan."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round252'
    jobs=[dict(name='inverse_orbit_digit_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_shared_prime_power_lift.py'])]
    for shears in (1,2):
        for chart in ('canonical','balanced'):
            jobs.append(dict(name=f'shared729_orbit{shears}_{chart}',threads=1,args=[
                'scripts/probe_shared_prime_power_lift.py','--chart',chart,'--shears',str(shears),
                '--seconds','75','--cap','32','--output',f'{directory}/729_orbit{shears}_{chart}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round252_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
            'Verified24314portparent plus four high digit bits plus one/two exact inverse-orbit '
            'bits: child19/20physical0aux. Orbit bit adds243toLEFT and subtracts243fromRIGHT; '
            'this preserves the product mod729 on every parent zero, because X==Ymod3. '
            'Joint ANYzero choices can use the orbit bits as states while they remain genuine '
            'residue decoder ports. All486childunitgroups verified first. Unbounded fixed-face '
            'LPs before bounded conditional joint envelope32; exact parent penalty and full-cube '
            'audit before acceptance. Four selected architectures, no global optimality/linear '
            'theorem. .78only16GiBhard/12GiBhigh/swap0/6GiBchildAS/two workers/sixcores.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
