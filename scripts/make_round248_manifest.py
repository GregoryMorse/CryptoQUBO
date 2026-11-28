"""Cheap small-width carry-XOR-raw probes; no bigger solve without success."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round248'
    jobs=[dict(name='halfcarry_native_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_parent_half_carry_relabels.py'])]
    for r in (8,9):
        for bit in range(r-3):
            jobs.append(dict(name=f'halfcarry_r{r}_b{bit}',threads=1,args=[
                'scripts/search_parent_half_carry_relabels.py','--parent-r',str(r),'--carry-bit',str(bit),
                '--seconds','25','--output',f'{directory}/r{r}_bit{bit}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round248_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Small512/1024 child probes only. Combine raw parity coordinate rewrite with half-carry XOR '
          'one raw bit and compensating affine weight. No extra variables. Overlapping-majority identity '
          'proved by exhaustive16-row test. Pure unbounded LP then wholeintegercube/unit audits. '
          'Do not expand this grammar to larger widths without a useful certificate. '
          'Authorized.78only,16GiBhard/12GiBhighRAM,swap0,6GiBchildAS,two workers,sixcoreaffinity, '
          'available-RAM emergency stop. Numerical/partial negatives not general UNSAT.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
