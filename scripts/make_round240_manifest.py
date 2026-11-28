"""Generate the bounded five-state/four-digit replacement probe."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round240'
    jobs=[dict(name='widened_window_and_previous_controls',threads=1,args=[
               '-m','pytest','-q','tests/test_dyadic_eighth_window.py','tests/test_dyadic_quarter_window.py']),
          dict(name='widened_master_known_source_control',threads=1,args=[
               'scripts/search_dyadic_eighth_window.py','--layout','control','--seconds','15',
               '--output',f'{directory}/control.json'])]
    for layout in ('eighth_dyadic','eighth_mixed'):
        for offset in range(4):
            jobs.append(dict(name=f'{layout}_offset{offset}',threads=1,args=[
                'scripts/search_dyadic_eighth_window.py','--layout',layout,'--offset',str(offset),
                '--seconds','30','--output',f'{directory}/{layout}_u{offset}.json']))
    output=ROOT/'research_results/compact_campaign_20261001/round240_manifest.json'
    atomic_json(output,dict(output_directory=directory,jobs=jobs,scope=
        'Release oldM7,M8,M9,M10,Fcollectively; retain7earlier parents. Four output digits1124or1234 '
        'represent the modulo8weighted group. No oldM7majority meaning imposed. Feasibility first, '
        'no coefficient cap. A verified result would be22shared/35legacy disjoint variables, '
        'not merely an alias saving. No automatic publication. Only.78,16GiBhard aggregateRAM, '
        '6GiBchildAS,swap0,sixcores,two workers.'))
    print(dict(output=str(output),jobs=len(jobs)))


if __name__=='__main__':main()
