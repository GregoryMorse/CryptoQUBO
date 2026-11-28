"""Fair independent budgets for every raw-parity chart at width11."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.scan_affine_parent_state_lifts import parent_seed
from scripts.search_parent_raw_parity_charts import sets_to_try


def main():
    directory='research_results/compact_campaign_20261001/round247'
    jobs=[dict(name='raw_parity_native_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_parent_raw_parity_charts.py','tests/test_parent_sum_coordinate_lifts.py']),
        dict(name='known256_raw_model_control',threads=1,args=[
        'scripts/search_parent_raw_parity_charts.py','--parent-r','7','--mode','control',
        '--seconds','15','--output',f'{directory}/control256.json'])]
    for r,seconds in ((8,30),(9,60),(10,80)):
        jobs.append(dict(name=f'raw_chart_r{r}',threads=1,args=[
            'scripts/search_parent_raw_parity_charts.py','--parent-r',str(r),
            '--seconds',str(seconds),'--output',f'{directory}/r{r}.json']))
    parent,_,_=parent_seed(11)
    for column,position in sets_to_try(parent,'raw_parity'):
        jobs.append(dict(name=f'raw_r11_c{column}_p{position}',threads=1,args=[
            'scripts/search_parent_raw_parity_charts.py','--parent-r','11','--chart',str(column),str(position),
            '--seconds','20','--output',f'{directory}/r11_c{column}_p{position}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round247_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Retain a majority carry and move its parity into one raw bit. Both affine residue decoders '
          'rewritten with a=t-b-d+2c, signed majority retained, other affected parent gates released. '
          'Independent20s budgets for all24width11charts, unbounded LP then integer/fullcube/unit audits. '
          '64MiB maximum active feature matrix;16GiBaggregate hardRAM,12GiBhigh,6GiBchildAS, '
          'two workers,sixcoreaffinity,zero campaign swap,emergency available-RAM stop,.78only. '
          'Numerical/partial negatives not general UNSAT. No public catalog writes.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
