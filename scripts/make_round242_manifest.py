"""Generate the complete-semantic residual-radix probes, not parent windows."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round242'
    jobs=[dict(name='whole_residual_radix_native_controls',threads=1,args=['-m','pytest','-q','tests/test_aggregate_inverse_radix.py']),
          dict(name='redundant_ANY_counter_master_control',threads=1,args=['scripts/search_aggregate_inverse_radix.py',
               '--control','--seconds','10','--output',f'{directory}/counter.json']),
          dict(name='known512_mixed_radix_master_control',threads=1,args=['scripts/search_aggregate_inverse_radix.py',
               '--r','9','--extras','4','--seconds','15','--output',f'{directory}/control512.json'])]
    cases=[(10,(4,)),(10,(8,)),(10,(1,)),(10,(3,)),
           (11,(20,16)),(11,(20,8)),(11,(1,3)),
           (12,(52,16)),(12,(40,16)),(12,(1,3))]
    for index,(r,extras) in enumerate(cases):
        jobs.append(dict(name=f'whole_r{r}_extras_{index}',threads=1,args=[
            'scripts/search_aggregate_inverse_radix.py','--r',str(r),'--extras',*map(str,extras),
            '--seconds','30','--output',f'{directory}/r{r}_case{index}.json']))
    output=ROOT/'research_results/compact_campaign_20261001/round242_manifest.json'
    atomic_json(output,dict(output_directory=directory,jobs=jobs,scope=
        'Whole64-adic residual recoding for1024,2048,4096. All valid representations participate; '
        'no oldmajority meanings retained. Intrinsic signed-majority factors proved zero on ALLvalid words, '
        'so factoring is equivalent,not a stronger proxy. Continuous coefficient feasibility before norm polish. '
        'Actual targets25,29,32legacy disjoint variables respectively. Independent integer local cube and '
        'physical cube/unit coverage required before SAT. No automatic publication. Only.78,16GiBhardaggregateRAM, '
        '6GiBchildAS,swap0,sixcores,two workers.'))
    print(dict(output=str(output),jobs=len(jobs)))


if __name__=='__main__':main()
