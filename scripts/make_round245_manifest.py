"""Release earlier repeated-weight states, not another fixed-parent carry scan."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_decoder_preserving_parent_swaps import duplicate_pairs
from scripts.scan_affine_parent_state_lifts import parent_seed


def main():
    directory='research_results/compact_campaign_20261001/round245'
    jobs=[dict(name='controlled_exchange_native_controls',threads=1,args=['-m','pytest','-q','tests/test_decoder_preserving_parent_swaps.py']),
        dict(name='known256_exchange_model_control',threads=1,args=[
            'scripts/search_decoder_preserving_parent_swaps.py','--parent-r','7','--pair',
            '--mode','new_raw','--seconds','15','--output',f'{directory}/control256.json'])]
    cases=[]
    for r in (9,10,11):
        parent,_,_=parent_seed(r)
        cases.extend((r,pair) for pair in duplicate_pairs(parent))
    for r,pair in cases:
        jobs.append(dict(name=f'exchange_r{r}_s{pair[0]}_{pair[1]}',threads=1,args=[
            'scripts/search_decoder_preserving_parent_swaps.py','--parent-r',str(r),'--pair',*map(str,pair),
            '--mode','xor_raw','--seconds','100','--output',f'{directory}/r{r}_{pair[0]}_{pair[1]}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round245_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Controlled equal-weight state exchanges preserve INTEGERdecoder sum but change earlier Boolean '
          'coordinates. Release both parent gate meanings, retaining only untouched gates. ALLactive semantic '
          'rows receive inequalities, all chosen prefixes get zeros. Pure unbounded LP, then whole integer '
          'local/physical cube and allunit audits. Targets25/29/34legacy variables at1024/2048/4096. '
          'Restricted numerical negatives, not global UNSAT. Authorized.78only;hard16GiBaggregateRAM,swap0, '
          '6GiBchildAS,sixcoreaffinity,two workers,low available-RAM emergency termination.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
