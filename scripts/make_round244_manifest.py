"""Bounded two-state high-carry technology-seeded LP scans."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round244'
    jobs=[dict(name='two_state_native_controls',threads=1,args=['-m','pytest','-q','tests/test_two_state_parent_lifts.py'])]
    for r,mode,seconds in ((8,'common_pair',35),(9,'common_pair',40),(10,'all_raw',120),(11,'common_pair',100)):
        jobs.append(dict(name=f'two_state_parent_r{r}_{mode}',threads=1,args=[
            'scripts/scan_two_state_parent_lifts.py','--parent-r',str(r),'--mode',mode,
            '--seconds',str(seconds),'--polish-seconds','8','--output',f'{directory}/parent_r{r}_{mode}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round244_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Split the added high carry between two equal-half exposed radix states. Seed U with '
          'verified AND2 or signed-majority3; V determined arithmetically. All oldparent weight high-lifts '
          'allowed, not merely the earlier fixed-weight equal-half architecture. Pure unbounded LP first. '
          'Every parent zero retained; domain repair and complete integer local/physical cube plus all units '
          'required for a certificate. Targets30legacy vars at2048 and35at4096; smaller known512/1024controls. '
          'Finite seeded grammar, no global lower bound or O(r)claim. .78only,16GiBhard aggregate,swap0, '
          '6GiBchildAS,sixcores,two workers,available-RAM emergency stop. No automatic publication.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
