"""Independently audit and polish the new fourteen-port243 shared core."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_shared_ternary243_leaf import compile_shared,preferred_shared,best_gauge
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    directory='research_results/compact_campaign_20261001/round249'
    jobs=[dict(name='shared243_native_independent_controls',threads=1,args=['-m','pytest','-q',
        'tests/test_shared_ternary243_leaf.py','tests/test_shared_semantic_core_polish.py'])]
    for name,source in [('preferred',preferred_shared()),('merged',compile_shared())]:
        source_path=f'{directory}/source_{name}.json';atomic_json(ROOT/source_path,best_gauge(source))
        jobs.append(dict(name=f'semantic_polish243_{name}',threads=1,args=[
            'scripts/polish_shared_semantic_core.py','--source',source_path,'--seconds','55',
            '--output',f'{directory}/polished_{name}.json']))
    atomic_json(ROOT/'research_results/compact_campaign_20261001/round249_manifest.json',
        dict(output_directory=directory,jobs=jobs,scope=
          'Verified243 unit inverse shared14ports/0aux. COPY alias quotient preserves both affine offsets. '
          'Gauge census exact. Old complete zero chart preserved; additional decoded valid zeros allowed. '
          'Free controller settings universally projected onto12bitenergycore, all4096constraints. '
          'LPfirst then integer maxQ/nnz/L1. Full16384physical assignments and162unitpairs independently '
          'verified before any point accepted. Primary25portwrapper still density-ineligible; no legacy '
          'promotion. .78only,16GiBhard/12GiBhighRAM,swap0,6GiBchildAS,two workers,sixcoreaffinity, '
          'available-RAM emergency stop. No allwidth theorem, no hardware success claim.'))
    print(dict(jobs=len(jobs)))


if __name__=='__main__':main()
