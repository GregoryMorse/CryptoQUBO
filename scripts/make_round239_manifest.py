"""Generate the bounded context-refinement probe; no public catalog writes."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    output=ROOT/'research_results/compact_campaign_20261001/round239_manifest.json'
    directory='research_results/compact_campaign_20261001/round239'
    jobs=[dict(name='context_semantics_controls',threads=1,args=['-m','pytest','-q','tests/test_dyadic_quarter_window.py']),
          dict(name='context_source_control',threads=1,args=['scripts/search_dyadic_quarter_window.py','--layout','control',
               '--context-nodes','8','--seconds','15','--output',f'{directory}/control.json'])]
    # All16existing raw/majority signals, both inequivalent112quarter offsets.
    for offset in range(2):
        for node in range(16):
            jobs.append(dict(name=f'context_{node}_offset{offset}',threads=1,args=[
                'scripts/search_dyadic_quarter_window.py','--context-nodes',str(node),
                '--offset',str(offset),'--seconds','12','--output',f'{directory}/c{node}_u{offset}.json']))
    atomic_json(output,dict(output_directory=directory,jobs=jobs,scope=
        'Refine the16old terminal signatures by each existing signal individually, no added ports. '
        'Two112quarter offsets. Real unbounded feasibility first, exact whole-cube integer validation before any SAT. '
        'No coefficient-cap sweep or repeated grouped-only search. Twelve-second unknowns remain unknown. '
        'Only.78,16GiBhard aggregateRAM,6GiBchildAS,swap0,sixcores,two workers.'))
    print(dict(output=str(output),jobs=len(jobs)))


if __name__=='__main__':main()
