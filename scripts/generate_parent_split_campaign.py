#!/usr/bin/env python3
"""Deduplicate decoder orbits but retain distinct inherited split charts."""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.probe_parent_weight_split import split_seed
from scripts.generate_mixed_interval_chart_probes import canonical_unit_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-directory',type=Path,required=True)
    parser.add_argument('--manifest',type=Path,required=True)
    args=parser.parse_args()
    entry=load_modular_cache()[23,1,False]
    width=entry[0]+entry[1]
    geometries={}
    for count in (1,2):
        for split in itertools.combinations(range(width),count):
            candidate=split_seed(23,entry,split)
            key=canonical_unit_pair(23,candidate['left_basis'],candidate['right_basis'])
            geometries.setdefault(key,[]).append(split)
    out=args.output_directory
    jobs=[dict(name='split_regressions',threads=1,args=['-m','pytest','tests/test_parent_weight_split.py','-q']),
          dict(name='modulo3_split_method_control',threads=1,args=['scripts/probe_parent_weight_split.py',
              '--modulus','3','--split','0','--max-seconds','20','--cap','2',
              '--output',(out/'modulo3_split_method_control.json').as_posix()])]
    for index,(key,splits) in enumerate(geometries.items()):
        name=f'prime23_split_orbit_{index:03d}'
        command=['scripts/probe_parent_weight_split.py','--modulus','23','--max-seconds','20','--cap','2',
                 '--output',(out/f'{name}.json').as_posix()]
        for split in splits:
            command.extend(['--split',*map(str,split)])
        jobs.append(dict(name=name,threads=1,args=command,decoder_orbit=key,inherited_charts=splits))
    atomic_json(args.manifest,dict(output_directory=out.as_posix(),jobs=jobs,
        raw_parent_splits=sum(map(len,geometries.values())),unique_decoder_orbits=len(geometries),
        maximum_total_variables=12,auxiliary_bits=0,constructive_feasibility_before_coefficient_polish=True,
        scope='all single/two equal-half splits of the verified23parent, only inherited charts; not all radices'))
    print(json.dumps(dict(jobs=len(jobs),unique_orbits=len(geometries),raw_splits=sum(map(len,geometries.values())))))


if __name__=='__main__':
    main()
