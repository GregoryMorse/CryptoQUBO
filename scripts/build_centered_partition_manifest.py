#!/usr/bin/env python3
"""Generate the finite one-port-exchange neighborhood of the verified p23 split."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def manifest(output_directory):
    left=(0,1,2,3,4,5,7);right=tuple(i for i in range(13) if i not in left)
    jobs=[]
    for outgoing in left:
        for incoming in right:
            child=sorted((set(left)-{outgoing})|{incoming})
            name=f'exact25_swap_{outgoing}_{incoming}'
            jobs.append(dict(name=name,threads=1,args=['scripts/enumerate_centered_decoder_labels.py',
                '--modulus','25','--seconds','10','--left-indices',*map(str,child),
                '--output',f'{output_directory}/{name}.json']))
    return dict(output_directory=output_directory,jobs=jobs,
        scope='42 one-port exchanges around the verified23 decoder partition; fixed13-variable maxQ2 geometry at25; normalized first right weight must be a unit. Scoped finite candidate search, not all decoders or a recurrence.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-directory',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    atomic_json(args.output,manifest(args.output_directory))
