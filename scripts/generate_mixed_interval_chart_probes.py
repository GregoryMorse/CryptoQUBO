#!/usr/bin/env python3
"""Targeted mixed parent decoders, with exact unit/port/side orbit dedup.

The radix grammar proves coverage only. A right-side unit scaling converts
xy=k into xy=1 without changing the energy coefficients. Neither this
arithmetic identity nor an interval parent proves quadratic feasibility.
Every candidate still goes through feasibility-first whole-cube validation.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from scripts.generate_centered_interval_chart_probes import centered_interval_decoder
from scripts.polish_streaming_fixed_leaf import atomic_json


PARENTS = {
    23:((3,2),(5,1),(7,1)),
    29:((3,2),(5,1),(7,1)),
    43:((3,2),(3,3),(5,2)),
    83:((3,3),(5,2),(7,2)),
    97:((3,3),(5,2),(7,2)),
    243:((3,4),(7,2),(11,2)),
}


def canonical_unit_pair(modulus,left,right):
    """Invariant under (L,R)->(uL,u^-1R), port permutations and exchange.

    These are decoder-preserving equivalences, not heuristic signatures.
    Offsets are absent by contract; affine encodings must not use this key
    without also transforming their offsets.
    """
    if (not isinstance(modulus,int) or not 2 <= modulus <= 512
        or not left or not right or len(left)+len(right) > 20
        or any(int(w) != w or not int(w) % modulus for w in (*left,*right))):
        raise ValueError('bounded zero-offset radix pair required')
    images=[]
    for unit in range(1,modulus):
        if math.gcd(unit,modulus) != 1:
            continue
        inverse = pow(unit,-1,modulus)
        a = tuple(sorted(unit*int(w) % modulus for w in left))
        b = tuple(sorted(inverse*int(w) % modulus for w in right))
        images.append((a,b) if a <= b else (b,a))
    return modulus,min(images)


def candidate_decoders(targets=(23,29,43,83,97,243),excluded=()):
    seen=set(excluded)
    for modulus in targets:
        parents=[centered_interval_decoder(modulus,base,exponent,maximum_side_bits=10)
                 for base,exponent in PARENTS[modulus]]
        for first,second in itertools.combinations_with_replacement(range(len(parents)),2):
            a,b = parents[first],parents[second]
            for k in (1,2,3,4,5):
                if math.gcd(k,modulus) != 1:
                    continue
                left=tuple(a['left_basis'])
                right=tuple(sorted(w*pow(k,-1,modulus) % modulus for w in b['right_basis']))
                if len(left)+len(right) > 20:
                    continue
                key=canonical_unit_pair(modulus,left,right)
                if key in seen:
                    continue
                seen.add(key)
                yield dict(format='cryptoqubo.free-radix-decoder.v1',mode='product',modulus=modulus,
                    target=1,left_basis=left,right_basis=right,auxiliary_bits=0,
                    decoder_coverage_proved=True,quadratic_feasibility_proved=False,
                    origin_family=dict(left_parent=a['origin_family'],right_parent=b['origin_family'],
                        original_target=k,right_unit_multiplier=pow(k,-1,modulus),
                        exact_target_one_normalization=True,orbit_key=key,
                        excluded_orbits_are_sampled_not_proved_infeasible=True))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--targets',type=int,nargs='+',default=list(PARENTS))
    parser.add_argument('--output-directory',type=Path,required=True)
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--previous-directory',type=Path)
    parser.add_argument('--seconds',type=float,default=15)
    args=parser.parse_args()
    if any(p not in PARENTS for p in args.targets) or not 5 <= args.seconds <= 60:
        parser.error('explicit finite targets and 5..60 seconds per case required')
    excluded=set()
    if args.previous_directory:
        for path in sorted(args.previous_directory.glob('*_decoder.json')):
            old=json.loads(path.read_text())
            excluded.add(canonical_unit_pair(int(old['modulus']),old['left_basis'],old['right_basis']))
    jobs=[dict(name='mixed_decoder_and_kernel_regressions',threads=1,args=[
        '-m','pytest','tests/test_mixed_interval_chart_probes.py',
        'tests/test_embedding_integer_kernel.py','-q'])]
    # Existing tiny base is a method control, never a new catalog claim.
    control=centered_interval_decoder(9,3,1)
    control['method_control']=True
    decoders=[control,*candidate_decoders(args.targets,excluded)]
    decoders.sort(key=lambda d:(int(not d.get('method_control')),len(d['left_basis'])+len(d['right_basis']),
                               d['modulus'],d['left_basis'],d['right_basis']))
    for index,decoder in enumerate(decoders):
        name=f"mixed_{index:03d}_n{decoder['modulus']}_w{len(decoder['left_basis'])+len(decoder['right_basis'])}"
        source=args.output_directory/f'{name}_decoder.json'
        output=args.output_directory/f'{name}_streaming.json'
        atomic_json(source,decoder)
        jobs.append(dict(name=name,threads=1,args=['scripts/probe_streaming_chart_benders.py',
            '--decoder',source.as_posix(),'--zero-field','--exact-circuit-rays','--iterations','64',
            '--max-seconds',str(args.seconds),'--output',output.as_posix()]))
    # Do not assume every good chart has zero Ising fields: sample the smallest
    # genuinely mixed 23/29 decoders once more with that restriction removed.
    for decoder in decoders:
        if decoder['modulus'] not in (23,29) or decoder['left_basis']==decoder['right_basis']:
            continue
        if len(decoder['left_basis'])+len(decoder['right_basis']) > 11:
            continue
        index=decoders.index(decoder)
        stem=f"mixed_{index:03d}_n{decoder['modulus']}_w{len(decoder['left_basis'])+len(decoder['right_basis'])}"
        jobs.append(dict(name=stem+'_freefield',threads=1,args=['scripts/probe_streaming_chart_benders.py',
            '--decoder',(args.output_directory/f'{stem}_decoder.json').as_posix(),'--exact-circuit-rays',
            '--iterations','64','--max-seconds',str(args.seconds),'--output',
            (args.output_directory/f'{stem}_freefield_streaming.json').as_posix()]))
    atomic_json(args.manifest,dict(output_directory=args.output_directory.as_posix(),jobs=jobs,
        unique_decoder_orbits=len(decoders)-1,excluded_sampled_orbits=len(excluded),
        scope='finite mixed parent/unit grammar; coverage proved, separator feasibility not assumed',
        auxiliary_bits=0,feasibility_before_coefficient_polish=True))
    print(json.dumps(dict(jobs=len(jobs),unique_decoder_orbits=len(decoders)-1,
                         excluded_sampled_orbits=len(excluded))))


if __name__=='__main__':
    main()
