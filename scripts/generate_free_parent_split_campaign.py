#!/usr/bin/env python3
"""Finite fresh representative searches over deduplicated feasible split decoders."""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from scripts.generate_mixed_interval_chart_probes import canonical_unit_pair
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_parent_weight_split import split_seed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--output-directory', type=Path, required=True)
    args = parser.parse_args()
    entry = load_modular_cache()[23, 1, False]
    width = entry[0] + entry[1]
    geometries = {}
    for count in (1, 2):
        for split in itertools.combinations(range(width), count):
            candidate = split_seed(23, entry, split)
            key = canonical_unit_pair(23, candidate['left_basis'], candidate['right_basis'])
            geometries.setdefault(key, []).append(split)
    jobs = []
    for index, (key, splits) in enumerate(geometries.items()):
        # Source representative charts now impose no constraints, so one
        # representative decoder per exact reciprocal-unit orbit suffices.
        split = splits[0]
        name = f'prime23_free_split_orbit_{index:03d}_box2'
        jobs.append(dict(name=name, threads=1, decoder_orbit=key, equivalent_parent_splits=splits,
            args=['scripts/probe_free_parent_split.py', '--modulus', '23', '--split',
                  *map(str, split), '--cap', '2', '--max-seconds', '30', '--output',
                  (args.output_directory / f'{name}.json').as_posix()]))
        if index % 8 == 0:
            name = f'prime23_free_split_orbit_{index:03d}_box3'
            jobs.append(dict(name=name, threads=1, decoder_orbit=key,
                args=['scripts/probe_free_parent_split.py', '--modulus', '23', '--split',
                      *map(str, split), '--cap', '3', '--max-seconds', '30', '--output',
                      (args.output_directory / f'{name}.json').as_posix()]))
    atomic_json(args.manifest, dict(output_directory=args.output_directory.as_posix(), jobs=jobs,
        unique_decoder_orbits=len(geometries), raw_parent_splits=sum(map(len, geometries.values())),
        maximum_total_variables=12, auxiliary_bits=0, inherited_representatives_pinned=False,
        constructive_feasibility_before_coefficient_polish=True,
        scope='all55 equal-half one/two splits of the verified23 parent, all representatives at each decoder; finite thirty-second coefficient boxes, no global infeasibility claim'))
    print(f'{len(jobs)} bounded jobs, {len(geometries)} distinct guaranteed-feasible decoder orbits')


if __name__ == '__main__':
    main()
