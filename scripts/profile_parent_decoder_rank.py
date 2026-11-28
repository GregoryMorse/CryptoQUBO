"""Exact injectivity diagnostic for same-label modular decoder re-embeddings.

If the parent care design [1,x] has full column rank overF2,an odd square
minor is a unit modulo every power of2,so a decoder for the same residue
labels is UNIQUE modulo the chosen2-power. Rank deficiency is only a prompt
to investigate kernel changes,not proof that any useful next carry exists.
"""
from pathlib import Path
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan,_column
from scripts.polish_streaming_fixed_leaf import atomic_json


def profile(source):
    b=audited_active_core(source);words=b['selected'];n=b['width']
    columns=((1<<len(words))-1,*(_column(w>>i&1 for w in words) for i in range(n)))
    rank=len(BinarySpan(columns).basis)
    return dict(modulus=b['modulus'],active_coordinates=n,care_rows=len(words),
        affine_columns=n+1,exact_GF2_rank=rank,defect=n+1-rank,
        same_label_decoder_unique_mod_every_power_of_two=(rank==n+1),
        semantic_changing_maps_such_as_fractional_translations_NOT_excluded=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    d=json.loads(a.sources.read_text());rows=[profile(s) for s in d['sources']]
    atomic_json(a.output,dict(format='cryptoqubo.exact-parent-decoder-rank.v1',profiles=rows,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False))
    print(rows,flush=True)
