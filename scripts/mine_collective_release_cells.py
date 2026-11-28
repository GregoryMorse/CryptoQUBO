"""Exact native 3-inputNAE/4-variablemajority cell explanations of the release.

Enumerates the complete signed/permuted families on EXISTING coordinates.
No extra variables. A matching cell is globally nonnegative and vanishes on
the496kept teacher rows;it is NOT automatically a complete modular encoding.
"""
from itertools import combinations,product
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from scripts.verify_scalar_zero_face_exclusion import integer_energy
from scripts.polish_streaming_fixed_leaf import atomic_json


NAE=(-1,-1,-1,1,1,1,1)
MAJ=(0,0,0,3,1,1,-2,1,-2,-2,0)
CENTRAL5=(*([-2]*5),*([1]*10),3)


def mine(words,width,release_words):
    words=tuple(words);full=(1<<len(words))-1;released=set(release_words)
    target=sum(1<<j for j,w in enumerate(words) if w in released)
    if len(words)>512 or len(set(words))!=len(words) or len(released)!=16 or not released<=set(words):
        raise ValueError('complete bounded old chart and exact16-word release required')
    columns=[sum(((w>>i)&1)<<j for j,w in enumerate(words)) for i in range(width)]
    matches=[];old_cells=[];tested=0
    def record(kind,axes,flips,local,bad):
        aliases=tuple((axis,int(flip),-1 if flip else 1) for axis,flip in zip(axes,flips))
        coefficients=restrict_coefficients(local,aliases,width)
        item=dict(kind=kind,axes=axes,flips=flips,coefficients=coefficients)
        if bad==0:old_cells.append(item);return
        energies=[integer_energy(coefficients,w,width) for w in release_words]
        if len(set(energies))!=1 or energies[0]<=0:raise ValueError('candidate contradicts the exact common release invariant')
        item['common_release_energy']=energies[0];matches.append(item)
    for axes in combinations(range(width),3):
        for fb,fc in product((0,1),repeat=2):
            a=columns[axes[0]];b=columns[axes[1]]^(full if fb else 0);c=columns[axes[2]]^(full if fc else 0)
            bad=(a&b&c)|((a^full)&(b^full)&(c^full));tested+=1
            if bad in (0,target):record('signed_NAE3',axes,(0,fb,fc),NAE,bad)
    for axes in combinations(range(width),4):
        for out in axes:
            inputs=tuple(i for i in axes if i!=out)
            for fb,fc,fo in product((0,1),repeat=3):
                a=columns[inputs[0]];b=columns[inputs[1]]^(full if fb else 0);c=columns[inputs[2]]^(full if fc else 0)
                expected=(a&b)|(a&c)|(b&c);actual=columns[out]^(full if fo else 0);bad=expected^actual;tested+=1
                if bad in (0,target):record('signed_MAJ3_output',(*inputs,out),(0,fb,fc,fo),MAJ,bad)
    for axes in combinations(range(width),5):
        for suffix in product((0,1),repeat=4):
            flips=(0,*suffix);low=0;high=0
            for axis,flip in zip(axes,flips):
                value=columns[axis]^(full if flip else 0);high^=low&value;low^=value
            # For five inputs, count2/3 is exactly bit1=1 of the count mod4.
            bad=high^full;tested+=1
            if bad in (0,target):record('signed_central5_count2or3',axes,flips,CENTRAL5,bad)
    return dict(tested=tested,matching_release_cells=matches,old_chart_zero_cells=old_cells)


def run(face_proof,mode_proof,output):
    started=time.monotonic();face=json.loads(face_proof.read_text());mode=json.loads(mode_proof.read_text())
    result=mine(face['zero_face']['selected_zero_words'],face['core_decoder']['width'],mode['released_words'])
    result.update(format='cryptoqubo.collective-release-small-cell-census.v1',source_face_sha256=hashlib.sha256(face_proof.read_bytes()).hexdigest(),
        mode_sha256=hashlib.sha256(mode_proof.read_bytes()).hexdigest(),status='exact_3NAE_4MAJ_5central_family_census_ONLY',
        public_catalog_mutated=False,complete_modular_leaf_and_uniform_compiler_NOT_claimed=True,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(tested=result['tested'],release_cells=len(result['matching_release_cells']),
        old_cells=len(result['old_chart_zero_cells']),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('face-proof','mode-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.face_proof,a.mode_proof,a.output)
