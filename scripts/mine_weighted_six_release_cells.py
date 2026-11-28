"""Known weighted-six hypermetric cells on the existing25state coordinates.

Weighted count t=2*l0+l1+...+l5 has roots3,4;E=(t-3)(t-4)/2>=0.
Complete signed family up to simultaneous literal complementation. Since0is
a retained zero,only3or4unit literals may be complemented. One anchor per job.
These are known cut-polytope facet templates,not a claimed new inequality.
"""
from itertools import combinations
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def weighted_bad_mask(double,units,full):
    low=0;middle=double;high=0
    for value in units:
        carry=low&value;low^=value;high^=middle&carry;middle^=carry
    return ((low^middle)|(low^high^full))&full


def mine(words,width,released,anchor,*,seconds=60):
    started=time.monotonic();deadline=started+seconds;words=tuple(words);released=set(released)
    if (not 0<=anchor<width<=25 or len(words)>512 or len(released)!=16 or 0 not in words
            or 0 in released or not released<=set(words)):
        raise ValueError('bounded zero-origin old chart and exact16word release required')
    full=(1<<len(words))-1;columns=[sum(((w>>i)&1)<<j for j,w in enumerate(words)) for i in range(width)]
    target=sum(1<<j for j,w in enumerate(words) if w in released)
    release_indices=[j for j,w in enumerate(words) if w in released];kept_indices=[j for j,w in enumerate(words) if w not in released]
    sample=sorted(set(release_indices+[kept_indices[i*len(kept_indices)//48] for i in range(48)]))
    short_full=(1<<len(sample))-1;short=[sum(((words[j]>>i)&1)<<k for k,j in enumerate(sample)) for i in range(width)]
    short_target=sum(1<<k for k,j in enumerate(sample) if words[j] in released)
    flips=[tuple(int(i in selected) for i in range(5)) for count in (3,4) for selected in combinations(range(5),count)]
    old=[];matches=[];tested=0;passed_sample=0;status='complete_anchor'
    for rest in combinations((i for i in range(width) if i!=anchor),5):
        if time.monotonic()>=deadline:status='partial_deadline';break
        for suffix in flips:
            tested+=1
            small_units=[short[i]^(short_full if flip else 0) for i,flip in zip(rest,suffix)]
            bad=weighted_bad_mask(short[anchor],small_units,short_full)
            if bad not in (0,short_target):continue
            passed_sample+=1
            units=[columns[i]^(full if flip else 0) for i,flip in zip(rest,suffix)]
            bad=weighted_bad_mask(columns[anchor],units,full)
            if bad not in (0,target):continue
            axes=(anchor,*rest);signs=(0,*suffix)
            item=dict(kind='weighted6_count3or4',axes=axes,flips=signs,weights=(2,1,1,1,1,1))
            if bad==0:old.append(item);continue
            energies=[]
            for w in released:
                count=2*(w>>anchor&1)+sum((w>>i&1)^flip for i,flip in zip(rest,suffix))
                energies.append((count-3)*(count-4)//2)
            if len(set(energies))!=1 or energies[0]<=0:raise ValueError('cell violates the common release mode invariant')
            item['common_release_energy']=energies[0];matches.append(item)
    return dict(status=status,anchor=anchor,tested=tested,passed_sample=passed_sample,
        old_chart_zero_cells=old,matching_release_cells=matches,seconds=time.monotonic()-started)


def run(face_proof,mode_proof,anchor,output,*,seconds=60):
    face=json.loads(face_proof.read_text());mode=json.loads(mode_proof.read_text())
    result=mine(face['zero_face']['selected_zero_words'],face['core_decoder']['width'],mode['released_words'],anchor,seconds=seconds)
    result.update(format='cryptoqubo.weighted-six-release-cells.v1',source_face_sha256=hashlib.sha256(face_proof.read_bytes()).hexdigest(),
        source_mode_sha256=hashlib.sha256(mode_proof.read_bytes()).hexdigest(),public_catalog_mutated=False,
        known_template_source='https://comopt.ifi.uni-heidelberg.de/software/SMAPO/cut/swcut_6',
        full_leaf_and_uniform_compiler_NOT_claimed=True)
    atomic_json(output,result);print(dict(anchor=anchor,status=result['status'],tested=result['tested'],
        old_cells=len(result['old_chart_zero_cells']),release_cells=len(result['matching_release_cells']),seconds=result['seconds']),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('face-proof','mode-proof','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--anchor',type=int,required=True);p.add_argument('--seconds',type=float,default=60);a=p.parse_args()
    run(a.face_proof,a.mode_proof,a.anchor,a.output,seconds=a.seconds)
