"""Screen eight-state sum-of-three ternary products with joint readout bits."""

import argparse
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_carry_layer import local_states
from compiler.ternary_shifted_series import _program, signed_trit_product_states
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_ternary_joint_carries import screen
from scripts.search_two_state_ternary_mod9 import replay_rejection


WINDOW = ((2,7),(3,6),(4,5))


def borrowed_ports():
    """All already allocated nonlinear pair states on the six private trits."""
    _,_,_,records,_=_program(11,3)
    trits=set(sum(WINDOW,()))
    return [(i,j,ports)
            for (i,j),ports in records.items() if i in trits and j in trits and (i,j) not in WINDOW]


def care_samples(borrowed=False):
    local=local_states()
    links=borrowed_ports() if borrowed else ()
    raw, old, total = [],[],[]
    for pts in product(local,repeat=3):
        bits=[v for rec,_ in pts for v in rec[:4]]
        vals = dict(zip(sum(WINDOW,()),zip(bits[::2],bits[1::2]),strict=True))
        for i,j,ports in links:
            b,c=vals[i]; d,e=vals[j]
            h,k,C=signed_trit_product_states((1,b,c,1-d,e))
            g=int(1+b+1-e>=2)
            bits.extend(v for port,v in zip(ports,(h,k,C,g),strict=True) if port is not None)
        raw.append(bits)
        old.append([v for rec,C in pts for v in (*rec[4:],C)])
        total.append(sum((rec[1]-rec[0])*(rec[3]-rec[2]) for rec,_ in pts))
    return tuple(np.asarray(w,dtype=np.int64) for w in (raw,old,total))


def face(raw,old,total,kept,code,target_bit):
    counts = ((np.asarray(code,dtype=np.int64)[total+3,None])>>np.arange(3))&1
    B = np.c_[raw,old[:,kept],counts]
    sign=1-2*counts[:,target_bit]
    return sign[:,None]*np.c_[np.ones(len(B),dtype=np.int64),
                            np.delete(B,raw.shape[1]+len(kept)+target_bit,axis=1)]


def sum_codes(all_affine):
    """Enumerate ternary modulus-nine linear readouts of the signed sum.

    Complementing each bit and then permuting the three bits normalizes
    nonzero weights to the sorted range 1..4, without restricting the offset.
    Only deterministic sections depending on the sum are enumerated here.
    """
    if not all_affine:
        for offset in (3,4):
            yield (1,2,4),(-offset)%9,tuple(range(offset-3,offset+4))
        return
    for weights in combinations_with_replacement(range(1,5),3):
        codes = [sum((w>>j&1)*t for j,t in enumerate(weights)) for w in range(8)]
        for offset in range(9):
            opts = [[i for i,w in enumerate(codes) if (w+offset-s)%9==0]
                    for s in range(-3,4)]
            if all(opts):
                for section in product(*opts):
                    yield weights,offset,section


def run(seconds,all_affine=False,borrowed=False):
    raw,old,total=care_samples(borrowed)
    rows=[]
    codes=tuple(sum_codes(all_affine))
    bank={}
    for profile,kept in product(range(len(codes)),combinations(range(9),5)):
        _,_,code=codes[profile]
        tested=[]
        for bit in (0,1,2):
            sig=code,kept,bit
            if sig not in bank:
                H=face(raw,old,total,kept,code,bit)
                b=np.ones(len(H),dtype=np.int64)
                bank[sig]=screen(H,b,[],seconds)
            info=bank[sig]
            row=dict(bit=bit,lp_status=info['lp_status'],certificate=info['certificate'])
            tested.append(row)
            if row['certificate']:
                break
        rows.append(dict(code=profile,guides=kept,screens=tested))
    surviving=[r for r in rows if not any(x['certificate'] for x in r['screens'])]
    return dict(status='guide_section_output_flip_screen',promised_rows=len(raw),records=rows,
                all_affine_sum_codes=all_affine,codes=codes,
                borrowed_cross_states=borrowed,borrowed_ports=borrowed_ports() if borrowed else (),
                profiles=len(rows),exact_rejections=len(rows)-len(surviving),survivors=surviving)


def replay(report):
    raw,old,total=care_samples(report.get('borrowed_cross_states',False))
    if report['promised_rows']!=len(raw):
        raise ValueError('sample census differs')
    codes=tuple(sum_codes(report['all_affine_sum_codes']))
    if json.loads(json.dumps(codes))!=json.loads(json.dumps(report['codes'])):
        raise ValueError('sum-code census differs')
    keys=set(product(range(len(codes)),combinations(range(9),5)))
    excluded=0
    for row in report['records']:
        profile,kept=row['code'],tuple(row['guides'])
        keys.remove((profile,kept))
        count=0
        for info in row['screens']:
            cert=info['certificate']
            if not cert:
                continue
            H=face(raw,old,total,kept,codes[profile][2],info['bit'])
            replay_rejection(H,np.ones(len(H),dtype=np.int64),np.empty((0,H.shape[1]),dtype=np.int64),cert)
            count+=1
        excluded+=bool(count)
    if keys or excluded!=report['exact_rejections']:
        raise ValueError('missing or incorrect profile verdict')
    return excluded


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,choices=range(1,10),default=3)
    p.add_argument('--all-affine-codes',action='store_true')
    p.add_argument('--borrow-cross',action='store_true')
    p.add_argument('--replay',action='store_true')
    a=p.parse_args()
    if a.replay:
        print('EXACT REPLAY',replay(json.loads(a.output.read_bytes())),flush=True)
        sys.exit(0)
    if a.output.exists():
        p.error('fresh output required')
    r=run(a.seconds,a.all_affine_codes,a.borrow_cross)
    replay(r)
    atomic_json(a.output,r)
    print('exact rejected guide sections',r['exact_rejections'],'of',r['profiles'],flush=True)
    print('affine sum codes',len(r['codes']),'surviving profiles',len(r['survivors']),flush=True)
