"""Price verified experimental ternary packets through the CRT adapter."""

import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_crt_joint import JointCatalogCompiler, _price, carry_save_shared_crt_witness
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.compile_ternary_joint_window import assemble_transfer
from scripts.polish_streaming_fixed_leaf import atomic_json


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('certificate','source','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--mix-only',action='store_true',help='test the triangular binding basis without a fold')
    parser.add_argument('--tail-depths',type=int,nargs='+',choices=range(1,11),
                        help='test several common decoder tail depths')
    parser.add_argument('--opposites',action='store_true',help='also fold the opposite-sign decoder sum')
    parser.add_argument('--remainder',action='store_true',help='fold into a small modular remainder word')
    parser.add_argument('--compare-remainder',action='store_true',help='compare both types of shared fold')
    parser.add_argument('--exponent',type=int,choices=(10,11,12),default=10)
    parser.add_argument('--experimental-only',action='store_true',help='skip the live-entry comparison')
    parser.add_argument('--widths',type=int,nargs='+',choices=range(16,181),default=(36,147))
    parser.add_argument('--seed',type=lambda s:int(s,0),default=0xC0DEC0DE)
    a=parser.parse_args()
    if a.output.exists():
        parser.error('fresh receipt required')
    cert,source=[json.loads(v.read_bytes()) for v in (a.certificate,a.source)]
    words=[]
    def save(b):
        packed=np.packbits(b,axis=1,bitorder='little')
        words.extend(int.from_bytes(line.tobytes(),'little') for line in packed)
    transfer=assemble_transfer(cert,source,a.exponent,8 if a.exponent==12 else 3,
                               optimize_gauge=True,ordered_guards=True,
                               guard_certificate=cert,zero_observer=save)
    candidate=transfer['leaf'];m=candidate['modulus']
    candidate['verification']={'all_zero_words':words,
                               'unit_pairs':transfer['independent_coverage']['covered_unit_pairs']}
    candidate['ternary_shifted_series']={'exponent':a.exponent}  # enable adapter options; not a catalog certificate
    def load(modulus,*,coefficient_cap):
        if modulus!=m:
            raise ValueError('experimental loader intended for one modulus only')
        if transfer['metrics']['maxQ']>coefficient_cap:
            raise RuntimeError('candidate exceeds adapter coefficient cap')
        return candidate
    rows=[]
    for width in a.widths:
        p,q=deterministic_prime_pair(width,a.seed)
        target=p*q%m
        for name,loader in ((('guarded_packet',load),) if a.experimental_only else
                            (('live',compile_shared_inverse_leaf),('guarded_packet',load))):
            layouts=(((None,'right',target),(None,'left',pow(target,-1,m))) if a.mix_only
                     else tuple((depth,None,None) for depth in (a.tail_depths or (None,4))))
            for depth,side,scale,residue in ((*layout,use_remainder) for layout in layouts
                            for use_remainder in ((False,True) if a.compare_remainder else (a.remainder,))):
                fold=depth is not None
                model=JointCatalogCompiler(p*q,p.bit_length(),q.bit_length(),coefficient_cap=64,
                                           unit_loader=loader,shared_decoder_folds=fold,
                                           decoder_fold_tail_trits=depth,
                                           decoder_fold_opposites=fold and a.opposites,
                                           decoder_fold_remainder=fold and residue)
                try:
                    block,meta=model.build_block((m,),witnesses=True,
                        decoder_row_mixes=() if side is None else ((m,side,scale),))
                except RuntimeError as err:
                    if 'coefficient cap' not in str(err):
                        raise
                    rows.append(dict(product_bits=width,name=name,fold=fold,tail_depth=depth,mixed_side=side,
                                     remainder=fold and residue,
                                     status='over_cap',detail=str(err)))
                    continue
                witness=carry_save_shared_crt_witness(meta,p,q)
                if block.energy(witness)!=0:
                    raise ValueError('compiled adapter witness failed')
                rows.append(dict(product_bits=width,name=name,fold=fold,tail_depth=depth,mixed_side=side,
                                 remainder=fold and residue,
                                 multiplier=scale,exact_witness=True,
                                 **asdict(_price(block,meta,0,1))))
    atomic_json(a.output,dict(status='experimental_adapter_comparison',source=str(a.certificate),modulus=m,
                             decoder_fold_opposites=a.opposites,
                             decoder_fold_remainder=a.remainder,compared_fold_strategies=a.compare_remainder,
                             seed=a.seed,
                             leaf=transfer['metrics'],rows=rows))
    print(rows,flush=True)


if __name__=='__main__':
    main()
