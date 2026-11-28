"""Price over-width prime-square certificates without changing the catalog."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.shared_crt_joint import JointCatalogCompiler,_price,choose_joint_cover,joint_crt_witness
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,compile_shared_inverse_variant
from scripts.benchmark_factoring_qubos import deterministic_prime_pair
from scripts.polish_streaming_fixed_leaf import atomic_json


def largest(inventory):
    out={}
    for modulus,p in inventory.items():
        out[p]=max(modulus,out.get(p,1))
    return out


def build(bits,staged,cap,seed):
    left,right=deterministic_prime_pair(bits,seed)
    def load(m,*,coefficient_cap):
        if m in staged:
            return compile_shared_inverse_variant(staged[m],coefficient_cap=coefficient_cap)
        return compile_shared_inverse_leaf(m,coefficient_cap=coefficient_cap)
    runner=JointCatalogCompiler(left*right,left.bit_length(),right.bit_length(),coefficient_cap=cap,
                                unit_loader=load,shared_decoder_folds=True,
                                decoder_fold_tail_trits=4,decoder_fold_remainder=True)
    native=largest(runner.inventory);base=math.prod(native.values())
    for m,e in staged.items():
        if math.gcd(m,runner.target)==1 and max(map(abs,e['coefficients']))<=cap:
            runner.inventory[m]=e['prime_square_parent']['parent']['modulus']
    overlay=math.prod(largest(runner.inventory).values())
    menu=[]; prices=[]
    for m in sorted(set(native.values())|set(largest(runner.inventory).values())):
        block,meta=runner.build_block((m,))
        val=_price(block,meta,0,1)
        prices.append(dict(modulus=m,variables=val.variables,cap=val.cap))
        menu.append(val)
    cases=[]
    for name,possibles in (('native',tuple(a for a in menu if a.moduli[0] not in staged)),('overlay',tuple(menu))):
        capacity=base if name=='native' else overlay
        if capacity<runner.needed:
            cases.append(dict(name=name,status='coverage_shortfall',maximum_product=capacity))
            continue
        selection,score=choose_joint_cover(possibles,runner.inventory,runner.needed)
        H,M=runner.assemble(selection)
        z=joint_crt_witness(M,left,right)
        if H.energy(z)!=0 or math.lcm(*M['moduli'])<runner.needed or set(z)!=set(H.variables):
            raise ValueError('overlay CRT certificate failed')
        cases.append(dict(name=name,status='verified',target=runner.target,needed=runner.needed,
                          maximum_product=capacity,cover_product=math.lcm(*M['moduli']),moduli=M['moduli'],
                          variables=len(H.variables),couplers=H.num_interactions,maxQ=max(
                              max(map(abs,H.linear.values()),default=0),max(map(abs,H.quadratic.values()),default=0)),
                          exact_witness=True,score=score))
    return dict(bits=bits,prices=prices,cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('staged',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--bits',nargs='+',type=int,choices=range(24,161),default=(147,156))
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh receipt required')
    old=sha256(SHARED_CATALOG.read_bytes()).hexdigest()
    staged={v['modulus']:v for v in json.loads(a.staged.read_bytes())}
    result=[]
    for b in a.bits:
        row=build(b,staged,64,0xC0DEC0DE);result.append(row)
        if sha256(SHARED_CATALOG.read_bytes()).hexdigest()!=old:
            raise ValueError('catalog changed under benchmark')
        atomic_json(a.output,dict(catalog_sha256=old,records=result))
        print(b,row['cases'],flush=True)
