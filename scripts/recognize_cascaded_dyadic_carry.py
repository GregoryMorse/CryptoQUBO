"""Recognize a compact next-carry circuit on verified dyadic witness rows."""
from pathlib import Path
import argparse,hashlib,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.modular_qubo import qubo_energy
from compiler.carry_cell_phase_search import search,replay
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(catalog,output,exponent,seconds=45):
    if output.exists():raise ValueError('fresh recognition artifact required')
    p=1<<exponent;e=load_modular_cache(catalog)[p,1,False]
    if e[7]:raise ValueError('reviewed auxiliary-free parent required')
    nx=len(e[2]);n=nx+len(e[3]);words=sorted({a|(b<<nx)for a,b,_ in e[5]})
    columns=[sum((w>>i&1)<<j for j,w in enumerate(words))for i in range(n)];carry=0;pairs=set()
    for j,word in enumerate(words):
        x=sum((word>>i&1)*w for i,w in enumerate(e[2]));y=sum((word>>(i+nx)&1)*w for i,w in enumerate(e[3]))
        if(x*y-1)%p or qubo_energy(e[6],[word>>i&1 for i in range(n)]):raise ValueError('bad source witness')
        carry|=(((x*y-1)//p)&1)<<j;pairs.add((x%p,y%p))
    if pairs!={(x,pow(x,-1,p))for x in range(1,p,2)}:raise ValueError('unit witness coverage incomplete')
    answer=search(columns,carry,len(words),seconds=seconds)
    for match in answer['matches']:replay(match,columns,carry,len(words))
    report=dict(format='cryptoqubo.cascaded-dyadic-carry-recognition.v1',source_catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),
        source_modulus=p,target_modulus=2*p,source_variables=n,source_witness_words=words,
        source_left_basis=list(e[2]),source_right_basis=list(e[3]),required_carry_truth_bits=carry,
        source_columns=columns,recognition=answer,all_saved_matches_exactly_replayed=True,
        source_witness_checks_are_NOT_a_global_QUBO_audit=True,production_catalog_mutated=False,
        new_QUBO_encoding_claimed=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);print(exponent,answer['status'],answer.get('matched_circuits'),answer.get('seconds'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--exponent',type=int,required=True);p.add_argument('--seconds',type=float,default=45);a=p.parse_args()
    run(a.catalog,a.output,a.exponent,a.seconds)
