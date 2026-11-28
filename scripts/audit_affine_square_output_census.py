"""Independent direct-set census of all zero-offset sorted output radices.

Compare with every zero-offset literal gauge of the producer's COMPLETE
affine half-weight census. No modular bit rotations are used here.
"""
from pathlib import Path
from itertools import combinations_with_replacement
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from compiler.quadratic_residue_cover_bounds import output_width_lower_bound


def image(weights,p):
    values=[0]
    for w in weights:values +=[(v+w)%p for v in values]
    return values


def run(census,output,seconds=180):
    started=time.monotonic();deadline=started+seconds;C=json.loads(census.read_text());records=[]
    for p,width in((13,3),(23,4),(29,4),(31,4),(37,5),(41,5),(43,5),(47,5)):
        required={x*x%p for x in range(p)};expected=None
        source=next((r for r in C['records']if r['modulus']==p and r['output_width']==width),None)
        if source:
            if len(source['retained_best'])!=source['affine_covers']:raise ValueError('producer output-cover list was truncated')
            expected=set()
            for c in source['retained_best']:
                for w,v in enumerate(image(c['basis'],p)):
                    if(v+c['offset'])%p:continue
                    expected.add(tuple(sorted((1-2*(w>>j&1))*weight%p for j,weight in enumerate(c['basis']))))
        found=set();tested=0;complete=True
        for basis in combinations_with_replacement(range(1,p),width):
            if tested%4096==0 and time.monotonic()>=deadline:complete=False;break
            tested+=1
            if required.issubset(image(basis,p)):found.add(basis)
        if complete and expected is not None and found!=expected:raise ValueError('direct output cover census disagrees with affine canonical enumeration')
        records.append(dict(modulus=p,width=width,complete=complete,weight_multisets_tested=tested,zero_offset_covers=len(found),
            producer_affine_census_independently_matched=expected is not None and complete,
            zero_offset_radices=[list(b)for b in sorted(found)],proved_width_lower_bound=output_width_lower_bound(p)))
        atomic_json(output,dict(status='independent_output_census_in_progress',records=records))
        if not complete:break
    report=dict(status='independent_direct_square_output_census_complete'if all(r['complete']for r in records)and len(records)==8 else'bounded_output_census_unresolved',
        source_census_sha256=hashlib.sha256(census.read_bytes()).hexdigest(),records=records,seconds=time.monotonic()-started,
        no_QUBO_feasibility_or_full_linear_compiler_claim=True)
    atomic_json(output,report);print([(r['modulus'],r['width'],r['zero_offset_covers'],r['complete'])for r in records],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('census','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=180);a=p.parse_args();run(a.census,a.output,a.seconds)
