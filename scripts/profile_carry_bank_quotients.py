"""Exact intersections and quotient classes of the two finite carry banks."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json


def profile(old_columns,new_columns,target):
    old=BinarySpan(tuple(old_columns));new=BinarySpan(tuple(new_columns))
    a=Counter(old.reduce(c)[0] for c in new_columns);b=Counter(new.reduce(c)[0] for c in old_columns)
    old_to_new=len(BinarySpan(tuple(a)).basis);new_to_old=len(BinarySpan(tuple(b)).basis)
    if len(old.basis)+old_to_new!=len(new.basis)+new_to_old:raise ValueError('inconsistent exact union-space dimensions')
    return dict(old_rank=len(old.basis),new_rank=len(new.basis),union_rank=len(old.basis)+old_to_new,
        old_is_subspace_of_new=not new_to_old,new_is_subspace_of_old=not old_to_new,
        new_mod_old_quotient_rank=old_to_new,old_mod_new_quotient_rank=new_to_old,
        new_classes_mod_old=len(a),old_classes_mod_new=len(b),new_functions_inside_old_span=a.get(0,0),
        old_functions_inside_new_span=b.get(0,0),exact_function_overlap=len(set(old_columns)&set(new_columns)),
        old_functions_missing_as_individual_new_functions=len(set(old_columns)-set(new_columns)),
        new_class_size_histogram=dict(Counter(a.values())),old_class_size_histogram=dict(Counter(b.values())),
        new_nonzero_classes_independent=(len(a)-int(0 in a)==old_to_new),
        old_nonzero_classes_independent=(len(b)-int(0 in b)==new_to_old),
        target_in_both_spans=not old.reduce(target)[0] and not new.reduce(target)[0])


def run(old_path,new_path,output):
    started=time.monotonic();old=json.loads(old_path.read_text())
    with np.load(new_path,allow_pickle=False) as f:
        if str(f['root_source_sha256'])!=hashlib.sha256(old_path.read_bytes()).hexdigest():raise ValueError('bank sources differ')
        new=[int.from_bytes(row.astype('<u8').tobytes(),'little') for row in f['quotients']]
        target=int.from_bytes(f['target'].astype('<u8').tobytes(),'little')
    if old['target_affine_quotient']!=target:raise ValueError('different actual arithmetic carry quotient')
    columns=[e['quotient'] for e in old['coordinate_bank']];result=profile(columns,new,target)
    result.update(format='cryptoqubo.exact-carry-bank-quotient-profile.v1',status='exact_finite_bank_intersections_verified',
        old_bank_sha256=hashlib.sha256(old_path.read_bytes()).hexdigest(),new_bank_sha256=hashlib.sha256(new_path.read_bytes()).hexdigest(),
        old_functions=len(columns),new_functions=len(new),public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
        feasibility_or_minimum_weight_NOT_inferred=True,seconds=time.monotonic()-started)
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--old',type=Path,required=True);p.add_argument('--new',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.old,a.new,a.output)
