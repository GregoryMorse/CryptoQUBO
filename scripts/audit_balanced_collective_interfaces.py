"""Replay symmetric top-phase accounting and every candidate arithmetic pair.

These are candidate interfaces,NOT feasible relation cells or catalog leaves.
The independent parent certificate is fixed;the45projected output teachers
may all be infeasible. This audit establishes only exact arithmetic coverage
and honest total-variable accounting if such a carry relation is constructed.
"""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase
from sat_qubo.modular_qubo import _covered_residues
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,reference,output):
    data=json.loads(source.read_text());proved=json.loads(reference.read_text())
    if (data['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or data['parent_case']!=proved['case']or data['source']!=proved['shared_leaf']
            or proved['status']!='complete_integer_leaf_independently_verified'):
        raise ValueError('explicit verified latest parent binding required')
    base=dict(proved['case'],selected=proved['native_audit']['all_zero_words']);g=promoted_geometry(base)
    if tuple(g['words'])!=tuple(data['input_words']):raise ValueError('candidate care omits an actual parent zero')
    n=base['width']+1;M=g['modulus'];groups={};checks=[]
    for i,v in enumerate(data['variants']):
        phase=v['phase'];balanced=balance_promoted_top_phase(base,phase,4);case=balanced['normalized_decoder'];pairs=set()
        for j,(word,code)in enumerate(zip(data['input_words'],v['output_codes'])):
            affine=phase[0]
            for k,p in enumerate(phase[1:]):affine^=p*(word>>k&1)
            if affine^(code.bit_count()&1)!=(g['carry']>>j&1):raise ValueError('candidate output parity/carry identity changed')
            full=word+(code<<n)
            a,b=tuple((case[s+'_offset']+sum(w*(full>>k&1)for k,w in enumerate(case[s+'_weights'])))%M for s in ('left','right'))
            if a*b%M!=1:raise ValueError('balanced decoded product is not inverse')
            pairs.add((a,b))
        key=tuple(phase)
        if key not in groups:
            expanded={((a-(M//8)*t)%M,(b+(M//8)*t)%M)for a,b in pairs for t in range(8)}
            if expanded!={(a,pow(a,-1,M))for a in range(1,M,2)}:raise ValueError('candidate arithmetic interface is incomplete')
            for side in ('left','right'):
                high=(M//8,M//4,M//2)
                if side=='left':high=tuple(-a%M for a in high)
                if _covered_residues(M,(case[side+'_offset'],*case[side+'_weights'],*high))!=frozenset(range(M)):
                    raise ValueError('balanced residue DP incomplete')
            groups[key]=dict(phase=phase,right_lift_phase=balanced['right_lift_phase'],
                effective_left_lift_phase=balanced['effective_left_lift_phase'],unit_pairs=len(expanded),
                child_disjoint_ports=balanced['child_disjoint_ports'],increment=balanced['increment'],
                saved_COPY_ports=balanced['saved_phase_activation_COPY_ports'],full_residue_DP_verified=True)
        checks.append(dict(variant=i,phase_group=list(groups).index(key),all1024chosen_codes_arithmetically_verified=True))
    report=dict(format='cryptoqubo.balanced-candidate-interface-audit.v1',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        parent_reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        conditional_port_increment_formula='2+number_of_new_outputs,after symmetric top-phase balancing',
        all_four_outputs_counted=True,parent_variables=proved['disjoint_leaf']['existing_variables'],
        prospective_child_port_counts=sorted({r['child_disjoint_ports']for r in groups.values()}),
        phase_groups=list(groups.values()),candidate_checks=checks,
        arithmetic_interfaces_are_NOT_QUBOs=True,no_candidate_feasibility_claimed=True,
        no_catalog_mutation=True,uniform_four_output_carry_existence_NOT_proved=True)
    atomic_json(output,report);print(dict(candidate_count=len(checks),phase_groups=len(groups),
        prospective_ports=report['prospective_child_port_counts'],NOT_QUBO_feasibility=True),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.reference,a.output)
