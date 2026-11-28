"""Recover semantic cuts after an operational failure, never a proof claim.

Bind to the preceding audited problem and independently rebuild the saved
CNF. Originals remain unchanged. A recovered checkpoint is UNKNOWN even
when its last backend observation happened to be UNSAT.
"""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
import numpy as np
from scripts.audit_nonroot_embedding import reconstruct_cnf
from scripts.proof_streaming import file_sha256
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(base,output):
    from pysat.formula import CNF
    previous=base/'round1178';failed=base/'round1182'
    summary=json.loads((failed/'campaign_summary.json').read_text())
    if summary['status']!='complete_with_failed_jobs':raise ValueError('expected observed terminal failed batch')
    moments=base/'round1163/matched.json';source=base/'round1153/native.json';orbits=base/'round1169/orbits.json'
    M=json.loads(moments.read_text());S=json.loads(source.read_text());O=json.loads(orbits.read_text())
    n=S['core_variables'];bits=((np.asarray(S['complete_good_zero_words'],dtype=np.uint64)[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    G=(np.column_stack([np.ones(len(bits),dtype=np.int64),bits])@np.asarray(M['feature_forms'],dtype=np.int64).T)^np.asarray(M['feature_polarities'],dtype=np.int64)
    if np.any((G!=0)&(G!=1)):raise ValueError('source coordinates not Boolean')
    recovered=[]
    for job in summary['jobs']:
        if job['returncode']==0:continue
        index=int(job['name'].rsplit('orbit',1)[1]);original=previous/f'orbit{index}.json';partial=failed/f'orbit{index}.json'
        old=json.loads(original.read_text());new=json.loads(partial.read_text())
        binding=dict(source_checkpoint_sha256=file_sha256(source),moment_report_sha256=file_sha256(moments),orbit_catalog_sha256=file_sha256(orbits),orbit_index=index)
        if any(old.get(k)!=v for k,v in binding.items()):raise ValueError('original problem binding differs')
        entry=O['entries'][index]
        if new['template_coefficients']!=entry['coefficients']or new['anchor_slot']!=entry['anchor_slot']:raise ValueError('failed template differs')
        for key in ('mandatory_feature','template_coefficients','anchor_slot','feature_count','good_rows','distinct_features_required'):
            if old[key]!=new[key]:raise ValueError('failed checkpoint is a different problem')
        rows=new['enforced_care_rows']
        if(len(set(rows))!=len(rows)or any(type(r)is not int or not 0<=r<len(G)for r in rows)
                or not set(old['enforced_care_rows']).issubset(rows)):raise ValueError('semantic constraints were changed/lost')
        cnf=reconstruct_cnf(G,new['mandatory_feature'],new['template_coefficients'],new['anchor_slot'],rows)
        stored=CNF(from_file=str(partial.with_suffix('.cnf')))
        if(stored.nv!=cnf.nv or stored.clauses!=cnf.clauses or cnf.nv!=new['CNF_variables']
                or len(cnf.clauses)!=new['CNF_clauses']):raise ValueError('failed semantic CNF cannot be reconstructed')
        destination=output/f'orbit{index}.json'
        if destination.exists():raise ValueError('never overwrite a recovered checkpoint')
        new.update(binding,status='fixed_cell_embedding_SAT_unresolved_NOT_infeasibility',
            format='cryptoqubo.operational-failure-semantic-checkpoint-recovery.v1',
            recovery_original_sha256=file_sha256(original),recovery_failed_sha256=file_sha256(partial),
            recovery_failed_CNF_sha256=file_sha256(partial.with_suffix('.cnf')),
            recovery_failure='proof serialization MemoryError; NOT scientific infeasibility',
            recovery_semantic_CNF_independently_rebuilt=True,no_proof_claim_recovered=True,
            public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False)
        atomic_json(destination,new);recovered.append(dict(orbit=index,care_rows=len(rows),file=destination.as_posix()))
    atomic_json(output/'recovery.json',dict(status='failed_semantic_CNF_checkpoints_recovered_without_proof_claims',checkpoints=recovered))
    print('recovered',recovered,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--base',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.base,a.output)
