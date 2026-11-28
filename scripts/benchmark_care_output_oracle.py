"""Compare exact factored evaluation with the earlier bounded feature scan."""
from pathlib import Path
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.solve_streamed_carry_codebook import CareOutputOracle
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def run(source,certificate,output):
    data=json.loads(source.read_text());saved=json.loads(certificate.read_text());index=saved['case_index'];q=np.asarray(saved['integer_cell']['coefficients'],dtype=np.int64)
    started=time.monotonic();oracle=CareOutputOracle(data,index);setup=time.monotonic()-started
    started=time.monotonic();E=oracle.energies(q,integer=True);factored=time.monotonic()-started
    started=time.monotonic();k=data['outputs'];n=data['inputs'];checked=0
    for start in range(0,len(oracle.words),max(1,2048//(1<<k))):
        parents=oracle.words[start:start+max(1,2048//(1<<k))]
        words=np.asarray([w+(c<<n)for w in parents for c in range(1<<k)],dtype=np.uint64)
        _,F=features(words,n+k);old=F.astype(np.int64)@q
        if not np.array_equal(old.reshape(len(parents),1<<k),E[start:start+len(parents)]):raise ValueError('factored and original batch energies differ')
        checked+=len(words)
    baseline=time.monotonic()-started
    report=dict(format='cryptoqubo.exact-care-output-factorization-benchmark.v1',status='all_integer_energies_match',
        assignments=checked,full_feature_columns=len(q),factored_setup_seconds=setup,factored_evaluation_seconds=factored,
        baseline_batched_feature_seconds=baseline,evaluation_speedup=baseline/max(factored,1e-9),
        speedup_including_factored_setup=baseline/max(factored+setup,1e-9),
        largest_energy_array_entries=int(E.size),full_domain_feature_array_NOT_allocated=True,
        measured_domain_is_actual_care_NOT_full_Boolean_cube=True,public_catalog_mutated=False)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','certificate','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.certificate,a.output)
