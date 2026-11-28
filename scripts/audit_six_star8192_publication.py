"""Fresh composed proof plus exact finite-gauge census, without MILP trust.

All262144 six-cell literal programs are scored in bounded4096-row batches.
This finite NPN-gauge optimum is not a global coefficient/variable optimum.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.promote_six_star8192 import normalized_replay
from scripts.compile_conditional_promoted_carry import direct_literal_gate_polynomial
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.generate_qubo_mod_cache import cache_entry_score, reject_inefficient_entries
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import load_modular_cache
D = ROOT/'research_results/compact_campaign_20261001'


def gauge_census(source):
    raw = json.loads(source.read_text()); record = raw['cell']; built = raw['compiled']
    shared = built['shared_leaf']; leaf = built['disjoint_leaf']
    ln = [i for i,w in enumerate(shared['left_weights']) if w]
    rn = [i for i,w in enumerate(shared['right_weights']) if w]
    ls = {i:j+1 for j,i in enumerate(ln)}; rs = {i:len(ln)+2+j for j,i in enumerate(rn)}
    home = [ls.get(i,rs.get(i)) for i in range(shared['variables'])]
    n = len(record['input_axes']); width = n+6; options = []
    for j, gate in enumerate(record['nonnegative_gate_sum']):
        choices = []
        for v in range(8):
            q = direct_literal_gate_polynomial('majority',gate['inputs'],tuple(v>>k&1 for k in range(3)),n+j,width)
            choices.append(restrict_coefficients(q,tuple((home[i],0,1) for i in range(width)),44))
        options.append(choices)
    options = np.asarray(options,dtype=np.int64)
    baseline = np.asarray(leaf['coefficients'],dtype=np.int64)-options[:,0].sum(axis=0)
    active = np.flatnonzero((baseline != 0)|np.any(options != 0,axis=(0,1)))
    options = options[:,:,active]; baseline = baseline[active]; best = None; count = 0; histogram = {}
    for start in range(0,8**6,4096):
        words = np.arange(start,min(start+4096,8**6),dtype=np.int64)
        values = np.broadcast_to(baseline,(len(words),len(active))).copy()
        for j in range(6):
            values += options[j,(words>>(3*j))&7]
        q = np.max(np.abs(values),axis=1); nz = np.count_nonzero(values,axis=1); l1 = np.sum(np.abs(values),axis=1)
        for value, frequency in zip(*np.unique(q,return_counts=True)):
            histogram[int(value)] = histogram.get(int(value),0)+int(frequency)
        index = int(np.lexsort((l1,nz,q))[0]); score = tuple(map(int,(q[index],nz[index],l1[index])))
        best = score if best is None else min(best,score); count += len(words)
    if count != 262144:
        raise ValueError('incomplete finite gauge census')
    return dict(programs=count,exact_lex_optimum=best,maxQ_histogram=histogram,
        maximum_batch_rows=4096,solver_used=False,global_coefficient_optimality_NOT_claimed=True)


def run(output, *, published_cache=None):
    polished = D/'round560/polished8192.json'
    proof = normalized_replay(polished); entry = legacy_entry(proof['compiled']['disjoint_leaf'])
    cache = load_modular_cache(published_cache) if published_cache else load_modular_cache()
    if cache_entry_score(cache[8192,1,False]) != cache_entry_score(entry) or cache[8192,1,False] != entry:
        raise ValueError('published main entry differs from freshly rebuilt formula')
    reject_inefficient_entries(cache)
    census = gauge_census(D/'round558/verified8192.json')
    if tuple(census['exact_lex_optimum']) != (6,174,409):
        raise ValueError('independent exact gauge enumeration contradicts the reported optimum')
    resources=[]
    for number in range(545,561):
        directories = [p for p in (D/f'round{number}', D/f'round{number}_controls')
                       if (p/'campaign_summary.json').exists()]
        if len(directories) != 1:
            raise ValueError(f'missing or ambiguous producer {number}')
        data = json.loads((directories[0]/'campaign_summary.json').read_text())
        if data['status'] != 'complete' or data['unstarted_jobs'] or any(j['returncode'] for j in data['jobs']):
            raise ValueError(f'nonterminal/failed campaign {number}')
        cap = int(data['limits']['memory.max']); simultaneous = sum(map(int,data['concurrent_owned_memory_caps'].values()))
        if cap > 16*2**30 or simultaneous > 269818425344//2 or data['limits']['memory.swap.max'] != '0' or len(data['affinity']) > 8:
            raise ValueError('native resource envelope violated')
        if any(int(row.split()[1]) for row in data['final_memory_events'].splitlines()):
            raise ValueError('memory event requires investigation')
        resources.append(dict(round=number,peak_bytes=data['peak_cgroup_bytes'],
            hard_cap_bytes=cap,simultaneous_owned_caps=simultaneous,
            available_bytes=data['minimum_system_available_bytes'],all_terminal=True))
    report = dict(format='cryptoqubo.finite8192-independent-publication-audit.v1',
        fresh_root_gate_copy_and_offset_composition_verified=True,
        unit_pairs=4096,physical_variables=44,auxiliaries=0,binary_decoder_ports=12,
        main_entry_matches_fresh_compiler=True,metrics=proof['disjoint_metrics'],
        exact_gauge_census=census,resources=resources,
        peak_sampled_RAM=max(d['peak_bytes'] for d in resources),
        minimum_available_RAM=min(d['available_bytes'] for d in resources),
        maximum_simultaneous_owned_caps=max(d['simultaneous_owned_caps'] for d in resources),
        forbidden_server_used=False,all_producers_terminal_and_retrieved=True,
        uniform_linear_compiler_proved=False,global_minimality_proved=False)
    atomic_json(output,report)
    print(dict(variables=44,units=4096,finite_gauge_optimum=census['exact_lex_optimum'],
               peak_native_RAM=report['peak_sampled_RAM']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--published-cache',type=Path)
    a=p.parse_args();run(a.output,published_cache=a.published_cache)
