"""Fresh full semantic proof and publication of the compact42-port frontier.

Native and local replays use bounded half-cubes. A second reversed-coordinate
scan checks energies/zero words with a different split. No source proof flag
is trusted. Normalize the right signed-binary interface algebraically, then
recheck every unit pair, every COPY and all four offset faces.
"""
from copy import deepcopy
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.compile_conditional_promoted_carry import compile_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.polish_projected_six_star_core import export_audited_core
from scripts.publish_contextual_dyadic_lifts import legacy_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.generate_qubo_mod_cache import cache_entry_score,reject_inefficient_entries
from sat_qubo.shared_inverse_leaf import restrict_coefficients,metrics,binary_unit_decoder_ports
from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def replay(source):
    data=json.loads(source.read_text());record=deepcopy(data['source_cell'])
    if data['format'] not in ('cryptoqubo.projected8192-L1-regularized-recovery.v1','cryptoqubo.projected8192-rounding-box.v1','cryptoqubo.projected8192-core-polish.v1','cryptoqubo.projected8192-integer-lattice-recovery.v1'):
        raise ValueError('explicit projected8192 coefficient certificate required')
    original=compile_record(record,exact_local_minimum=True);old=original['shared_leaf'];given=data['shared_leaf']
    for key in ('modulus','target','variables','auxiliary_bits','left_offset','right_offset','left_weights','right_weights'):
        if json.loads(json.dumps(old[key]))!=given[key]:raise ValueError('source changed the proved decoder geometry')
    q=tuple(data['best_core_coefficients']);n=25
    if old['modulus']!=8192 or old['variables']!=28 or len(q)!=326 or any(type(v) is not int for v in q):
        raise ValueError('finite25-core/42-counted integer source required')
    if tuple(given['coefficients'])!=restrict_coefficients(q,tuple((i,0,1) for i in range(n)),28):
        raise ValueError('reported source polynomial differs from exact core')
    base=audited_active_core(record['source']);m=base['modulus'];M=2*m
    signed={v%M for j in range(1,13) for v in (1<<j,-(1<<j))};phase=[0]
    for w in (*base['right_weights'],m//8):
        if not w or w in signed:phase.append(0)
        elif (w+m)%M in signed:phase.append(1)
        else:raise ValueError('right decoder cannot be restored count-free')
    record['right_lift_phase']=phase;normalized=compile_record(record,exact_local_minimum=True);leaf=normalized['shared_leaf']
    if normalized['disjoint_leaf']['coefficients']!=original['disjoint_leaf']['coefficients']:
        raise ValueError('normalization changed the source polynomial')
    if len(binary_unit_decoder_ports(leaf))!=12:raise ValueError('direct12bit signed-binary decoder lost')
    case=dict(modulus=8192,width=n,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
        left_weights=leaf['left_weights'][:n],right_weights=leaf['right_weights'][:n])
    bad,audit=HalfCubeOracle(case).scan(q,exact=True)
    if bad or audit['status']!='verified':raise ValueError('fresh full integer semantic audit failed')
    # Same polynomial, reversed coordinates: different half-cube split.
    perm=tuple(reversed(range(n)));other=dict(case,left_weights=tuple(case['left_weights'][i] for i in perm),right_weights=tuple(case['right_weights'][i] for i in perm))
    pq=restrict_coefficients(q,tuple((n-1-i,0,1) for i in range(n)),n)
    bad,reversed_audit=HalfCubeOracle(other).scan(pq,exact=True)
    if bad or reversed_audit['status']!='verified':raise ValueError('independent split audit failed')
    def reverse_word(w):return sum((w>>i&1)<<(n-1-i) for i in range(n))
    if set(map(reverse_word,audit['all_zero_words']))!=set(reversed_audit['all_zero_words']):
        raise ValueError('two complete integer scans disagree on the zero set')
    case['seed']=q;shared,physical=export_audited_core(case,q,audit)
    entry=legacy_entry(physical);l,r=physical['left_basis'],physical['right_basis']
    mm=metrics(dict(variables=42,coefficients=physical['coefficients'],left_weights=(*l,*([0]*len(r))),right_weights=(*([0]*len(l)),*r)))
    if physical['existing_variables']!=42 or mm['maxQ']>16 or physical['auxiliary_bits']:
        raise ValueError('42port/0aux/maxQ16 admission failed')
    return dict(format='cryptoqubo.projected8192-independent-proof.v1',source=source.as_posix(),source_sha256=digest(source),
        normalized_source_cell=record,core_coefficients=q,core_audit=audit,reversed_coordinate_audit=reversed_audit,
        shared_leaf=shared,disjoint_leaf=physical,legacy_entry=entry,metrics=mm,
        all4096unit_pairs_and_full_residue_interfaces_verified=True,binary_decoder_ports=12,
        COPY_and_four_offset_faces_coefficientwise_verified=True,global_minimality_proved=False,
        uniform_linear_compiler_proved=False,complete_factoring_or_hardware_embedding_claimed=False)


def run(source,report_path,*,dry_run=False):
    source=source.resolve();report_path=report_path.resolve()
    if ROOT not in source.parents or ROOT not in report_path.parents:raise ValueError('workspace artifacts required')
    proof=replay(source);entry=proof['legacy_entry'];cache=load_modular_cache();key=(8192,1,False);old=cache[key]
    if cache_entry_score(entry)>=cache_entry_score(old) and entry!=old:raise ValueError('not a variable-first catalog improvement')
    before=digest(DEFAULT_MODULAR_CACHE);unrelated={k:v for k,v in cache.items() if k!=key};cache[key]=entry;reject_inefficient_entries(cache)
    companions=[ROOT/'sat_qubo/data'/f'qubo_mod_n_eq_k_{name}.{ext}' for name in ('maxQ2','shared_decoders') for ext in ('json','txt')]
    companion_hashes={p.name:digest(p) for p in companions}
    report_path.parent.mkdir(parents=True,exist_ok=True);proof_path=report_path.parent/'projected8192_proof.json';atomic_json(proof_path,proof)
    if not dry_run:
        backup=report_path.parent/'catalog_before_projection';backup.mkdir(exist_ok=True)
        for path in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt')):
            target=backup/path.name
            if not target.exists():target.write_bytes(path.read_bytes())
        save_modular_cache(DEFAULT_MODULAR_CACHE,cache)
        current=load_modular_cache()
        if current[key]!=entry or {k:v for k,v in current.items() if k!=key}!=unrelated:raise ValueError('catalog round-trip changed unrelated entries')
    if {p.name:digest(p) for p in companions}!=companion_hashes:raise ValueError('strictmaxQ2/sharedruntime catalogs changed')
    report=dict(format='cryptoqubo.projected8192-promotion.v1',dry_run=dry_run,public_catalog_mutated=not dry_run,
        before_sha256=before,after_sha256=digest(DEFAULT_MODULAR_CACHE),old_score=cache_entry_score(old),new_score=cache_entry_score(entry),
        metrics=proof['metrics'],proof=proof_path.relative_to(ROOT).as_posix(),proof_sha256=digest(proof_path),
        source_sha256=digest(source),unit_pairs=4096,binary_decoder_ports=12,
        strict_maxQ2_and_shared_runtime_unchanged=True,all_unrelated_entries_unchanged=True,
        previous44Q6_preserved='round561/normalized8192_proof.json and catalog_before_projection archive',
        uniform_linear_compiler_proved=False,global_minimality_proved=False)
    atomic_json(report_path,report);print({k:report[k] for k in ('dry_run','old_score','new_score','metrics')},flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--report',type=Path,required=True);p.add_argument('--dry-run',action='store_true')
    p.add_argument('--proof-only',action='store_true')
    a=p.parse_args()
    if a.proof_only:
        proof=replay(a.source);atomic_json(a.report,proof);print(dict(variables=42,unit_pairs=4096,**proof['metrics']),flush=True)
    else:run(a.source,a.report,dry_run=a.dry_run)
