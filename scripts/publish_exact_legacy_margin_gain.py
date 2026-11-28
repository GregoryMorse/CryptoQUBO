"""Admit a verified coefficient reduction with identical legacy radix ports."""
import argparse
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from sat_qubo.modular_cache import DEFAULT_MODULAR_CACHE,load_modular_cache,save_modular_cache
from sat_qubo.modular_qubo import ExistentialModularMultiplicationProblem
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,metrics
from scripts.admit_real_coordinate_gains import audit
from scripts.generate_qubo_mod_cache import cache_entry,cache_entry_score
from scripts.generate_qubo_mod_maxq2_cache import render_text,production_prime_power_frontier
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.polish_upper_prime_zerofield import legacy_seed
from scripts.publish_signed_trit_circuit_gain import sha


def run(source,output,*,publish=False):
    if output.exists():
        raise ValueError('fresh publication receipt required')
    report = json.loads(source.read_bytes())
    if (report['status']!='bounded_integer_walk_complete' or not report['improved']
            or report['legacy_catalog_sha256']!=sha(DEFAULT_MODULAR_CACHE)):
        raise ValueError('verified gain at the current production epoch required')
    m = report['modulus']
    leaf = report['verified_candidate']
    cache = load_modular_cache()
    key = m,1,False
    original = cache[key]
    native = legacy_seed(m,original)
    if report['source_fingerprint']!=inverse_leaf_fingerprint(native):
        raise ValueError('archived coefficient source does not match catalog')
    fields = set(native)-{'coefficients'}
    if any(json.dumps(leaf[k])!=json.dumps(native[k]) for k in fields):
        raise ValueError('do not replace a legacy entry with changed affine residue ports')
    proof, independent = audit(leaf)
    problem = ExistentialModularMultiplicationProblem(m,1,original[2],original[3])
    witnesses = []
    for word in proof['all_zero_words']:
        bits = tuple((word>>j)&1 for j in range(leaf['variables']))
        witnesses.append((problem.residues(bits),bits,()))
    new = cache_entry(problem,leaf['coefficients'],witnesses)
    old_score,new_score = cache_entry_score(original),cache_entry_score(new)
    if new_score>=old_score or new_score[:2]!=old_score[:2] or new_score[2]>=old_score[2]:
        raise ValueError('not a strict coefficient reduction at unchanged width')
    old_cache = dict(cache)
    cache[key] = new
    data = DEFAULT_MODULAR_CACHE.parent
    strict = data/'qubo_mod_n_eq_k_maxQ2.json'
    strict_txt = strict.with_suffix('.txt')
    protected = {p.name:sha(p) for p in data.glob('qubo_mod_n_eq_k*') if p.suffix in ('.json','.txt')
        and p not in (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt'),strict_txt)}
    changes = (DEFAULT_MODULAR_CACHE,DEFAULT_MODULAR_CACHE.with_suffix('.txt'),strict_txt)
    old_hashes = {f.name:sha(f) for f in changes}
    staged = output.parent/'staged_legacy_margin_gain'/DEFAULT_MODULAR_CACHE.name
    save_modular_cache(staged,cache)
    replayed = load_modular_cache(staged)
    changed = [k for k in replayed if replayed[k]!=old_cache[k]]
    if set(replayed)!=set(old_cache) or changed!=[key] or list(replayed[key][6])!=leaf['coefficients']:
        raise ValueError('staged catalog changed another certificate')
    raw = json.loads(strict.read_bytes())
    strict_entries = load_modular_cache(strict)
    provenance = {(r['modulus'],1,False):r['source'] for r in raw['entries']}
    rendered = render_text(strict_entries, provenance, production_prime_power_frontier(staged))
    prefix = f'n={m} k=1 '
    new_rows = [line for line in rendered.splitlines() if line.startswith(prefix)]
    old_text = strict_txt.read_text(encoding='utf-8')
    old_rows = [line for line in old_text.splitlines() if line.startswith(prefix)]
    if len(new_rows)!=1 or len(old_rows)!=1 or old_rows[0].replace(
            f'production-max|Q|={old_score[2]}',f'production-max|Q|={new_score[2]}')!=new_rows[0]:
        raise ValueError('expected strictly one production cross-reference change')
    staged_text = staged.with_name(strict_txt.name)
    staged_text.write_bytes(old_text.replace(old_rows[0],new_rows[0]).encode('utf-8'))
    if publish:
        archive = output.parent/'catalog_before_legacy_margin_gain'
        archive.mkdir(exist_ok=False)
        for path in changes:
            if sha(path)!=old_hashes[path.name]:
                raise ValueError('production catalog changed during verification')
            shutil.copyfile(path,archive/path.name)
        for path in changes:
            ready = staged.with_name(path.name)
            tmp = path.with_suffix(path.suffix+'.verified-margin.tmp')
            shutil.copyfile(ready,tmp)
            tmp.replace(path)
        if protected!={name:sha(data/name) for name in protected}:
            raise ValueError('unrelated catalog changed')
    result = dict(status='legacy_margin_gain_published' if publish else 'legacy_margin_gain_staged',
        modulus=m,before_score=old_score,after_score=new_score,before_metrics=metrics(native),
        after_metrics=metrics(leaf),source_path=source.as_posix(),source_report_sha256=sha(source),
        exact_cube_assignments=1<<leaf['variables'],unit_pairs=proof['unit_pairs'],
        invalid_semantic_gap=proof['invalid_semantic_gap'],independent_replay=independent,
        unchanged_catalog_hashes=protected,old_hashes=old_hashes,
        output_hashes={path.name:sha(path if publish else staged.with_name(path.name)) for path in changes})
    atomic_json(output,result)
    print('LEGACY_MARGIN_GAIN',result['status'],m,old_score,new_score,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',required=True,type=Path)
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--publish',action='store_true')
    a=p.parse_args();run(a.source,a.output,publish=a.publish)
