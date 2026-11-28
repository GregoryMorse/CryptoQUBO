"""Finite transfer test of the new coordinate tools to legacy prime leaves."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.seed_verified_disjoint_inverse_parents import run as seed
from scripts.census_affine_source_eliminations import elimination_data
from scripts.compile_affine_source_quotients import run as construct
from scripts.propose_Boolean_affine_decoder_merges import run as propose
from scripts.probe_small_NAE_merge_charts import run as separate
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG


def run(output,moduli):
    output.mkdir(parents=True,exist_ok=True)
    parent_path=output/'legacy_parents.json';parents=seed(parent_path,moduli)
    census=output/'legacy_affine_dependencies.json'
    if census.exists():raise ValueError('immutable legacy affine census already exists')
    records=[elimination_data(r['candidate'])for r in parents['records']]
    atomic_json(census,dict(status='exact_legacy_affine_source_dependency_census_complete',records=records,
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        source_legacy_sha256=parents['source_legacy_sha256'],public_catalog_mutated=False))
    construct(census,output/'legacy_constructed.json',seconds=30)
    proposals=output/'prime_proposals.json'
    propose(proposals,set(moduli),candidate_sources=[parent_path],maximum=24,
        hypothesis_modes=('all','complement_section'))
    separate(proposals,output/'prime_charts.json',seconds=65)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--moduli',type=int,nargs='+',required=True)
    a=p.parse_args();run(a.output,a.moduli)
