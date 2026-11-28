"""Two bounded catalog-outlier coefficient probes alongside the compiler search."""
from pathlib import Path
import argparse
import json
import sys
import time
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.variant_count_source import EXPECTED
from scripts.polish_shared_semantic_core import run as polish
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import SHARED_CATALOG,compile_shared_inverse_leaf,metrics,shared_leaf_rank,inverse_leaf_fingerprint


def run(output):
    suites = list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (output.exists() or sha(SHARED_CATALOG) != EXPECTED
            or any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('fresh epoch and all semantic projection controls required')
    started = time.monotonic()
    report = dict(status='bounded_small_catalog_refresh_running',source_catalog_sha256=EXPECTED,records=[],
        useful_candidates=[],catalog_mutated=False,
        scope='Twofixedverified13variableprimecharts;variablesunchanged,maxQthenNNZthenL1. '
              'Fullnativecubesandunitcoverageverifypositives. Numericoptimumisnotanexactlowerbound.')
    atomic_json(output,report)
    for modulus in (43,47):
        source = compile_shared_inverse_leaf(modulus)
        source_path = output.parent/f'source{modulus}.json'
        atomic_json(source_path,source)
        row = polish(source_path,output.parent/f'polish{modulus}.json',seconds=40)
        record = dict(modulus=modulus,source_fingerprint=inverse_leaf_fingerprint(source),
            source_metrics=metrics(source),status=row['status'],best_score=row['best_score'],
            candidate_fingerprint=inverse_leaf_fingerprint(row['best_certificate']),
            candidate_metrics=metrics(row['best_certificate']),stages=row['stages'])
        report['records'].append(record)
        if shared_leaf_rank(row['best_certificate']) < shared_leaf_rank(source):
            candidate_path = output.parent/f'private{modulus}.json'
            atomic_json(candidate_path,row['best_certificate'])
            report['useful_candidates'].append(dict(record,path=candidate_path.relative_to(ROOT).as_posix(),
                independent_admission_STILL_required=True))
        atomic_json(output,report)
    report.update(status='verified_private_catalog_improvements_NEED_independent_admission' if report['useful_candidates'] else
        'bounded_fixed_chart_refresh_NO_gain_NOT_global_optimum',seconds=time.monotonic()-started,
        catalog_sha256_after=sha(SHARED_CATALOG))
    if report['catalog_sha256_after'] != EXPECTED:
        raise ValueError('private coefficient refresh changed the catalog')
    atomic_json(output,report)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
