"""Build a verified compact multi-output technology-cell catalog."""
from pathlib import Path
import argparse
import shutil
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.popcount_affine_cell_catalog import build,verify
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text
from scripts.publish_signed_trit_circuit_gain import sha


def run(output,replace_sha256=None,archive=None):
    if output.exists():
        if replace_sha256 is None or sha(output)!=replace_sha256 or archive is None or archive.exists():
            raise ValueError('explicit exact source hash and fresh archive required to refresh generated technology')
        archive.mkdir(parents=True)
        shutil.copy2(output,archive/output.name);shutil.copy2(output.with_suffix('.txt'),archive/output.with_suffix('.txt').name)
    payload=build();payload['independent_truth_identity_replay']=verify(payload);atomic_json(output,payload)
    lines=['# Verified4-input2-output population quotient cells. NOT modular inverse leaves.',
           '# Every positive integer input-weight tuple with sum<=7, every input NOT and every admissible offset is covered.',
           f'# Raw cells={payload["raw_specifications"]}; exact integer-affine carry-span classes={payload["affine_classes"]}.',
           '# All entries:6 physical variables,4 inputs,2 quotient outputs. Q=t(t-1)/2; t=offset+weighted signed population-2u-4v; parity is affine.']
    lines.extend(f'id={e["id"][:16]} weights={tuple(e["input_weights"])} flips={e["flips"]} offset={e["offset"]} '
                 f'vars=6 outputs=2 maxQ={e["maxQ"]} nnz={e["nnz"]} members={e["raw_members"]}'for e in payload['entries'])
    atomic_text(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print('AFFINE_POPCOUNT_TECHNOLOGY',payload['raw_specifications'],payload['affine_classes'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--replace-source-sha256');p.add_argument('--archive',type=Path);a=p.parse_args()
    run(a.output.resolve(),a.replace_source_sha256,a.archive.resolve()if a.archive else None)
