"""Collision-safe native pair index for finite four-syndrome recognition."""
from pathlib import Path
import hashlib
import json
import math
import shutil
import struct
import subprocess
import tempfile
import time
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan

ROOT=Path(__file__).resolve().parents[1]


def binary():
    if shutil.which('g++') is None:
        raise ValueError('native exact join requires g++; no hidden install')
    source=ROOT/'scripts/compact_exact_four_join.cpp'
    digest=hashlib.sha256(source.read_bytes()).hexdigest()[:20]
    folder=ROOT/'research_results/compact_campaign_20261001/native_compact_join'
    folder.mkdir(parents=True,exist_ok=True);path=folder/('join_'+digest)
    if not path.exists():
        result=subprocess.run(['g++','-std=c++17','-O3',str(source),'-o',str(path)],capture_output=True,text=True,timeout=30)
        if result.returncode:
            raise ValueError('native exact join build failed: '+result.stderr[-2000:])
    return path


def four_cell_join(values,target,*,seconds=45,maximum_bytes=1536*2**20,hash_bits=64):
    values=tuple(values);known=set(values)
    if (len(known)!=len(values) or any(type(v)is not int or v<=0 for v in values)
            or type(target)is not int or target<=0):
        raise ValueError('distinct positive exact syndromes required')
    if target in known or any(target^v in known for v in values):
        raise ValueError('close the lower-order one/two-cell problem first')
    if not 0<seconds<=90 or not 1<=maximum_bytes<=1536*2**20 or not 1<=hash_bits<=64:
        raise ValueError('bounded exact native index settings required')
    if len(values)<4:
        return dict(status='exact_native_four_join_exhausted',indices=None,complete=True,pairs_tested=0)
    span=BinarySpan(values);basis=BinarySpan(tuple(v for v,_ in span.basis.values()))
    remainder,wanted=basis.reduce(target)
    if remainder:
        return dict(status='target_outside_all_cell_syndromes',indices=None,complete=True,pairs_tested=0)
    codes=[basis.reduce(v)[1] for v in values];chunks=max(1,math.ceil(len(basis.columns)/64))
    if len(codes)>12000 or chunks>128:
        raise ValueError('bounded native join dimensions required')
    pairs=len(codes)*(len(codes)-1)//2;slots=2
    while slots<2*pairs+1:
        slots*=2
    estimate=12*slots+8*(len(codes)+1)*chunks+64*2**20
    if estimate>maximum_bytes:
        raise ValueError('native pair-index RAM preallocation guard')
    executable=binary();started=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='four_join_',dir=executable.parent) as tmp:
        source=Path(tmp)/'input.bin';output=Path(tmp)/'output.json'
        with source.open('wb') as f:
            f.write(struct.pack('<III',0x43514a34,len(codes),chunks))
            for code in (*codes,wanted):
                f.write(code.to_bytes(8*chunks,'little'))
        result=subprocess.run([str(executable),str(source),str(output),str(seconds),str(maximum_bytes),str(hash_bits)],
            capture_output=True,text=True,timeout=seconds+10)
        if result.returncode:
            raise ValueError('native exact join refused: '+result.stderr[-2000:])
        report=json.loads(output.read_bytes())
    if report['indices'] is not None:
        indices=report['indices']
        if (len(indices)!=4 or len(set(indices))!=4 or any(type(i)is not int or not 0<=i<len(values) for i in indices)
                or values[indices[0]]^values[indices[1]]^values[indices[2]]^values[indices[3]]!=target):
            raise ValueError('native join failed independent full original syndrome check')
    report.update(compressed_syndrome_bits=len(basis.columns),total_seconds=time.monotonic()-started,
        hashes_only_screen_full_codes_decide=True)
    return report
