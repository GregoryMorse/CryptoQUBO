"""Source-bound union of old and new exact integer counterexample words."""
from pathlib import Path
import argparse,json,hashlib,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(kernel,recoveries,output):
    if output.exists():raise ValueError('fresh counterexample union required')
    k=json.loads(kernel.read_text());sha=hashlib.sha256(kernel.read_bytes()).hexdigest();known=set();sources=[]
    for p in recoveries:
        d=json.loads(p.read_text())
        if d['source_sha256']['kernel']!=sha or d['source_query']!=k['source_query']:raise ValueError('counterexample chart differs')
        known.update(d['invalid_words']);sources.append(dict(path=p.as_posix(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    if known&set(k['complete_good_zero_words']):raise ValueError('a valid zero was excluded')
    atomic_json(output,dict(status='source_bound_counterexample_union',kernel_sha256=sha,source_query=k['source_query'],invalid_words=sorted(known),source_recoveries=sources))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--kernel',type=Path,required=True)
    p.add_argument('--recoveries',type=Path,nargs='+',required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.kernel,a.recoveries,a.output)
