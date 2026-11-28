"""Bounded formal storage: exact Git-backed evidence, on-demand restore, no watchers.

Only formal-owned paths are touched. Public Lean sources, manuscripts, ledgers,
current handoffs and final summary reports stay expanded. Large immutable
historical evidence stays losslessly in Git and is restored explicitly as needed.
"""
from pathlib import Path
import argparse,hashlib,json,os,shutil,subprocess,sys,time,stat

ROOT=Path(__file__).resolve().parents[1]
CONTROL=ROOT/'remote/qubo-agent'
INDEX=ROOT/'storage-index.json'
KEEP={'ledger.json','LEDGER.md','plans/CURRENT_HANDOFF.md','plans/SERVER_NEXT.md',
      'plans/CLOSURE_ROUNDS.json','reports/closure-status.json','reports/closure-status.md',
      'reports/ledger-file-audit.json','reports/ledger-file-audit.md'}
TEXT_SOURCE={'.lean','.py','.sh','.toml','.md','.yaml','.yml','.json','.txt','.log','.csv','.cnf','.drat','.lrat','.npy','.npz','.pkl','.smt','.smt2','.qubo','.dat'}


def safe(relative):
    p=ROOT/relative
    if Path(relative).is_absolute()or '..'in Path(relative).parts or not p.resolve().is_relative_to(ROOT.resolve()):
        raise ValueError('Path outside formal: '+str(relative))
    return p


def repository(explicit=None):
    if explicit:return Path(explicit).resolve()
    local=CONTROL/'checkpoints.git'
    if local.exists():return local
    return Path(subprocess.check_output(['git','-C',str(ROOT),'rev-parse','--absolute-git-dir'],text=True).strip())


def git(repo,*args):
    return subprocess.check_output(['git','--git-dir',str(repo),*args])


def tree(repo,commit):
    out={}
    for row in git(repo,'ls-tree','-rlz',commit,'formal').split(b'\0'):
        if not row:continue
        meta,name=row.split(b'\t',1);mode,kind,oid,size=meta.decode().split()
        assert kind=='blob'and mode in ('100644','100755')
        out[name.decode()[7:]]={'oid':oid,'bytes':int(size)}
    return out


class Blobs:
    def __init__(self,repo):
        self.p=subprocess.Popen(['git','--git-dir',str(repo),'cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    def read(self,oid):
        self.p.stdin.write((oid+'\n').encode());self.p.stdin.flush()
        h=self.p.stdout.readline().split();assert h[0].decode()==oid and h[1]==b'blob',h
        n=int(h[2]);data=self.p.stdout.read(n);assert len(data)==n and self.p.stdout.read(1)==b'\n'
        assert hashlib.sha1(b'blob '+str(n).encode()+b'\0'+data).hexdigest()==oid
        return data
    def close(self):
        self.p.stdin.close();self.p.stdout.close();assert self.p.wait()==0


def load_index():
    return json.loads(INDEX.read_text(encoding='utf-8'))if INDEX.exists()else {'schema':'formal-cold-evidence/v1','files':{}}


def save_index(x):
    tmp=INDEX.with_suffix('.json.tmp');tmp.write_text(json.dumps(x,indent=2)+'\n',encoding='utf-8');os.replace(tmp,INDEX)


def file_hashes(p):
    size=p.stat().st_size;a=hashlib.sha1(b'blob '+str(size).encode()+b'\0');b=hashlib.sha256()
    with p.open('rb')as s:
        for block in iter(lambda:s.read(1024*1024),b''):a.update(block);b.update(block)
    return a.hexdigest(),b.hexdigest()


def cold_candidate(name,size):
    if name in KEEP or name.startswith(('reports/storage-','plans/STORAGE_')):return False
    if name.startswith('plans/server-private-leaf-sources/'):return True
    return name.startswith(('plans/','reports/'))and size>=524288 and Path(name).suffix in ('.json','.log','.txt','.md')


def read_checkpoint(commit,name,repo=None):
    assert len(commit)==40 and all(c in '0123456789abcdef'for c in commit)
    safe(name);repo=repository(repo)
    oid=git(repo,'rev-parse',commit+':formal/'+name).decode().strip();b=Blobs(repo)
    try:return b.read(oid)
    finally:b.close()


def read_retained(name,ref='refs/retained/storage-inputs',repo=None):
    assert not Path(name).is_absolute()and '..'not in Path(name).parts
    repo=repository(repo);oid=git(repo,'rev-parse',ref+':'+name).decode().strip();b=Blobs(repo)
    try:return b.read(oid)
    finally:b.close()


def read_bytes(name):
    p=safe(name)
    if p.is_file():return p.read_bytes()
    item=load_index()['files'].get(name)
    if not item:
        checkpoint=load_index().get('checkpoint')or git(repository(),'rev-parse','HEAD').decode().strip()
        return read_checkpoint(checkpoint,name)
    b=Blobs(repository())
    try:data=b.read(item['oid'])
    finally:b.close()
    assert hashlib.sha256(data).hexdigest()==item['sha256']
    return data


def index_sparse(repo,names,skipped):
    # Only this agent's isolated working repository; never the user's main .git.
    if repo.resolve() != (ROOT.parent / '.git').resolve() or not names:return
    flag='--skip-worktree'if skipped else '--no-skip-worktree'
    data=b''.join(('formal/'+name).encode()+b'\0'for name in names)
    subprocess.run(['git','--git-dir',str(repo),'update-index',flag,'-z','--stdin'],input=data,check=True,capture_output=True)


def restore(names,repo=None,max_bytes=536870912):
    if max_bytes>1073741824:raise ValueError('Evidence restore hard limit is 1 GiB; use packed reads instead of expanding history')
    index=load_index();selected=[]
    for name in names:
        if name not in index['files']:raise ValueError('Not archived: '+name)
        if not safe(name).exists():selected.append(name)
    total=sum(index['files'][n]['bytes']for n in selected)
    expanded=sum(item['bytes']for name,item in index['files'].items()if safe(name).is_file())
    if expanded+total>1073741824:raise ValueError('Total expanded historical evidence would exceed1GiB; read packed bytes instead')
    if total>max_bytes:raise ValueError('Requested expansion exceeds explicit byte budget: '+str(total))
    b=Blobs(repository(repo))
    try:
        for name in selected:
            p=safe(name);item=index['files'][name];data=b.read(item['oid'])
            assert len(data)==item['bytes']and hashlib.sha256(data).hexdigest()==item['sha256']
            p.parent.mkdir(parents=True,exist_ok=True);temp=p.with_name(p.name+'.restore-incoming');assert not temp.exists()
            temp.write_bytes(data);os.replace(temp,p)
    finally:b.close()
    index_sparse(repository(repo),selected,False)
    return {'restored_files':len(selected),'restored_bytes':total,'ledger_statuses_changed':False}


def compact(repo,commit):
    mapping=tree(repo,commit);index=load_index();index['repository']='remote/qubo-agent/checkpoints.git'if(repo==CONTROL/'checkpoints.git')else str(repo)
    index['checkpoint']=commit;selected=[];skipped=[]
    for name,item in mapping.items():
        if not cold_candidate(name,item['bytes']):continue
        p=safe(name)
        if not p.is_file():
            if name in index['files']:assert index['files'][name]['oid']==item['oid']
            continue
        st=p.stat();oid,digest=file_hashes(p)
        if oid!=item['oid']:skipped.append(name);continue
        now=p.stat();assert(st.st_size,st.st_mtime_ns,st.st_ctime_ns)==(now.st_size,now.st_mtime_ns,now.st_ctime_ns),name
        index['files'][name]={**item,'sha256':digest,'checkpoint':commit}
        selected.append((name,(now.st_size,now.st_mtime_ns,now.st_ctime_ns)))
    # The recovery index is durable BEFORE the first expanded file is removed.
    save_index(index)
    removed=0;total=0
    for name,fingerprint in selected:
        p=safe(name);st=p.stat();assert(st.st_size,st.st_mtime_ns,st.st_ctime_ns)==fingerprint,name
        p.unlink();removed+=1;total+=st.st_size
    index_sparse(repo,[n for n in index['files']if not safe(n).exists()],True)
    return {'checkpoint':commit,'cold_files':len(index['files']),'expanded_files_removed':removed,'expanded_bytes_removed':total,'local_edits_preserved':skipped,'exact_bytes_retained_in_git':True,'ledger_statuses_changed':False}


def archive_sources(kind):
    if kind=='local':
        side=CONTROL/'checkpoints/2850639ce904ad272d0a6d04f5c1f1bc0061b415/pinned-sidecar'
        for base,ds,fs in os.walk(side):
            for n in fs:
                p=Path(base)/n
                if p.is_file()and not p.is_symlink():yield 'sidecar/'+p.relative_to(side).as_posix(),p
        for base,ds,fs in os.walk(ROOT/'remote'):
            ds[:]=[d for d in ds if d!='checkpoints'and not d.endswith('.git')and d!='__pycache__']
            for n in fs:
                p=Path(base)/n
                if p.is_file()and not p.is_symlink():yield 'administrative/'+p.relative_to(ROOT).as_posix(),p
    for base,ds,fs in os.walk(ROOT):
        ds[:]=[d for d in ds if d not in ('remote','.git','__pycache__')]
        for n in fs:
            p=Path(base)/n;rel=p.relative_to(ROOT)
            cached=any(x in rel.parts for x in ('.lake','.repro'))
            render=rel.parts[:2]==('errata','.cache')
            if (cached and (p.suffix in TEXT_SOURCE or n=='lake-manifest.json'))or render:
                if p.is_file()and not p.is_symlink():yield 'cache-inputs/'+rel.as_posix(),p


def archive(repo,kind,ref='refs/retained/storage-inputs'):
    if not repo.exists():subprocess.run(['git','init','--bare',str(repo)],check=True,capture_output=True)
    assert ref.startswith('refs/retained/')
    old=subprocess.run(['git','--git-dir',str(repo),'rev-parse','--verify',ref],capture_output=True,text=True)
    command=['git','--git-dir',str(repo),'fast-import','--quiet','--depth=30','--max-pack-size=512m']
    p=subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    def send(x):p.stdin.write(x if isinstance(x,bytes)else x.encode('utf-8'))
    send('commit '+ref+'\ncommitter Formal storage maintenance <formal-storage@local> '+str(int(time.time()))+' +0000\ndata 48\nLossless retained formal inputs before cleanup.\n\n')
    if old.returncode==0:send('from '+old.stdout.strip()+'\n')
    # Retained evidence is additive; a missing old expanded source must not drop it.
    count=total=0
    for name,source in archive_sources(kind):
        before=source.stat();send('M 100644 inline '+json.dumps(name,ensure_ascii=False)+'\ndata '+str(before.st_size)+'\n')
        with source.open('rb')as stream:
            for block in iter(lambda:stream.read(1024*1024),b''):send(block)
        after=source.stat();assert(before.st_size,before.st_mtime_ns,before.st_ctime_ns)==(after.st_size,after.st_mtime_ns,after.st_ctime_ns),name
        send('\n');count+=1;total+=before.st_size
    send('\ndone\n');p.stdin.close();stderr=p.stderr.read();assert p.wait()==0,stderr.decode()
    commit=git(repo,'rev-parse',ref).decode().strip()
    subprocess.run(['git','--git-dir',str(repo),'fsck','--full','--no-reflogs'],check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    return {'ref':ref,'commit':commit,'files':count,'logical_bytes':total,'integrity_checked':True}


def cache_targets():
    result=[]
    for base,ds,fs in os.walk(ROOT):
        for d in list(ds):
            p=Path(base)/d;rel=p.relative_to(ROOT)
            if d in ('remote','.git'):ds.remove(d);continue
            if d in ('.lake','.repro','__pycache__')or rel.parts==('errata','.cache'):
                result.append(p);ds.remove(d)
    return result


def clean_caches(confirmed):
    if not confirmed:raise ValueError('Verify the formal proof/build processes are idle first')
    targets=cache_targets();removed=[]
    for p in targets:
        assert p.resolve().is_relative_to(ROOT.resolve())and p!=ROOT and not p.is_symlink(),p
        name=p.relative_to(ROOT).as_posix()
        def retry_readonly(fn,failed,error):
            q=Path(failed);assert q.resolve().is_relative_to(p.resolve()),q
            if not isinstance(error,PermissionError):raise error
            os.chmod(q,stat.S_IREAD|stat.S_IWRITE);fn(q)
        if sys.version_info>=(3,12):shutil.rmtree(p,onexc=retry_readonly)
        else:shutil.rmtree(p,onerror=lambda fn,name,error:retry_readonly(fn,name,error[1]))
        removed.append(name)
    return {'removed_cache_directories':removed,'public_sources_and_manuscripts_preserved':True,'compiled_artifacts_now_absent':True}


def main():
    a=argparse.ArgumentParser(description=__doc__);sub=a.add_subparsers(dest='command',required=True)
    p=sub.add_parser('archive-inputs');p.add_argument('--repo');p.add_argument('--kind',choices=['local','server'],required=True);p.add_argument('--ref',default='refs/retained/storage-inputs')
    p=sub.add_parser('compact');p.add_argument('--repo');p.add_argument('--checkpoint',required=True)
    p=sub.add_parser('restore');p.add_argument('paths',nargs='*');p.add_argument('--all-cold',action='store_true');p.add_argument('--max-bytes',type=int,default=536870912);p.add_argument('--repo')
    p=sub.add_parser('clean-caches');p.add_argument('--idle-confirmed',action='store_true')
    args=a.parse_args()
    if args.command=='archive-inputs':result=archive(repository(args.repo),args.kind,args.ref)
    elif args.command=='compact':result=compact(repository(args.repo),args.checkpoint)
    elif args.command=='restore':result=restore(list(load_index()['files'])if args.all_cold else args.paths,args.repo,args.max_bytes)
    else:result=clean_caches(args.idle_confirmed)
    print(json.dumps(result))

if __name__=='__main__':main()
