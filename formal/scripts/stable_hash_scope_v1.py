"""One-scope SHA256 reuse with stable-file and scope-end drift guards.

No persisted cache, no theorem/kernel acceptance, no replacement for the full
closing guard. Future versioned validators can use sha()/verify_pins() without
changing any frozen validator. Every expected digest is still compared exactly.
"""
from pathlib import Path
import hashlib,os,re,stat,time

class HashScopeError(ValueError):pass

def require(ok,message):
 if not ok:raise HashScopeError(message)

def fingerprint(s):
 return (s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_mode)

class StableHashScope:
 def __init__(self):
  self.entries={};self.aliases={};self.sealed=False
  self.stats={'hashes_computed':0,'cache_hits':0,'bytes_hashed':0,'hash_seconds':0.0}
 def sha(self,path):
  require(not self.sealed,'hash scope already sealed')
  alias=Path(path).absolute();resolved=alias.resolve(strict=True)
  if alias in self.aliases:require(self.aliases[alias]==resolved,'resolved path changed within scope')
  self.aliases[alias]=resolved
  before=resolved.stat();key=(str(resolved),*fingerprint(before))
  require(stat.S_ISREG(before.st_mode),'hash only regular files')
  old=self.entries.get(resolved)
  if old is not None:
   require(old['key']==key,'file changed within stable hash scope')
   self.stats['cache_hits']+=1;return old['sha256']
  started=time.monotonic();digest=hashlib.sha256();size=0
  with resolved.open('rb')as stream:
   opened=os.fstat(stream.fileno());require(fingerprint(opened)==fingerprint(before),'file changed while opening')
   while block:=stream.read(1024*1024):digest.update(block);size+=len(block)
   after=os.fstat(stream.fileno())
  require(fingerprint(before)==fingerprint(after)==fingerprint(resolved.stat()),'file changed while hashing')
  require(size==before.st_size,'complete file bytes hashed')
  value=digest.hexdigest();self.entries[resolved]={'key':key,'sha256':value}
  self.stats['hashes_computed']+=1;self.stats['bytes_hashed']+=size
  self.stats['hash_seconds']+=time.monotonic()-started
  return value
 def verify_pins(self,root,pins):
  require(isinstance(pins,dict)and bool(pins),'nonempty exact hash inventory')
  root=Path(root).resolve(strict=True)
  for name,expected in pins.items():
   require(isinstance(name,str)and isinstance(expected,str)and re.fullmatch('[0-9a-f]{64}',expected)is not None,'precise expected SHA256')
   rel=Path(name);require(not rel.is_absolute()and '..'not in rel.parts,'relative contained evidence path')
   path=root/rel;require(path.resolve(strict=True).is_relative_to(root),'evidence symlink escapes root')
   require(self.sha(path)==expected,'exact SHA256 mismatch: '+name)
 def seal(self):
  require(not self.sealed,'scope already sealed')
  for alias,resolved in self.aliases.items():require(alias.resolve(strict=True)==resolved,'resolved path drift at scope end')
  for path,entry in self.entries.items():require((str(path),*fingerprint(path.stat()))==entry['key'],'file drift at scope end')
  self.sealed=True
  return {'schema':'stable-hash-scope/v1',**self.stats,'unique_resolved_paths':len(self.entries),'all_scope_end_fingerprints_match':True,'persisted_cache_used':False,'closing_guard_replacement':False,'proof_credit':False}
