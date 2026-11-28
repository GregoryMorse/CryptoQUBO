"""Linux descriptor-resolved cached hits; retain all v3 digest/end guards.

Each request still resolves its alias and fingerprints the current regular file.
Linux O_PATH + /proc/self/fd resolves and stats the same object without Python's
component-by-component Path.resolve traversal on every cached hit. First digests
retain the complete frozen v3/v2/v1 hashing and read-cache-advice path. Every pin
comparison/containment check and the complete frozen end guard remain inherited.
No persistent cache, deferred stat, changed proof check, or resource-limit change.
"""
from pathlib import Path
import os,stat
from stable_hash_scope_v3 import StableHashScope as FrozenScope
from stable_hash_scope_v1 import fingerprint,require

class StableHashScope(FrozenScope):
 def __init__(self):
  super().__init__();self.descriptor_resolution_calls=0
 def sha(self,path):
  require(not self.sealed,'hash scope already sealed')
  alias=Path(path).absolute()
  fd=os.open(alias,os.O_PATH|os.O_CLOEXEC)
  try:
   resolved=Path(os.readlink('/proc/self/fd/'+str(fd)))
   require(resolved.is_absolute(),'absolute kernel-resolved file path')
   before=os.fstat(fd)
   require(stat.S_ISREG(before.st_mode),'hash only regular files')
   key=(str(resolved),*fingerprint(before))
   if alias in self.aliases:
    require(self.aliases[alias]==resolved,'resolved path changed within scope')
   self.aliases[alias]=resolved
   self.descriptor_resolution_calls+=1
   old=self.entries.get(resolved)
   if old is not None:
    require(old['key']==key,'file changed within stable hash scope')
    self.stats['cache_hits']+=1
    return old['sha256']
  finally:os.close(fd)
  # New paths use EVERY frozen stream/open/end/advice check, then also agree
  # with this request's original descriptor and alias observation.
  value=super().sha(alias)
  require(self.aliases[alias]==resolved and self.entries[resolved]['key']==key,
    'file or alias changed between descriptor request and full digest')
  return value
 def seal(self):
  result=super().seal()
  return {**result,'schema':'stable-hash-scope/v4',
   'cached_hit_resolution':'Linux O_PATH + /proc/self/fd + fstat of same descriptor',
   'descriptor_resolution_calls':self.descriptor_resolution_calls,
   'first_digest_guards':'complete frozen stable-hash-scope/v3 sha and cache advice',
   'full_end_guards':'complete frozen stable-hash-scope/v3 seal',
   'per_request_alias_and_stat_guards':True,'expected_digest_checks_unchanged':True,
   'containment_check_code_unchanged':True,'persisted_cache_used':False,
   'resource_limits_changed':False}
