"""Intern immutable path VALUES, retaining every actual v4 file observation.

Each request still opens its alias, kernel-resolves that same descriptor and
fstats the file. Only Path/string construction for observed spellings is
memoized within this scope. No OS observation, exact pin comparison or final
guard is cached/deferred. Frozen first-digest/read/end checks are inherited.
"""
from pathlib import Path
import os,stat
from stable_hash_scope_v4 import StableHashScope as FrozenScope
from stable_hash_scope_v1 import fingerprint,require

class StableHashScope(FrozenScope):
 def __init__(self):
  super().__init__();self.absolute_path_values={};self.resolved_path_values={}
  self.path_value_cache_hits=0
 def sha(self,path):
  require(not self.sealed,'hash scope already sealed')
  raw=os.fspath(path)
  # Relative paths still observe the CURRENT working directory on every call.
  # Absolute spellings denote immutable Path values, NOT resolved OS objects.
  alias=self.absolute_path_values.get(raw)if os.path.isabs(raw)else None
  if alias is None:
   alias=Path(path).absolute()
   if os.path.isabs(raw):self.absolute_path_values[raw]=alias
  else:self.path_value_cache_hits+=1
  fd=os.open(alias,os.O_PATH|os.O_CLOEXEC)
  try:
   resolved_name=os.readlink('/proc/self/fd/'+str(fd))
   resolved=self.resolved_path_values.get(resolved_name)
   if resolved is None:
    resolved=Path(resolved_name);self.resolved_path_values[resolved_name]=resolved
   else:self.path_value_cache_hits+=1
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
  # A new content digest passes ALL frozen v4/v3/v2/v1 opening/read/advice/end
  # checks, then agrees with this request's original alias/descriptor evidence.
  value=super().sha(alias)
  require(self.aliases[alias]==resolved and self.entries[resolved]['key']==key,
    'file or alias changed between descriptor request and full digest')
  return value
 def seal(self):
  result=super().seal()
  return {**result,'schema':'stable-hash-scope/v5',
   'immutable_path_value_interning':True,
   'path_value_cache_hits':self.path_value_cache_hits,
   'interned_absolute_path_values':len(self.absolute_path_values),
   'interned_resolved_path_values':len(self.resolved_path_values),
   'actual_alias_resolution_memoized':False,
   'actual_descriptor_stat_memoized':False,
   'first_digest_guards':'complete frozen stable-hash-scope/v4 sha and cache advice',
   'full_end_guards':'complete frozen stable-hash-scope/v4 seal'}
