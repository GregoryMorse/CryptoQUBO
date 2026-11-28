module
public import CryptoQUBO.CurrentCnfFormmapFixedReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfCheckedCachePacket (n : Nat) : Type :=
  Σ m : Nat, (Fin m → Nat) × List Int × (Assignment n → Bool)

def cnfCheckedCachePacketKey {n : Nat} (p : CnfCheckedCachePacket n) : Nat :=
  cnfNaryTruthMask n p.2.2.2

def cnfCheckedCachePacketCheck {n : Nat} (p : CnfCheckedCachePacket n) : Bool :=
  ilpFixedReturnCheck p.2.2.1 p.2.1 p.2.2.2

def CnfCheckedCacheHeap : Type := (n : Nat) → Nat → Option (CnfCheckedCachePacket n)

def CnfCheckedCacheInvariant (heap : CnfCheckedCacheHeap) : Prop :=
  ∀ n key p, heap n key=some p →
    cnfCheckedCachePacketKey p=key ∧ cnfCheckedCachePacketCheck p=true

def cnfCheckedCacheEmpty : CnfCheckedCacheHeap := fun _ _ => none

def cnfCheckedCachePut (heap : CnfCheckedCacheHeap) (n key : Nat)
    (p : CnfCheckedCachePacket n) : CnfCheckedCacheHeap :=
  fun n' key' => if h : n=n' then
    if key=key' then some (h ▸ p) else heap n' key'
    else heap n' key'

def cnfCheckedCacheResolve (heap : CnfCheckedCacheHeap) (n : Nat)
    (f : Assignment n → Bool) (candidate : Option (CnfCheckedCachePacket n)) :
    Option (CnfCheckedCachePacket n × CnfCheckedCacheHeap) :=
  let key := cnfNaryTruthMask n f
  match heap n key with
  | some p => some (p,heap)
  | none => match candidate with
    | none => none
    | some p => if cnfCheckedCachePacketKey p=key ∧ cnfCheckedCachePacketCheck p=true
      then some (p,cnfCheckedCachePut heap n key p) else none

theorem current_cnf_checked_cache_empty : CnfCheckedCacheInvariant cnfCheckedCacheEmpty := by
  intro n key p h
  contradiction

theorem current_cnf_checked_cache_put (heap : CnfCheckedCacheHeap)
    (hi : CnfCheckedCacheInvariant heap) (n key : Nat) (p : CnfCheckedCachePacket n)
    (hk : cnfCheckedCachePacketKey p=key) (hc : cnfCheckedCachePacketCheck p=true) :
    CnfCheckedCacheInvariant (cnfCheckedCachePut heap n key p) := by
  intro n' key' p' h
  by_cases hn : n'=n
  · subst n'
    by_cases he : key'=key
    · subst key'
      simp [cnfCheckedCachePut] at h
      cases h
      exact ⟨hk,hc⟩
    · simp [cnfCheckedCachePut,Ne.symm he] at h
      exact hi n key' p' h
  · simp [cnfCheckedCachePut,Ne.symm hn] at h
    exact hi n' key' p' h

theorem current_cnf_checked_cache_hit (heap : CnfCheckedCacheHeap) (n : Nat)
    (f : Assignment n → Bool) (candidate : Option (CnfCheckedCachePacket n))
    (p : CnfCheckedCachePacket n) (hh : heap n (cnfNaryTruthMask n f)=some p) :
    cnfCheckedCacheResolve heap n f candidate=some (p,heap) := by
  simp only [cnfCheckedCacheResolve,hh]

theorem current_cnf_checked_cache_success (heap : CnfCheckedCacheHeap)
    (hi : CnfCheckedCacheInvariant heap) (n : Nat) (f : Assignment n → Bool)
    (candidate : Option (CnfCheckedCachePacket n)) (p : CnfCheckedCachePacket n)
    (next : CnfCheckedCacheHeap) (hs : cnfCheckedCacheResolve heap n f candidate=some (p,next)) :
    CnfCheckedCacheInvariant next ∧ cnfCheckedCachePacketKey p=cnfNaryTruthMask n f ∧
      cnfCheckedCachePacketCheck p=true := by
  cases hh : heap n (cnfNaryTruthMask n f) with
  | some stored =>
    simp only [cnfCheckedCacheResolve,hh,Option.some.injEq,Prod.mk.injEq] at hs
    obtain ⟨rfl,rfl⟩ := hs
    exact ⟨hi,hi n _ stored hh⟩
  | none =>
    cases candidate with
    | none => simp [cnfCheckedCacheResolve,hh] at hs
    | some offered =>
      by_cases hc : cnfCheckedCachePacketKey offered=cnfNaryTruthMask n f ∧
          cnfCheckedCachePacketCheck offered=true
      · simp only [cnfCheckedCacheResolve,hh,ite_eq_left hc,Option.some.injEq,Prod.mk.injEq] at hs
        obtain ⟨rfl,rfl⟩ := hs
        exact ⟨current_cnf_checked_cache_put heap hi n _ offered hc.1 hc.2,hc⟩
      · simp [cnfCheckedCacheResolve,hh,hc] at hs

theorem current_cnf_checked_cache_provider (heap : CnfCheckedCacheHeap)
    (hi : CnfCheckedCacheInvariant heap) (n : Nat) (f : Assignment n → Bool)
    (candidate : Option (CnfCheckedCachePacket n)) (p : CnfCheckedCachePacket n)
    (next : CnfCheckedCacheHeap) (hs : cnfCheckedCacheResolve heap n f candidate=some (p,next)) :
    (ilpPackedOffsetNormalize n p.1 p.2.2.1).length=(n+p.1)*(n+p.1+1)/2+1 ∧
    IlpFunctionProvider (ilpPackedExtract n p.1 (ilpPackedOffsetNormalize n p.1 p.2.2.1))
      p.2.1 (fun u => f u=true) := by
  obtain ⟨_,hk,hc⟩ := current_cnf_checked_cache_success heap hi n f candidate p next hs
  have he : p.2.2.2=f := current_cnf_nary_truth_mask_injective n _ _ hk
  have hp := current_ilp_fixed_return_checked_provider p.2.2.1 p.2.1 p.2.2.2 hc
  simpa only [he] using hp

theorem current_cnf_checked_cache_group_provider (heap : CnfCheckedCacheHeap)
    (hi : CnfCheckedCacheInvariant heap) (group : List (List Int))
    (candidate : Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (p : CnfCheckedCachePacket (cnfFormmapGroupOrder group).length)
    (next : CnfCheckedCacheHeap) (vm : Nat → Option String)
    (hs : cnfCheckedCacheResolve heap _ (cnfFormmapSortedFunction group) candidate=some (p,next)) :
    MixedSourceProvider (cnfFormmapGroupMap group vm p.1 p.2.1
      (ilpPackedExtract (cnfFormmapGroupOrder group).length p.1
        (ilpPackedOffsetNormalize (cnfFormmapGroupOrder group).length p.1 p.2.2.1))) := by
  exact (current_cnf_checked_cache_provider heap hi _ _ candidate p next hs).2

def CnfCheckedCacheGroupResult : Type :=
  Σ group : List (List Int), CnfCheckedCachePacket (cnfFormmapGroupOrder group).length

def cnfCheckedCacheRun (offer : (group : List (List Int)) →
    Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length)) :
    CnfCheckedCacheHeap → List (List (List Int)) →
      Option (List CnfCheckedCacheGroupResult × CnfCheckedCacheHeap)
  | heap,[] => some ([],heap)
  | heap,group::groups =>
    match cnfCheckedCacheResolve heap _ (cnfFormmapSortedFunction group) (offer group) with
    | none => none
    | some (p,next) => match cnfCheckedCacheRun offer next groups with
      | none => none
      | some (results,last) => some (⟨group,p⟩::results,last)

theorem current_cnf_checked_cache_run_sound
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (groups : List (List (List Int))) (heap : CnfCheckedCacheHeap)
    (hi : CnfCheckedCacheInvariant heap) (results : List CnfCheckedCacheGroupResult)
    (last : CnfCheckedCacheHeap) (hs : cnfCheckedCacheRun offer heap groups=some (results,last)) :
    CnfCheckedCacheInvariant last ∧ results.map Sigma.fst=groups ∧
      ∀ result∈results,cnfCheckedCachePacketKey result.2=
        cnfNaryTruthMask _ (cnfFormmapSortedFunction result.1) ∧
        cnfCheckedCachePacketCheck result.2=true := by
  induction groups generalizing heap results last with
  | nil =>
    simp only [cnfCheckedCacheRun,Option.some.injEq,Prod.mk.injEq] at hs
    obtain ⟨rfl,rfl⟩ := hs
    exact ⟨hi,rfl,by simp⟩
  | cons group groups ih =>
    cases hh : cnfCheckedCacheResolve heap _ (cnfFormmapSortedFunction group) (offer group) with
    | none => simp [cnfCheckedCacheRun,hh] at hs
    | some pair =>
      obtain ⟨p,next⟩ := pair
      obtain ⟨hin,hkey,hcheck⟩ := current_cnf_checked_cache_success heap hi _ _ (offer group) p next hh
      cases ht : cnfCheckedCacheRun offer next groups with
      | none => simp [cnfCheckedCacheRun,hh,ht] at hs
      | some tail =>
        obtain ⟨rest,final⟩ := tail
        simp only [cnfCheckedCacheRun,hh,ht,Option.some.injEq,Prod.mk.injEq] at hs
        obtain ⟨rfl,rfl⟩ := hs
        obtain ⟨hfinal,hgroups,hrest⟩ := ih next hin rest final ht
        refine ⟨hfinal,?_,?_⟩
        · change group :: rest.map Sigma.fst=group::groups
          rw [hgroups]
        · intro result hm
          rcases List.mem_cons.mp hm with he | hm
          · subst result;exact ⟨hkey,hcheck⟩
          · exact hrest result hm

theorem current_cnf_checked_cache_run_providers
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (groups : List (List (List Int))) (results : List CnfCheckedCacheGroupResult)
    (last : CnfCheckedCacheHeap)
    (hs : cnfCheckedCacheRun offer cnfCheckedCacheEmpty groups=some (results,last))
    (vm : Nat → Option String) :
    results.map Sigma.fst=groups ∧ ∀ result∈results,
      MixedSourceProvider (cnfFormmapGroupMap result.1 vm result.2.1 result.2.2.1
        (ilpPackedExtract (cnfFormmapGroupOrder result.1).length result.2.1
          (ilpPackedOffsetNormalize (cnfFormmapGroupOrder result.1).length result.2.1
            result.2.2.2.1))) := by
  obtain ⟨_,hg,hcert⟩ := current_cnf_checked_cache_run_sound offer groups cnfCheckedCacheEmpty
    current_cnf_checked_cache_empty results last hs
  refine ⟨hg,?_⟩
  intro result hm
  obtain ⟨hk,hc⟩ := hcert result hm
  have he := current_cnf_nary_truth_mask_injective _ _ _ hk
  have hp := current_ilp_fixed_return_checked_provider result.2.2.2.1 result.2.2.1
    result.2.2.2.2 hc
  change IlpFunctionProvider _ _ (fun u => cnfFormmapSortedFunction result.1 u=true)
  simpa only [he] using hp.2

end CryptoQUBO
