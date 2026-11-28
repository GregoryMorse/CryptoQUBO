module
public import CryptoQUBO.CurrentCnfNaryTruthTable
public import CryptoQUBO.CurrentCnfNussleinLongPhysical
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongMetadataValue {n : Nat} (flags : Assignment n) (inputs : Fin n → String)
    (j : Fin (cnfNussleinLongWidth n)) : List String × Nat × Nat :=
  (List.ofFn inputs,0,cnfNaryTruthMask n (fun bits =>
    decide (population n (fun i => Bool.xor (bits i) (flags i))∈
      (Finset.Icc 1 n).filter (fun z => Nat.testBit z j.val=true))))

theorem current_cnf_nusslein_long_metadata_eval {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (j : Fin (cnfNussleinLongWidth n)) (x : String → Bool) :
    cnfNaryMetadataEval (cnfNussleinLongMetadataValue flags inputs j) x=
      cnfNussleinLongCountBits (fun i => Bool.xor (x (inputs i)) (flags i)) j := by
  rw [cnfNussleinLongMetadataValue,current_cnf_nary_truth_mask_eval]
  apply Bool.eq_iff_iff.mpr
  simpa only [decide_eq_true_eq,Function.comp_apply] using
    (current_cnf_nusslein_long_metadata_bit (fun i => Bool.xor (x (inputs i)) (flags i)) j).symm

def cnfNussleinLongMetadataWrites {n : Nat} (flags : Assignment n) (inputs : Fin n → String)
    (aux : Fin (cnfNussleinLongWidth n) → String) : List (String × (List String × Nat × Nat)) :=
  List.ofFn (fun j => (aux j,cnfNussleinLongMetadataValue flags inputs j))

def cnfNussleinLongMetadataRun (writes : List (String × (List String × Nat × Nat)))
    (initial : String → Option (List String × Nat × Nat)) : String → Option (List String × Nat × Nat) :=
  writes.foldl (fun old p => Function.update old p.1 (some p.2)) initial

theorem current_cnf_nusslein_long_metadata_frame
    (writes : List (String × (List String × Nat × Nat)))
    (initial : String → Option (List String × Nat × Nat)) (name : String)
    (hn : ∀ p∈writes,name≠p.1) : cnfNussleinLongMetadataRun writes initial name=initial name := by
  induction writes generalizing initial with
  | nil => rfl
  | cons p rest ih =>
    change cnfNussleinLongMetadataRun rest (Function.update initial p.1 (some p.2)) name=_
    rw [ih _ (fun q hq => hn q (List.mem_cons_of_mem p hq))]
    exact Function.update_of_ne (hn p (by simp)) _ _

theorem current_cnf_nusslein_long_metadata_lookup
    (writes : List (String × (List String × Nat × Nat)))
    (initial : String → Option (List String × Nat × Nat)) (hd : (writes.map Prod.fst).Nodup)
    (p : String × (List String × Nat × Nat)) (hp : p∈writes) :
    cnfNussleinLongMetadataRun writes initial p.1=some p.2 := by
  induction writes generalizing initial with
  | nil => simp at hp
  | cons q rest ih =>
    simp only [List.map_cons,List.nodup_cons] at hd
    change cnfNussleinLongMetadataRun rest (Function.update initial q.1 (some q.2)) p.1=_
    rcases List.mem_cons.mp hp with he|hp
    · subst p
      rw [current_cnf_nusslein_long_metadata_frame]
      · simp
      · intro p hp he
        exact hd.1 (List.mem_map.mpr ⟨p,hp,he.symm⟩)
    · exact ih _ hd.2 hp

theorem current_cnf_nusslein_long_allocated_metadata {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (used : List String) (start : Nat)
    (initial : String → Option (List String × Nat × Nat)) (j : Fin (cnfNussleinLongWidth n)) :
    cnfNussleinLongMetadataRun
      (cnfNussleinLongMetadataWrites flags inputs (cnfNussleinLongAux used start (cnfNussleinLongWidth n)))
      initial (cnfNussleinLongAux used start (cnfNussleinLongWidth n) j)=
        some (cnfNussleinLongMetadataValue flags inputs j) := by
  refine current_cnf_nusslein_long_metadata_lookup _ initial ?_
    (cnfNussleinLongAux used start (cnfNussleinLongWidth n) j,cnfNussleinLongMetadataValue flags inputs j) ?_
  · simp only [cnfNussleinLongMetadataWrites,List.map_ofFn,Function.comp_def]
    exact List.nodup_ofFn.mpr (current_pes_fresh_aux_injective used _)
  · exact List.mem_ofFn.mpr ⟨j,rfl⟩

theorem current_cnf_nusslein_long_reserved_metadata {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (used : List String) (start : Nat)
    (initial : String → Option (List String × Nat × Nat)) (name : String) (hn : name∈used) :
    cnfNussleinLongMetadataRun
      (cnfNussleinLongMetadataWrites flags inputs (cnfNussleinLongAux used start (cnfNussleinLongWidth n)))
      initial name=initial name := by
  apply current_cnf_nusslein_long_metadata_frame
  intro p hp he
  obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
  have he' : name=cnfNussleinLongAux used start (cnfNussleinLongWidth n) j := he
  exact current_cnf_nusslein_long_aux_disjoint used start _ j (he' ▸ hn)

end CryptoQUBO
