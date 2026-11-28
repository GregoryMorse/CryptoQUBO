module
public import CryptoQUBO.CurrentCnfCommonAllocationVarMap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonMetadataFamily {m : Nat} (labels a b : Fin m → String) (columns : Fin m → Fin 10)
    (order : List (Fin m)) (initial : String → Option ((String × String) × Nat)) :
    String → Option ((String × String) × Nat) :=
  order.foldl (fun old j => cnfCommonSubmapUpdate old (labels j) (a j) (b j) (columns j)) initial

theorem current_cnf_common_metadata_family_frame {m : Nat} (labels a b : Fin m → String)
    (columns : Fin m → Fin 10) (order : List (Fin m))
    (initial : String → Option ((String × String) × Nat)) (name : String)
    (hne : ∀ j∈order,name≠labels j) :
    cnfCommonMetadataFamily labels a b columns order initial name=initial name := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change cnfCommonMetadataFamily labels a b columns rest
      (cnfCommonSubmapUpdate initial (labels j) (a j) (b j) (columns j)) name=_
    rw [ih _ (fun k hk => hne k (List.mem_cons_of_mem j hk))]
    exact current_cnf_common_submap_frame initial _ _ _ name _ (hne j (by simp))

theorem current_cnf_common_metadata_family_lookup {m : Nat} (labels a b : Fin m → String)
    (columns : Fin m → Fin 10) (order : List (Fin m))
    (initial : String → Option ((String × String) × Nat)) (hinj : Function.Injective labels)
    (j : Fin m) (hj : j∈order) :
    cnfCommonMetadataFamily labels a b columns order initial (labels j)=
      some ((a j,b j),cnfCommonSubMask (columns j)) := by
  induction order generalizing initial with
  | nil => simp at hj
  | cons k rest ih =>
    change cnfCommonMetadataFamily labels a b columns rest
      (cnfCommonSubmapUpdate initial (labels k) (a k) (b k) (columns k)) (labels j)=_
    by_cases ht : j∈rest
    · exact ih _ ht
    · have he : j=k := (List.mem_cons.mp hj).resolve_right ht
      subst k
      rw [current_cnf_common_metadata_family_frame]
      · exact current_cnf_common_submap_lookup initial _ _ _ _
      · intro k hk heq
        exact ht (hinj heq ▸ hk)

theorem current_cnf_common_metadata_family_reserved_frame {m : Nat} (used : List String)
    (candidates a b : Fin m → String) (columns : Fin m → Fin 10) (order : List (Fin m))
    (initial : String → Option ((String × String) × Nat)) (name : String) (hm : name∈used) :
    cnfCommonMetadataFamily (pesFreshAuxLabels used candidates) a b columns order initial name=
      initial name := by
  apply current_cnf_common_metadata_family_frame
  intro j _ he
  exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hm)

theorem current_cnf_common_metadata_family_witness {m : Nat} (used : List String)
    (candidates a b : Fin m → String) (columns : Fin m → Fin 10)
    (ha : ∀ j,a j∈used) (hb : ∀ j,b j∈used)
    (initial : String → Option ((String × String) × Nat)) (original : String → Bool) :
    let labels := pesFreshAuxLabels used candidates
    let x := pesFreshNamedExtend used candidates original
      (fun j => cnfCommonAuxSub (columns j) (original (a j)) (original (b j)))
    ∀ j,cnfCommonMetadataFamily labels a b columns (List.finRange m) initial (labels j)=
      some ((a j,b j),cnfCommonSubMask (columns j)) ∧
      ((cnfCommonSubMask (columns j) / 2^(2*(x (a j)).toNat+(x (b j)).toNat))%2=1 ↔
        x (labels j)=true) := by
  intro labels x j
  constructor
  · exact current_cnf_common_metadata_family_lookup labels a b columns _ initial
      (current_pes_fresh_aux_injective used candidates) j (by simp)
  · dsimp only [x,labels]
    rw [current_pes_fresh_named_extend_used used candidates original _ _ (ha j),
      current_pes_fresh_named_extend_used used candidates original _ _ (hb j),
      current_pes_fresh_named_extend_aux]
    exact current_cnf_common_submask_decode _ _ _

theorem current_cnf_common_source_allocated_finder_zero_set {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (originalRows : List (List Int)) (priorGroups : List (List (List Int)))
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (initial : PesNamedSparseState String) (used : List String)
    (hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (base start : Nat) (initialVarMap : Nat → Option String) (original : String → Bool) :
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    let labels := cnfCommonAllocationLabels used start groups.length
    ∀ (s : Fin groups.length → Fin N),
      (∀ j,cnfCommonAllocationVarMap base start initialVarMap labels
        (cnfCommonAllocationKey base start j.val)=some (names (s j))) →
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names (cnfCommonFinderFamilyRun names varmap groups s initial) x=
          pesNamedFiniteEnergy names initial original) ↔
        ∀ row∈originalRows,row.length=3 → cnfSignedTruth row (fun v => original (names (varmap v)))=true) := by
  intro groups labels s hphysical
  apply current_cnf_common_finder_family_zero_set names varmap originalRows priorGroups hd hl hn
    initial used hr hs original s (fun j => "s" ++ toString (start+j.val))
  intro j
  exact Option.some.inj ((hphysical j).symm.trans
    (current_cnf_common_allocation_varmap_fresh_labels base start groups.length initialVarMap used j))

end CryptoQUBO
