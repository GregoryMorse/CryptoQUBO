module
public import CryptoQUBO.CurrentCnfNussleinFreshProjection
public import CryptoQUBO.CurrentCnfCommonTraceFoldBridge
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual WFF tuple (ordered input names, NARYFUNC tag, truth-table mask).
def cnfNussleinMetadataValue (kind : Fin 8) (a b c : String) : List String × Nat × Nat :=
  let args := cnfNussleinCoordinates kind a b c
  if kind.val=7 then ([args.1,args.2.1,args.2.2],0,1)
  else ([args.1,args.2.1],0,if (cnfNussleinSignedKind kind).val=2 then 13 else 14)

def cnfNussleinMetadataIndex (kind : Fin 8) (a b c : Bool) : Nat :=
  let args := cnfNussleinSignedArgs kind a b c
  if kind.val=7 then 4*args.1.toNat+2*args.2.1.toNat+args.2.2.toNat
  else 2*args.1.toNat+args.2.1.toNat

theorem current_cnf_nusslein_metadata_decode (kind : Fin 8) (a b c : Bool) (A B C : String) :
    ((cnfNussleinMetadataValue kind A B C).2.2 / 2^(cnfNussleinMetadataIndex kind a b c))%2=1 ↔
      (let args := cnfNussleinSignedArgs kind a b c
       cnfNussleinWitness (cnfNussleinSignedKind kind) args.1 args.2.1 args.2.2)=true := by
  fin_cases kind <;> cases a <;> cases b <;> cases c <;>
    norm_num [cnfNussleinMetadataValue,cnfNussleinMetadataIndex,cnfNussleinSignedArgs,
      cnfNussleinCoordinates,cnfNussleinSignedKind,cnfNussleinWitness]

def cnfNussleinMetadataRun {p : Nat} (kind : Fin p → Fin 8) (a b c labels : Fin p → String)
    (order : List (Fin p)) (initial : String → Option (List String × Nat × Nat)) :
    String → Option (List String × Nat × Nat) :=
  order.foldl (fun old j => Function.update old (labels j)
    (some (cnfNussleinMetadataValue (kind j) (a j) (b j) (c j)))) initial

theorem current_cnf_nusslein_metadata_frame {p : Nat} (kind : Fin p → Fin 8)
    (a b c labels : Fin p → String) (order : List (Fin p))
    (initial : String → Option (List String × Nat × Nat)) (name : String)
    (hne : ∀ j∈order,name≠labels j) :
    cnfNussleinMetadataRun kind a b c labels order initial name=initial name := by
  induction order generalizing initial with
  | nil => rfl
  | cons j rest ih =>
    change cnfNussleinMetadataRun kind a b c labels rest
      (Function.update initial (labels j) (some (cnfNussleinMetadataValue (kind j) (a j) (b j) (c j)))) name=_
    rw [ih _ (fun k hk => hne k (List.mem_cons_of_mem j hk))]
    exact Function.update_of_ne (hne j (by simp)) _ _

theorem current_cnf_nusslein_metadata_lookup {p : Nat} (kind : Fin p → Fin 8)
    (a b c labels : Fin p → String) (order : List (Fin p))
    (initial : String → Option (List String × Nat × Nat)) (hinj : Function.Injective labels)
    (j : Fin p) (hj : j∈order) :
    cnfNussleinMetadataRun kind a b c labels order initial (labels j)=
      some (cnfNussleinMetadataValue (kind j) (a j) (b j) (c j)) := by
  induction order generalizing initial with
  | nil => simp at hj
  | cons k rest ih =>
    change cnfNussleinMetadataRun kind a b c labels rest
      (Function.update initial (labels k) (some (cnfNussleinMetadataValue (kind k) (a k) (b k) (c k)))) (labels j)=_
    by_cases ht : j∈rest
    · exact ih _ ht
    · have he : j=k := (List.mem_cons.mp hj).resolve_right ht
      subst k
      rw [current_cnf_nusslein_metadata_frame]
      · simp
      · intro k hk heq
        exact ht (hinj heq ▸ hk)

def cnfNussleinHelperResult {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String) :
    Nat × (Nat → Option String) × (String → Option (List String × Nat × Nat)) × PesNamedSparseState String :=
  let labels := pesFreshAuxLabels used (fun j : Fin p => "s" ++ toString (start+j.val))
  (start+p,cnfCommonAllocationVarMap base start vm (List.ofFn labels),
    cnfNussleinMetadataRun kind a b c labels (List.finRange p) metadata,
    cnfNussleinNamedRun kind a b c labels (List.finRange p) initial)

theorem current_cnf_nusslein_helper_counter {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String) :
    (cnfNussleinHelperResult base start used vm metadata kind a b c initial).1=start+p := rfl

theorem current_cnf_nusslein_helper_varmap_lookup {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String) (j : Fin p) :
    (cnfNussleinHelperResult base start used vm metadata kind a b c initial).2.1
      (base+start+1+j.val)=some (pesFreshAuxLabels used
        (fun k : Fin p => "s" ++ toString (start+k.val)) j) := by
  change cnfCommonAllocationVarMap base start vm _ _=_
  rw [current_cnf_common_allocation_labels_ofFn]
  have he : base+start+1+j.val=cnfCommonAllocationKey base start j.val := by
    unfold cnfCommonAllocationKey;omega
  rw [he]
  exact current_cnf_common_allocation_varmap_fresh_labels base start p vm used j

theorem current_cnf_nusslein_helper_varmap_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String)
    (hb : ∀ k,vm k≠none → k≤base) :
    ∀ k,vm k≠none → (cnfNussleinHelperResult base start used vm metadata kind a b c initial).2.1 k=vm k :=
  current_cnf_common_allocation_varmap_original_frame base start vm _ hb

theorem current_cnf_nusslein_helper_metadata_lookup {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String) (j : Fin p) :
    (cnfNussleinHelperResult base start used vm metadata kind a b c initial).2.2.1
      (pesFreshAuxLabels used (fun k : Fin p => "s" ++ toString (start+k.val)) j)=
        some (cnfNussleinMetadataValue (kind j) (a j) (b j) (c j)) := by
  apply current_cnf_nusslein_metadata_lookup
  · exact current_pes_fresh_aux_injective used _
  · simp

theorem current_cnf_nusslein_helper_metadata_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String) (initial : PesNamedSparseState String)
    (name : String) (hm : name∈used) :
    (cnfNussleinHelperResult base start used vm metadata kind a b c initial).2.2.1 name=metadata name := by
  apply current_cnf_nusslein_metadata_frame
  intro j _ he
  exact current_pes_fresh_aux_disjoint used _ j (he ▸ hm)

theorem current_cnf_nusslein_helper_projected_zero {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (kind : Fin p → Fin 8) (a b c : Fin p → String)
    (ha : ∀ j,a j∈used) (hb : ∀ j,b j∈used) (hc : ∀ j,c j∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) (original : String → Bool) :
    let names := cnfCommonTraceNames used start p
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinHelperResult base start used vm metadata kind a b c initial).2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ j,cnfCommonAuxTruth (kind j) (original (a j)) (original (b j)) (original (c j))=true :=
  current_cnf_nusslein_inventory_zero_set used start kind a b c ha hb hc initial hs original

end CryptoQUBO
