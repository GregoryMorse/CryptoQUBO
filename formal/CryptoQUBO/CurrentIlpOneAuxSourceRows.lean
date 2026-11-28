module
public import CryptoQUBO.CurrentIlpOneAuxLinearization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def IlpOneAuxSourceRows {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset C : Int) (table : Fin (2^n) → Fin 1 → Bool)
    (f : Assignment n → Bool) : Prop :=
  ∀ u : Assignment n,∃ (products : Fin n → Int) (paux : Int),
    let s := table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ 0
    (∀ i,u i=true → -products i-C*bit s≤0 ∧
      -products i+C*bit s+cross i≤C ∧ products i-C*bit s≤0 ∧
        products i+C*bit s-cross i≤C) ∧
    (-paux-C*bit s≤0 ∧ -paux+C*bit s+aux≤C ∧
      paux-C*bit s≤0 ∧ paux+C*bit s-aux≤C) ∧
    (if f u then ilpOneAuxLinearized input offset u products paux=0
      else -ilpOneAuxLinearized input offset u products paux≤ -olderSynthesisViolation f u) ∧
    -ilpOneAuxFlipped input cross aux offset u products paux≤ -olderSynthesisViolation f u

theorem current_ilp_binary_of_residual (v : Int) (raw tol err : Rat)
    (hs : -tol≤raw ∧ raw≤1+tol) (hr : |(v:Rat)-raw|≤err)
    (hbudget : tol+err<1) : 0≤v ∧ v≤1 := by
  have hu : v≤1 := current_ilp_integer_le_of_residual v 1 raw tol err hs.2 hr hbudget
  have hl : -v≤0 := current_ilp_integer_le_of_residual (-v) 0 (-raw) tol err
    (by push_cast; linarith [hs.1])
    (by simpa only [Int.cast_neg,neg_sub_neg,abs_sub_comm] using hr) hbudget
  omega

theorem current_ilp_allsubs_binary_of_residual (n m : Nat) (full : List Int)
    (raw : Fin (2^n) → Fin m → Rat) (tol err : Rat)
    (hs : ∀ i j,-tol≤raw i j ∧ raw i j≤1+tol)
    (hr : ∀ (i : Fin (2^n)) (j : Fin m),
      |(((full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0:Int):Rat)-raw i j|≤err)
    (hbudget : tol+err<1) :
    ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1 := by
  intro i j
  exact current_ilp_binary_of_residual _ (raw i j) tol err (hs i j) (hr i j) hbudget

theorem current_ilp_one_aux_source_prefix {n : Nat} (input extra : List Int)
    (cross : Fin n → Int) (aux offset : Int) (hi : input.length=n*(n+1)/2) :
    (ilpOneAuxVector input cross aux offset++extra).take ((n+1)*(n+2)/2+1)=
      ilpOneAuxVector input cross aux offset := by
  rw [←current_ilp_one_aux_vector_length input cross aux offset hi]
  exact List.take_left

theorem current_ilp_one_aux_source_rows {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset C : Int) (table : Fin (2^n) → Fin 1 → Bool)
    (f : Assignment n → Bool) (hi : input.length=n*(n+1)/2)
    (hb : ∀ i,-C≤cross i ∧ cross i≤C) (ha : -C≤aux ∧ aux≤C)
    (hr : IlpOneAuxSourceRows input cross aux offset C table f) :
    IlpAllsubsTableRows (ilpOneAuxVector input cross aux offset) table f := by
  intro u
  dsimp only
  obtain ⟨products,paux,hc,hp,hd,hf⟩ := hr u
  let s := table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ 0
  have he := current_ilp_one_aux_linearization_exact input cross aux offset C hi u s
    products paux hb ha hc hp
  have ht : table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩=
      (fun _ : Fin 1 => s) := by
    funext j
    have hj : j=0 := Fin.eq_zero j
    subst j
    rfl
  constructor
  · rw [ht]
    cases hu : f u <;> simpa only [hu,Bool.false_eq_true,↓reduceIte,
      current_ilp_packed_neg,←he.1] using hd
  · intro bad hex
    have hb0 : bad 0=true := by
      obtain ⟨j,hj⟩ := hex
      simpa only [Fin.eq_zero j] using hj
    have heq : (fun j => Bool.xor
        (table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j) (bad j))=
        (fun _ : Fin 1 => !s) := by
      funext j
      have hj : j=0 := Fin.eq_zero j
      subst j
      change Bool.xor s (bad 0)=!s
      rw [hb0]
      cases s <;> rfl
    rw [heq,current_ilp_packed_neg,←he.2]
    exact hf

theorem current_cnf_formmap_one_aux_source_provider (group : List (List Int))
    (input full : List Int) (cross : Fin (cnfFormmapGroupOrder group).length → Int)
    (aux offset C : Int)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hi : let n := (cnfFormmapGroupOrder group).length
      input.length=n*(n+1)/2)
    (hc : ∀ i,-C≤cross i ∧ cross i≤C) (ha : -C≤aux ∧ aux≤C)
    (hb : let n := (cnfFormmapGroupOrder group).length
      ∀ (i : Fin (2^n)) (j : Fin 1),
        let v := (full[(n+1)*(n+2)/2+1+i.val+j.val]?).getD 0
        0≤v ∧ v≤1)
    (hr : IlpOneAuxSourceRows input cross aux offset C
      (ilpAllsubsReadTable (cnfFormmapGroupOrder group).length 1 full) cached) :
    IlpFunctionProvider
      (ilpPackedExtract (cnfFormmapGroupOrder group).length 1
        (ilpPackedOffsetNormalize (cnfFormmapGroupOrder group).length 1
          (ilpOneAuxVector input cross aux offset)))
      (fun j => (ilpAllsubsSourceCode (cnfFormmapGroupOrder group).length 1 full j).toNat)
      (fun u => cnfFormmapSortedFunction group u=true) := by
  apply current_cnf_formmap_allsubs_cache_provider group 1 full
    (ilpOneAuxVector input cross aux offset) cached hk
  · simpa only [Nat.mul_one,Nat.add_assoc] using hb
  · exact ⟨by simpa only [Nat.add_assoc] using
      current_ilp_one_aux_vector_length input cross aux offset hi,
      current_ilp_one_aux_source_rows input cross aux offset C _ cached hi hc ha hr⟩

end CryptoQUBO
