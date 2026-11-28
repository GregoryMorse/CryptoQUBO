module
public import CryptoQUBO.CurrentCnfNussleinLongSparse
public import CryptoQUBO.CurrentCnfNussleinLongAllocation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongPhysicalRun {n : Nat} (flags : Assignment n) (inputs : Fin n → String)
    (aux : Fin (cnfNussleinLongWidth n) → String) (initial : PesNamedSparseState String) :
    PesNamedSparseState String :=
  pesNamedEmissionEventRun initial (cnfNussleinLongSquareEvents (cnfNussleinLongTerms flags inputs aux))

theorem current_cnf_nusslein_long_physical_energy {n N : Nat} (names : Fin N ↪o String)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin (cnfNussleinLongWidth n) → Fin N)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfNussleinLongPhysicalRun flags (names ∘ inputs) (names ∘ aux) initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfNussleinLongSquare (fun i => Bool.xor (x (names (inputs i))) (flags i)) (x ∘ names ∘ aux) := by
  let terms : List (Int × Option (Fin N)) := [(∑ i,bit (flags i),none)]++
    List.ofFn (fun i : Fin n => (if flags i then -1 else 1,some (inputs i)))++
    List.ofFn (fun j : Fin (cnfNussleinLongWidth n) => (-(2 : Int)^j.val,some (aux j)))
  have hm : terms.map (fun a => (a.1,a.2.map names))=cnfNussleinLongTerms flags (names ∘ inputs) (names ∘ aux) := by
    simp [terms,cnfNussleinLongTerms,List.map_ofFn,Function.comp_def]
  have h := current_cnf_nusslein_long_sparse_square names terms initial x
  dsimp only at h
  rw [hm,current_cnf_nusslein_long_terms_value] at h
  exact h

theorem current_cnf_nusslein_long_allocated_energy {n : Nat} (used : List String) (start : Nat)
    (flags : Assignment n) (inputs : Fin n → String) (hi : ∀ i,inputs i∈used)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let names := cnfNussleinLongNames used start (cnfNussleinLongWidth n)
    let aux := cnfNussleinLongAux used start (cnfNussleinLongWidth n)
    pesNamedFiniteEnergy names (cnfNussleinLongPhysicalRun flags inputs aux initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfNussleinLongSquare (fun i => Bool.xor (x (inputs i)) (flags i)) (x ∘ aux) := by
  intro names aux
  let idx := cnfNussleinLongIndex used start (cnfNussleinLongWidth n)
  have hI : names ∘ (idx ∘ inputs)=inputs := by
    funext i;exact current_cnf_nusslein_long_index_used used start _ _ (hi i)
  have hA : names ∘ (idx ∘ aux)=aux := by
    funext j;exact current_cnf_nusslein_long_index_aux used start _ j
  have h := current_cnf_nusslein_long_physical_energy names flags (idx ∘ inputs) (idx ∘ aux) initial x
  simpa only [←Function.comp_apply (f:=names),hI,hA,Function.comp_assoc] using h

theorem current_cnf_nusslein_long_physical_lower {n : Nat} (used : List String) (start : Nat)
    (flags : Assignment n) (inputs : Fin n → String) (hi : ∀ i,inputs i∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original x : String → Bool) (hx : ∀ name∈used,x name=original name) :
    let names := cnfNussleinLongNames used start (cnfNussleinLongWidth n)
    let aux := cnfNussleinLongAux used start (cnfNussleinLongWidth n)
    pesNamedFiniteEnergy names initial original+
      cnfNussleinLongClauseCost (fun i => Bool.xor (original (inputs i)) (flags i))≤
      pesNamedFiniteEnergy names (cnfNussleinLongPhysicalRun flags inputs aux initial) x+
        cnfNussleinLongClauseCost (x ∘ aux) := by
  intro names aux
  rw [current_cnf_nusslein_long_allocated_energy used start flags inputs hi initial x,
    current_pes_named_initial_energy_frame names initial used x original hs hx]
  have he : (fun i => Bool.xor (x (inputs i)) (flags i))=
      (fun i => Bool.xor (original (inputs i)) (flags i)) := by
    funext i;rw [hx _ (hi i)]
  rw [he]
  have h := current_cnf_nusslein_long_step_lower
    (fun i => Bool.xor (original (inputs i)) (flags i)) (x ∘ aux)
  dsimp only [aux] at *
  omega

theorem current_cnf_nusslein_long_physical_witness {n : Nat} (used : List String) (start : Nat)
    (flags : Assignment n) (inputs : Fin n → String) (hi : ∀ i,inputs i∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let names := cnfNussleinLongNames used start (cnfNussleinLongWidth n)
    let aux := cnfNussleinLongAux used start (cnfNussleinLongWidth n)
    let literals := fun i => Bool.xor (original (inputs i)) (flags i)
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongPhysicalRun flags inputs aux initial) x=
        pesNamedFiniteEnergy names initial original ∧
      cnfNussleinLongClauseCost (x ∘ aux)=cnfNussleinLongClauseCost literals ∧
      ∀ j : Fin (cnfNussleinLongWidth n),x (aux j)=
        decide (population n literals∈(Finset.Icc 1 n).filter (fun z => Nat.testBit z j.val=true)) := by
  intro names aux literals
  let bits := cnfNussleinLongCountBits literals
  let x := pesFreshNamedExtend used (cnfNussleinLongCandidates start (cnfNussleinLongWidth n)) original bits
  have hx : ∀ name∈used,x name=original name := current_pes_fresh_named_extend_used used
    (cnfNussleinLongCandidates start (cnfNussleinLongWidth n)) original bits
  have hb : x ∘ aux=bits := by
    funext j;exact current_pes_fresh_named_extend_aux used _ original bits j
  have hl : (fun i => Bool.xor (x (inputs i)) (flags i))=literals := by
    funext i;rw [hx _ (hi i)]
  refine ⟨x,hx,?_,?_,?_⟩
  · rw [current_cnf_nusslein_long_allocated_energy used start flags inputs hi initial x,
      current_pes_named_initial_energy_frame names initial used x original hs hx,hl,hb]
    have hz := current_cnf_nusslein_long_canonical_square literals
    simp only [bits,hz,add_zero]
  · rw [hb]
    simp only [bits,cnfNussleinLongClauseCost,current_cnf_nusslein_long_count_truth]
  · intro j
    have hv : x (aux j)=bits j := congrFun hb j
    rw [hv]
    apply Bool.eq_iff_iff.mpr
    simpa only [decide_eq_true_eq] using current_cnf_nusslein_long_metadata_bit literals j

end CryptoQUBO
