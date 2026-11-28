module
public import CryptoQUBO.CurrentCnfNussleinLongCoveredEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongMetadataConsistent (metadata : String → Option (List String × Nat × Nat))
    (x : String → Bool) : Prop :=
  ∀ name value,metadata name=some value → cnfNaryMetadataEval value x=x name

theorem current_cnf_nusslein_long_metadata_eval_frame (value : List String × Nat × Nat)
    (used : List String) (hi : ∀ input∈value.1,input∈used) (x original : String → Bool)
    (hx : ∀ name∈used,x name=original name) : cnfNaryMetadataEval value x=cnfNaryMetadataEval value original := by
  have hm : value.1.map x=value.1.map original := List.map_congr_left (fun name hn => hx name (hi name hn))
  have hindex : cnfNaryMetadataIndex value.1 x=cnfNaryMetadataIndex value.1 original := by
    have h := congrArg (fun bs : List Bool => bs.foldl (fun acc b => 2*acc+b.toNat) 0) hm
    simpa only [cnfNaryMetadataIndex,List.foldl_map] using h
  simp only [cnfNaryMetadataEval,hindex]

theorem current_cnf_nusslein_long_canonical_extension {n : Nat} (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState) (original : String → Bool) :
    ∃ y : String → Bool,(∀ name∈initial.2.1,y name=original name) ∧
      ∀ j : Fin (cnfNussleinLongWidth n),
        y (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j)=
          cnfNussleinLongCountBits
            (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)) j := by
  let bits := cnfNussleinLongCountBits
    (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i))
  refine ⟨pesFreshNamedExtend initial.2.1 (cnfNussleinLongCandidates initial.1 (cnfNussleinLongWidth n)) original bits,
    current_pes_fresh_named_extend_used _ _ _ _,?_⟩
  intro j
  exact current_pes_fresh_named_extend_aux _ _ _ _ j

theorem current_cnf_nusslein_long_step_metadata_consistent {n : Nat} (base : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (original y : String → Bool) (hx : ∀ name∈initial.2.1,y name=original name)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original)
    (hbits : ∀ j : Fin (cnfNussleinLongWidth n),
      y (cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n) j)=
        cnfNussleinLongCountBits (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)) j) :
    cnfNussleinLongMetadataConsistent (cnfNussleinLongStateStep base flags keys initial).2.2.2.1 y := by
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  apply current_cnf_nusslein_long_metadata_invariant
  · intro name value hv
    have hs := hw.2.2.1 name value hv
    rw [current_cnf_nusslein_long_metadata_eval_frame value initial.2.1 hs.2 y original hx,
      hm name value hv,hx name hs.1]
  · intro p hp
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
    rw [current_cnf_nusslein_long_metadata_eval]
    have he : (fun i => Bool.xor (y ((initial.2.2.1 (keys i)).getD "")) (flags i))=
        (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)) := by
      funext i;rw [hx _ (hi i)]
    rw [he]
    exact (hbits j).symm

theorem current_cnf_nusslein_long_covered_step_witness {n N : Nat} (names : Fin N ↪o String)
    (base : Nat) (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial) (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hc : ∀ name∈(cnfNussleinLongStateStep base flags keys initial).2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    ∃ y : String → Bool,(∀ name∈initial.2.1,y name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinLongStateStep base flags keys initial).2.2.2.2 y=
        pesNamedFiniteEnergy names initial.2.2.2.2 original ∧
      cnfNussleinLongNamedClauseCost (fun _ => false) (cnfNussleinLongReplacementKeys base initial.1 n)
        (cnfNussleinLongStateStep base flags keys initial) y=cnfNussleinLongNamedClauseCost flags keys initial original ∧
      cnfNussleinLongMetadataConsistent (cnfNussleinLongStateStep base flags keys initial).2.2.2.1 y := by
  obtain ⟨y,hx,hbits⟩ := current_cnf_nusslein_long_canonical_extension flags keys initial original
  have hB : y ∘ cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)=
      cnfNussleinLongCountBits (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)) := by
    funext j;exact hbits j
  have hI : (fun i => Bool.xor (y ((initial.2.2.1 (keys i)).getD "")) (flags i))=
      (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)) := by
    funext i;rw [hx _ (hi i)]
  refine ⟨y,hx,?_,?_,current_cnf_nusslein_long_step_metadata_consistent base flags keys initial hw hb hi original y hx hm hbits⟩
  · rw [current_cnf_nusslein_long_covered_step_energy names base flags keys initial hb hi hc y,
      current_pes_named_initial_energy_frame names initial.2.2.2.2 initial.2.1 y original hw.2.2.2 hx,
      hI,hB,current_cnf_nusslein_long_canonical_square,add_zero]
  · rw [current_cnf_nusslein_long_replacement_cost,hB]
    simp only [cnfNussleinLongNamedClauseCost,cnfNussleinLongClauseCost,current_cnf_nusslein_long_count_truth]

end CryptoQUBO
