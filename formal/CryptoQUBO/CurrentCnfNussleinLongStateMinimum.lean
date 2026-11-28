module
public import CryptoQUBO.CurrentCnfNussleinLongState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_state_lower {n : Nat} (base : Nat) (flags : Assignment n)
    (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hs : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original x : String → Bool) (hx : ∀ name∈initial.2.1,x name=original name) :
    let names := cnfNussleinLongNames initial.2.1 initial.1 (cnfNussleinLongWidth n)
    let aux := cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)
    pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfNussleinLongClauseCost (fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i))≤
      pesNamedFiniteEnergy names (cnfNussleinLongStateStep base flags keys initial).2.2.2.2 x+
        cnfNussleinLongClauseCost (x ∘ aux) := by
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  exact current_cnf_nusslein_long_physical_lower _ _ _ _ hi _ hs original x hx

theorem current_cnf_nusslein_long_state_minimizing_metadata {n : Nat} (base : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1)
    (hi : ∀ i,(initial.2.2.1 (keys i)).getD ""∈initial.2.1)
    (hs : ∀ u v,(initial.2.2.2.2.entries (u,v)).getD 0≠0 → u∈initial.2.1 ∧ v∈initial.2.1)
    (original : String → Bool) :
    let names := cnfNussleinLongNames initial.2.1 initial.1 (cnfNussleinLongWidth n)
    let aux := cnfNussleinLongAux initial.2.1 initial.1 (cnfNussleinLongWidth n)
    let literals := fun i => Bool.xor (original ((initial.2.2.1 (keys i)).getD "")) (flags i)
    let final := cnfNussleinLongStateStep base flags keys initial
    ∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names final.2.2.2.2 x=pesNamedFiniteEnergy names initial.2.2.2.2 original ∧
      cnfNussleinLongClauseCost (x ∘ aux)=cnfNussleinLongClauseCost literals ∧
      ∀ j : Fin (cnfNussleinLongWidth n),final.2.2.1 (base+initial.1+1+j.val)=some (aux j) ∧
        ∃ value,final.2.2.2.1 (aux j)=some value ∧ cnfNaryMetadataEval value x=x (aux j) := by
  intro names aux literals final
  obtain ⟨x,hx,he,hc,hbits⟩ := current_cnf_nusslein_long_physical_witness initial.2.1 initial.1 flags
    (fun i => (initial.2.2.1 (keys i)).getD "") hi initial.2.2.2.2 hs original
  refine ⟨x,hx,?_,hc,?_⟩
  · dsimp only [final]
    rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
    exact he
  · intro j
    refine ⟨current_cnf_nusslein_long_state_numeric base flags keys initial j,
      cnfNussleinLongMetadataValue flags (fun i => (initial.2.2.1 (keys i)).getD "") j,
      current_cnf_nusslein_long_state_metadata base flags keys initial hb j,?_⟩
    rw [cnfNussleinLongMetadataValue,current_cnf_nary_truth_mask_eval]
    have hl : (fun i => Bool.xor (x ((initial.2.2.1 (keys i)).getD "")) (flags i))=literals := by
      funext i;rw [hx _ (hi i)]
    change decide (population n (fun i => Bool.xor (x ((initial.2.2.1 (keys i)).getD "")) (flags i))∈
      (Finset.Icc 1 n).filter (fun z => Nat.testBit z j.val=true))=x (aux j)
    rw [hl]
    exact (hbits j).symm

theorem current_cnf_nusslein_long_state_old_metadata {n : Nat} (base : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hb : ∀ i,keys i≤base+initial.1) (name : String) (hn : name∈initial.2.1) :
    (cnfNussleinLongStateStep base flags keys initial).2.2.2.1 name=initial.2.2.2.1 name := by
  rw [current_cnf_nusslein_long_state_snapshot base flags keys initial hb]
  exact current_cnf_nusslein_long_reserved_metadata _ _ _ _ _ name hn

theorem current_cnf_nusslein_long_state_old_numeric {n : Nat} (base : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (key : Nat) (hk : key≤base+initial.1) :
    (cnfNussleinLongStateStep base flags keys initial).2.2.1 key=initial.2.2.1 key := by
  apply current_cnf_common_allocation_varmap_below
  unfold cnfCommonAllocationKey
  omega

end CryptoQUBO
