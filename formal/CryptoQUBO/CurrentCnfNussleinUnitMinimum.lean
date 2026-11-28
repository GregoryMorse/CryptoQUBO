module
public import CryptoQUBO.CurrentCnfNussleinFreshProjection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_packet_unit_witness (kind : Fin 4) (a b c : Bool) :
    cnfCommonAuxEnergy (cnfNussleinPacket kind) a b c (cnfNussleinWitness kind a b c)=
      (if cnfNussleinTruth kind a b c then 0 else 1) := by
  fin_cases kind <;> cases a <;> cases b <;> cases c <;>
    norm_num [cnfNussleinTruth,cnfNussleinWitness,cnfNussleinPacket,cnfCommonAuxEnergy]

def cnfNussleinCanonicalBit (kind : Fin 8) (a b c : Bool) : Bool :=
  let args := cnfNussleinSignedArgs kind a b c
  cnfNussleinWitness (cnfNussleinSignedKind kind) args.1 args.2.1 args.2.2

theorem current_cnf_nusslein_signed_unit_witness (kind : Fin 8) (a b c : Bool) :
    cnfNussleinSignedEnergy kind a b c (cnfNussleinCanonicalBit kind a b c)=
      (if cnfCommonAuxTruth kind a b c then 0 else 1) := by
  rw [←current_cnf_nusslein_signed_truth kind a b c]
  exact current_cnf_nusslein_packet_unit_witness _ _ _ _

def cnfNussleinFamilyViolationCost {p : Nat} (kind : Fin p → Fin 8)
    (a b c : Fin p → Bool) : Int :=
  ∑ j,if cnfCommonAuxTruth (kind j) (a j) (b j) (c j) then 0 else 1

theorem current_cnf_nusslein_family_unit_lower {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → Bool) :
    cnfNussleinFamilyViolationCost kind a b c≤cnfNussleinFamilyEnergy kind a b c s := by
  apply Finset.sum_le_sum
  intro j _
  exact current_cnf_nusslein_signed_lower _ _ _ _ _

theorem current_cnf_nusslein_family_unit_witness {p : Nat} (kind : Fin p → Fin 8)
    (a b c : Fin p → Bool) :
    cnfNussleinFamilyEnergy kind a b c (fun j => cnfNussleinCanonicalBit (kind j) (a j) (b j) (c j))=
      cnfNussleinFamilyViolationCost kind a b c := by
  apply Finset.sum_congr rfl
  intro j _
  exact current_cnf_nusslein_signed_unit_witness _ _ _ _

theorem current_cnf_nusslein_fresh_family_unit_minimum {N p : Nat} (names : Fin N ↪o String)
    (kind : Fin p → Fin 8) (a b c s : Fin p → Fin N) (initial : PesNamedSparseState String)
    (used : List String) (candidates : Fin p → String)
    (halloc : ∀ j,names (s j)=pesFreshAuxLabels used candidates j)
    (ha : ∀ j,names (a j)∈used) (hb : ∀ j,names (b j)∈used) (hc : ∀ j,names (c j)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let energy := fun x => pesNamedFiniteEnergy names
      (cnfNussleinNamedRun kind (names ∘ a) (names ∘ b) (names ∘ c)
        (names ∘ s) (List.finRange p) initial) x
    let minimum := pesNamedFiniteEnergy names initial original+
      cnfNussleinFamilyViolationCost kind (original ∘ names ∘ a)
        (original ∘ names ∘ b) (original ∘ names ∘ c)
    (∀ x : String → Bool,(∀ name∈used,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧ energy x=minimum := by
  intro energy minimum
  have he (x : String → Bool) (hx : ∀ name∈used,x name=original name) :
      energy x=pesNamedFiniteEnergy names initial original+
        cnfNussleinFamilyEnergy kind (original ∘ names ∘ a) (original ∘ names ∘ b)
          (original ∘ names ∘ c) (x ∘ names ∘ s) := by
    dsimp only [energy]
    rw [current_cnf_nusslein_complete_run_energy,
      current_pes_named_initial_energy_frame names initial used x original hs hx]
    congr 1
    have hA : x ∘ names ∘ a=original ∘ names ∘ a := by funext j;exact hx _ (ha j)
    have hB : x ∘ names ∘ b=original ∘ names ∘ b := by funext j;exact hx _ (hb j)
    have hC : x ∘ names ∘ c=original ∘ names ∘ c := by funext j;exact hx _ (hc j)
    rw [hA,hB,hC]
  constructor
  · intro x hx
    rw [he x hx]
    have hl := current_cnf_nusslein_family_unit_lower kind (original ∘ names ∘ a)
      (original ∘ names ∘ b) (original ∘ names ∘ c) (x ∘ names ∘ s)
    dsimp only [minimum]
    omega
  · let bits := fun j => cnfNussleinCanonicalBit (kind j)
      (original (names (a j))) (original (names (b j))) (original (names (c j)))
    let x := pesFreshNamedExtend used candidates original bits
    have hx : ∀ name∈used,x name=original name :=
      current_pes_fresh_named_extend_used used candidates original bits
    refine ⟨x,hx,?_⟩
    rw [he x hx]
    have hbits : x ∘ names ∘ s=bits := by
      funext j
      change x (names (s j))=bits j
      rw [halloc j]
      exact current_pes_fresh_named_extend_aux used candidates original bits j
    rw [hbits]
    exact congrArg (fun v => pesNamedFiniteEnergy names initial original+v)
      (current_cnf_nusslein_family_unit_witness kind _ _ _)

end CryptoQUBO
