module
public import CryptoQUBO.CurrentCnfGroupTruth
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source packet order: x,y,z,xy,xz,yz,constant; no replacement coefficients.
def cnfGroupPacketEnergy (coeff : Fin 7 → Int) (a b c : Bool) : Int :=
  coeff 0*bit a+coeff 1*bit b+coeff 2*bit c+
    coeff 3*bit a*bit b+coeff 4*bit a*bit c+coeff 5*bit b*bit c+coeff 6

def cnfGroupPacketFeasible (coeff : Fin 7 → Int) (mask : TernaryMask) : Prop :=
  ∀ a b c,if ternaryTruth mask a b c then cnfGroupPacketEnergy coeff a b c=0
    else 1≤cnfGroupPacketEnergy coeff a b c

def cnfGroupPacketTerms {N : Nat} (coeff : Fin 7 → Int) (a b c : Fin N) : List (QTerm N) :=
  [.linear (coeff 0) a,.linear (coeff 1) b,.linear (coeff 2) c,
    .product (coeff 3) a b,.product (coeff 4) a c,.product (coeff 5) b c,.constant (coeff 6)]

def cnfGroupPacketEvents {α : Type} (coeff : Fin 7 → Int) (a b c : α) :
    List (PesNamedEmissionEvent α) :=
  [.inr (coeff 0,a,a),.inr (coeff 1,b,b),.inr (coeff 2,c,c),
    .inr (coeff 3,a,b),.inr (coeff 4,a,c),.inr (coeff 5,b,c),.inl (coeff 6)]

theorem current_cnf_group_packet_map {α : Type} {N : Nat} (names : Fin N → α)
    (coeff : Fin 7 → Int) (a b c : Fin N) :
    (cnfGroupPacketTerms coeff a b c).map (pesNamedEmissionEvent names)=
      cnfGroupPacketEvents coeff (names a) (names b) (names c) := rfl

theorem current_cnf_group_packet_energy {N : Nat} (coeff : Fin 7 → Int)
    (a b c : Fin N) (x : Assignment N) :
    termsEval (cnfGroupPacketTerms coeff a b c) x=cnfGroupPacketEnergy coeff (x a) (x b) (x c) := by
  simp [cnfGroupPacketTerms,termsEval,termEval,cnfGroupPacketEnergy]
  omega

theorem current_cnf_group_packet_sparse {N : Nat} (names : Fin N ↪o String)
    (coeff : Fin 7 → Int) (a b c : Fin N) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial
      (cnfGroupPacketEvents coeff (names a) (names b) (names c))) x=
      pesNamedFiniteEnergy names initial x+
        cnfGroupPacketEnergy coeff (x (names a)) (x (names b)) (x (names c)) := by
  rw [←current_cnf_group_packet_map,current_pes_named_events_emit,
    current_pes_named_energy_pullback,current_pes_named_emit_transport,
    current_pes_sparse_emit_energy,current_cnf_group_packet_energy]
  rfl

theorem current_cnf_group_feasible_energy (coeff : Fin 7 → Int) (mask : TernaryMask)
    (h : cnfGroupPacketFeasible coeff mask) (a b c : Bool) :
    0≤cnfGroupPacketEnergy coeff a b c ∧
      (cnfGroupPacketEnergy coeff a b c=0 ↔ ternaryTruth mask a b c=true) := by
  have ht := h a b c
  cases hv : ternaryTruth mask a b c <;> simp [hv] at ht ⊢ <;> omega

theorem current_cnf_group_feasible_clauses (coeff : Fin 7 → Int)
    (rows : List (List (Bool × Fin 3))) (h : cnfGroupPacketFeasible coeff (cnfGroupMask rows))
    (names : Fin 3 → String) (x : String → Bool) :
    0≤cnfGroupPacketEnergy coeff (x (names 0)) (x (names 1)) (x (names 2)) ∧
      (cnfGroupPacketEnergy coeff (x (names 0)) (x (names 1)) (x (names 2))=0 ↔
        ∀ C∈rows,CnfSourceClause (C.map (fun p => (p.1,names p.2))) x) := by
  have he := current_cnf_group_feasible_energy coeff (cnfGroupMask rows) h
    (x (names 0)) (x (names 1)) (x (names 2))
  rw [current_cnf_group_mask_truth,current_cnf_group_named_truth] at he
  exact he

theorem current_cnf_group_sparse_clauses {N : Nat} (names : Fin N ↪o String)
    (wires : Fin 3 → Fin N) (coeff : Fin 7 → Int) (rows : List (List (Bool × Fin 3)))
    (h : cnfGroupPacketFeasible coeff (cnfGroupMask rows))
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let final := pesNamedEmissionEventRun initial
      (cnfGroupPacketEvents coeff (names (wires 0)) (names (wires 1)) (names (wires 2)))
    0≤pesNamedFiniteEnergy names final x-pesNamedFiniteEnergy names initial x ∧
      (pesNamedFiniteEnergy names final x=pesNamedFiniteEnergy names initial x ↔
        ∀ C∈rows,CnfSourceClause (C.map (fun p => (p.1,names (wires p.2)))) x) := by
  have hs := current_cnf_group_packet_sparse names coeff (wires 0) (wires 1) (wires 2) initial x
  have hc := current_cnf_group_feasible_clauses coeff rows h (fun i => names (wires i)) x
  dsimp only
  rw [hs]
  constructor
  · omega
  · constructor
    · intro he; exact hc.2.mp (by omega)
    · intro ht; have := hc.2.mpr ht; omega

-- This is an explicit producer contract, not a claim that the source solver passed.
def cnfGroupFeasibleSevenEntries (mask : TernaryMask) (entries : List (Option (List Int))) : Prop :=
  ∀ coeff : Fin 7 → Int,some (List.ofFn coeff)∈entries → cnfGroupPacketFeasible coeff mask

theorem current_cnf_group_selected_feasible (mask : TernaryMask)
    (entries : List (Option (List Int))) (best : Nat) (coeff : Fin 7 → Int)
    (h : cnfGroupFeasibleSevenEntries mask entries)
    (hs : entries[best]?=some (some (List.ofFn coeff))) : cnfGroupPacketFeasible coeff mask := by
  apply h coeff
  exact List.mem_of_getElem? hs

theorem current_cnf_group_selected_packet_length (coeff : Fin 7 → Int) :
    (List.ofFn coeff).length=7 := by simp

end CryptoQUBO
