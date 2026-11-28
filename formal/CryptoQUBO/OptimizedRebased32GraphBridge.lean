module
public import CryptoQUBO.AesNist32RebasedXag
public import CryptoQUBO.OptimizedRebased32Layout
public import CryptoQUBO.XagPhysicalGraph
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedRebased32GraphPhysicalIndex (i : Fin 41) : Option (Fin 134) :=
  match i.val with
  | 0 => some ⟨0,by decide⟩
  | 1 => some ⟨1,by decide⟩
  | 2 => some ⟨2,by decide⟩
  | 3 => some ⟨3,by decide⟩
  | 4 => some ⟨4,by decide⟩
  | 5 => some ⟨5,by decide⟩
  | 6 => some ⟨6,by decide⟩
  | 7 => some ⟨7,by decide⟩
  | 8 => none
  | 9 => some ⟨16,by decide⟩
  | 10 => some ⟨17,by decide⟩
  | 11 => some ⟨28,by decide⟩
  | 12 => some ⟨39,by decide⟩
  | 13 => some ⟨42,by decide⟩
  | 14 => some ⟨43,by decide⟩
  | 15 => some ⟨44,by decide⟩
  | 16 => some ⟨45,by decide⟩
  | 17 => some ⟨46,by decide⟩
  | 18 => some ⟨47,by decide⟩
  | 19 => some ⟨18,by decide⟩
  | 20 => some ⟨19,by decide⟩
  | 21 => some ⟨20,by decide⟩
  | 22 => some ⟨21,by decide⟩
  | 23 => some ⟨22,by decide⟩
  | 24 => some ⟨23,by decide⟩
  | 25 => some ⟨24,by decide⟩
  | 26 => some ⟨25,by decide⟩
  | 27 => some ⟨26,by decide⟩
  | 28 => some ⟨27,by decide⟩
  | 29 => some ⟨29,by decide⟩
  | 30 => some ⟨30,by decide⟩
  | 31 => some ⟨31,by decide⟩
  | 32 => some ⟨32,by decide⟩
  | 33 => some ⟨33,by decide⟩
  | 34 => some ⟨34,by decide⟩
  | 35 => some ⟨35,by decide⟩
  | 36 => some ⟨36,by decide⟩
  | 37 => some ⟨37,by decide⟩
  | 38 => some ⟨38,by decide⟩
  | 39 => some ⟨40,by decide⟩
  | 40 => some ⟨41,by decide⟩
  | _ => none

def optimizedRebased32GraphGateAt (i : Fin 32) : XagFlattenedGate 41 :=
  (xagFlattenedGates aesNist32RebasedSupportCircuit).get ⟨i.val,by
    rw [xag_flattened_gates_count]
    exact i.isLt⟩

def optimizedRebased32NativeGateAt (i : Fin 32) : XagFactoredGate 134 :=
  optimizedRebased32LayoutGates.get ⟨i.val,by change i.val<32; exact i.isLt⟩

def optimizedRebased32GraphMatchCertificate (i : Fin 32) : Prop :=
  XagPhysicalGateMatches optimizedRebased32GraphPhysicalIndex
    (optimizedRebased32GraphGateAt i) (optimizedRebased32NativeGateAt i)

instance (i : Fin 32) : Decidable (optimizedRebased32GraphMatchCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ (_ ∧ _) ∧ (_ ∧ _)))

theorem optimized_rebased32_graph_factor_coefficients :
    ∀ i : Fin 32, optimizedRebased32GraphMatchCertificate i := by
  decide +kernel

theorem optimized_rebased32_native_gates_graph_relation (z : Assignment 134)
    (hgate : ∀ g ∈ optimizedRebased32LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) :
    XagCircuitRelation aesNist32RebasedSupportCircuit
      (xagDecodePhysicalAssignment optimizedRebased32GraphPhysicalIndex z) := by
  apply (xag_flattened_gates_relation _ _).mpr
  intro g hg
  obtain ⟨i,hi⟩ := List.mem_iff_get.mp hg
  let j : Fin 32 := ⟨i.val,by
    have hlength := xag_flattened_gates_count aesNist32RebasedSupportCircuit
    have hb := i.isLt
    omega⟩
  have hj : optimizedRebased32GraphGateAt j=g := by
    exact hi
  rw [← hj]
  apply xag_physical_gate_match_holds _ _ _
    z (optimized_rebased32_graph_factor_coefficients j)
  apply hgate
  exact List.get_mem _ _

end CryptoQUBO
