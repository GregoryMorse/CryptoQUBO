module
public import CryptoQUBO.AesNist34InverseXag
public import CryptoQUBO.OptimizedInverse34Layout
public import CryptoQUBO.XagPhysicalGraph
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

def optimizedInverse34GraphPhysicalIndex (i : Fin 43) : Option (Fin 141) :=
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
  | 13 => some ⟨44,by decide⟩
  | 14 => some ⟨45,by decide⟩
  | 15 => some ⟨46,by decide⟩
  | 16 => some ⟨47,by decide⟩
  | 17 => some ⟨48,by decide⟩
  | 18 => some ⟨49,by decide⟩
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
  | 41 => some ⟨42,by decide⟩
  | 42 => some ⟨43,by decide⟩
  | _ => none

def optimizedInverse34GraphGateAt (i : Fin 34) : XagFlattenedGate 43 :=
  (xagFlattenedGates aesNist34InverseSupportCircuit).get ⟨i.val,by
    rw [xag_flattened_gates_count]
    exact i.isLt⟩

def optimizedInverse34NativeGateAt (i : Fin 34) : XagFactoredGate 141 :=
  optimizedInverse34LayoutGates.get ⟨i.val,by change i.val<34; exact i.isLt⟩

def optimizedInverse34GraphMatchCertificate (i : Fin 34) : Prop :=
  XagPhysicalGateMatches optimizedInverse34GraphPhysicalIndex
    (optimizedInverse34GraphGateAt i) (optimizedInverse34NativeGateAt i)

instance (i : Fin 34) : Decidable (optimizedInverse34GraphMatchCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ (_ ∧ _) ∧ (_ ∧ _)))

theorem optimized_inverse34_graph_factor_coefficients :
    ∀ i : Fin 34, optimizedInverse34GraphMatchCertificate i := by
  decide +kernel

theorem optimized_inverse34_native_gates_graph_relation (z : Assignment 141)
    (hgate : ∀ g ∈ optimizedInverse34LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) :
    XagCircuitRelation aesNist34InverseSupportCircuit
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z) := by
  apply (xag_flattened_gates_relation _ _).mpr
  intro g hg
  obtain ⟨i,hi⟩ := List.mem_iff_get.mp hg
  let j : Fin 34 := ⟨i.val,by
    have hlength := xag_flattened_gates_count aesNist34InverseSupportCircuit
    have hb := i.isLt
    omega⟩
  have hj : optimizedInverse34GraphGateAt j=g := by
    exact hi
  rw [← hj]
  apply xag_physical_gate_match_holds _ _ _
    z (optimized_inverse34_graph_factor_coefficients j)
  apply hgate
  exact List.get_mem _ _

end CryptoQUBO
