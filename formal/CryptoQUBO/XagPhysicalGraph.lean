module
public import CryptoQUBO.XagAffineCoefficients
public import CryptoQUBO.XagAffineParity
public import CryptoQUBO.XagTrace
public import CryptoQUBO.XagFactoredProgram
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure XagFlattenedGate (n : Nat) where
  left : List (Fin n)
  right : List (Fin n)
  output : Fin n

def xagMapFlattenedGate {n m : Nat} (index : Fin n → Fin m)
    (g : XagFlattenedGate n) : XagFlattenedGate m :=
  ⟨g.left.map index,g.right.map index,index g.output⟩

def XagFlattenedGateHolds {n : Nat} (g : XagFlattenedGate n)
    (z : Assignment n) : Prop :=
  z g.output=(xagSupportParity g.left z && xagSupportParity g.right z)

theorem xag_flattened_gate_reindex {n m : Nat} (index : Fin n → Fin m)
    (g : XagFlattenedGate n) (z : Assignment m) :
    XagFlattenedGateHolds (xagMapFlattenedGate index g) z ↔
      XagFlattenedGateHolds g (fun i => z (index i)) := by
  unfold XagFlattenedGateHolds xagMapFlattenedGate
  rw [xag_support_reindex,xag_support_reindex]

def xagFlattenedGates {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → List (XagFlattenedGate (n+k))
  | _,.empty => []
  | _,.append prior g =>
    (xagFlattenedGates prior).map (xagMapFlattenedGate Fin.castSucc) ++
      [⟨g.leftSupport.map Fin.castSucc,g.rightSupport.map Fin.castSucc,Fin.last _⟩]

theorem xag_flattened_gates_count {n k : Nat} (c : XagSupportCircuit n k) :
    (xagFlattenedGates c).length=k := by
  induction c with
  | empty => rfl
  | @append k prior g ih => simp [xagFlattenedGates,ih]

theorem xag_flattened_gates_relation {n k : Nat} (c : XagSupportCircuit n k)
    (z : Assignment (n+k)) :
    XagCircuitRelation c z ↔
      ∀ g ∈ xagFlattenedGates c, XagFlattenedGateHolds g z := by
  induction c with
  | empty => simp [XagCircuitRelation,xagFlattenedGates]
  | @append k prior g ih =>
    rw [XagCircuitRelation,xagFlattenedGates,List.forall_mem_append]
    simp only [List.forall_mem_map,xag_flattened_gate_reindex,
      List.forall_mem_cons]
    have hlast :
        XagFlattenedGateHolds
          ⟨g.leftSupport.map Fin.castSucc,g.rightSupport.map Fin.castSucc,Fin.last _⟩ z ↔
        z (Fin.last _)=xagSupportGateValue g (circuitPrefixAssignment z) := by
      unfold XagFlattenedGateHolds xagSupportGateValue
      rw [xag_support_reindex,xag_support_reindex]
      rfl
    rw [hlast]
    simp
    intro _
    exact ih (circuitPrefixAssignment z)

def xagDecodePhysicalAssignment {n m : Nat} (index : Fin n → Option (Fin m))
    (z : Assignment m) : Assignment n :=
  fun i => match index i with
    | none => true
    | some j => z j

def xagDecodedSupportAffine {n m : Nat} (index : Fin n → Option (Fin m)) :
    List (Fin n) → Affine m
  | [] => []
  | i::rest =>
    (match index i with | none => .constant 1 | some j => .linear 1 j)::
      xagDecodedSupportAffine index rest

theorem xag_decoded_support_affine_eval {n m : Nat} (index : Fin n → Option (Fin m))
    (support : List (Fin n)) (z : Assignment m) :
    affineEval (xagDecodedSupportAffine index support) z=
      (xagSupportPopulation support (xagDecodePhysicalAssignment index z) : Int) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    change linearTermEval z (match index i with | none => .constant 1 | some j => .linear 1 j)+
      affineEval (xagDecodedSupportAffine index support) z=
      (natBit (xagDecodePhysicalAssignment index z i)+
        xagSupportPopulation support (xagDecodePhysicalAssignment index z) : Nat)
    rw [ih,Int.natCast_add]
    cases h : index i with
    | none => simp [xagDecodePhysicalAssignment,h,linearTermEval,natBit]
    | some j => simp only [xagDecodePhysicalAssignment,h,linearTermEval,Int.one_mul,natBit_cast]

def xagFactorSupportAffine {n : Nat} (f : XagMaterializedFactor n) : Affine n :=
  [.constant (bit f.constant)] ++ xagSupportAffine f.support

theorem xag_factor_support_affine_eval {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) :
    affineEval (xagFactorSupportAffine f) z=
      bit f.constant+(xagSupportPopulation f.support z : Int) := by
  rw [xagFactorSupportAffine,affineEval_append,xag_support_affine_eval]
  simp only [affineEval_cons,affineEval_nil,linearTermEval,Int.add_zero]

theorem xag_decoded_factor_parity {n m : Nat} (index : Fin n → Option (Fin m))
    (support : List (Fin n)) (f : XagMaterializedFactor m)
    (hc : xagAffineConstant (xagDecodedSupportAffine index support)=
      xagAffineConstant (xagFactorSupportAffine f))
    (hl : ∀ j, xagAffineLinear (xagDecodedSupportAffine index support) j=
      xagAffineLinear (xagFactorSupportAffine f) j) (z : Assignment m) :
    xagSupportParity support (xagDecodePhysicalAssignment index z)=xagFactorParity f z := by
  have he := xag_affine_coefficient_extensional
    (xagDecodedSupportAffine index support) (xagFactorSupportAffine f) hc hl z
  rw [xag_decoded_support_affine_eval,xag_factor_support_affine_eval] at he
  have hp := xag_support_population_parity f.support z
  have hg := xag_support_population_parity support (xagDecodePhysicalAssignment index z)
  cases hf : f.constant <;>
    cases hs : xagSupportParity f.support z <;>
    cases ht : xagSupportParity support (xagDecodePhysicalAssignment index z) <;>
    simp [bit,natBit,hf,hs,ht,xagFactorParity] at he hp hg ⊢
  all_goals omega

def XagPhysicalGateMatches {n m : Nat} (index : Fin n → Option (Fin m))
    (g : XagFlattenedGate n) (native : XagFactoredGate m) : Prop :=
  index g.output=some native.output ∧
  (xagAffineConstant (xagDecodedSupportAffine index g.left)=
      xagAffineConstant (xagFactorSupportAffine native.left) ∧
    (∀ j, xagAffineLinear (xagDecodedSupportAffine index g.left) j=
      xagAffineLinear (xagFactorSupportAffine native.left) j)) ∧
  (xagAffineConstant (xagDecodedSupportAffine index g.right)=
      xagAffineConstant (xagFactorSupportAffine native.right) ∧
    (∀ j, xagAffineLinear (xagDecodedSupportAffine index g.right) j=
      xagAffineLinear (xagFactorSupportAffine native.right) j))

theorem xag_physical_gate_match_holds {n m : Nat} (index : Fin n → Option (Fin m))
    (g : XagFlattenedGate n) (native : XagFactoredGate m) (z : Assignment m)
    (hmatch : XagPhysicalGateMatches index g native)
    (hgate : z native.output=(xagFactorParity native.left z && xagFactorParity native.right z)) :
    XagFlattenedGateHolds g (xagDecodePhysicalAssignment index z) := by
  have hl := xag_decoded_factor_parity index g.left native.left hmatch.2.1.1 hmatch.2.1.2 z
  have hr := xag_decoded_factor_parity index g.right native.right hmatch.2.2.1 hmatch.2.2.2 z
  unfold XagFlattenedGateHolds
  rw [hl,hr]
  simpa only [xagDecodePhysicalAssignment,hmatch.1] using hgate

theorem xag_decoded_support_affine_parity {n m : Nat}
    (index : Fin n → Option (Fin m)) (support : List (Fin n)) (z : Assignment m) :
    xagAffineParity (xagDecodedSupportAffine index support) z=
      xagSupportParity support (xagDecodePhysicalAssignment index z) := by
  rw [xagAffineParity,xag_decoded_support_affine_eval]
  exact xag_support_integer_parity _ _


end CryptoQUBO
