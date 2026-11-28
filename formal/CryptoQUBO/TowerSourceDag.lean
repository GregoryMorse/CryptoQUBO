module
public import CryptoQUBO.TowerSourceBlocks
public import CryptoQUBO.XagLinearRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerSourceBlockIsXor {n : Nat} : TowerSourceBlock n → Bool
  | .xor _ => true
  | _ => false

def towerSourceBlockAffine {n : Nat} : TowerSourceBlock n → Affine n
  | .xor row => row
  | _ => []

theorem tower_source_xor_primitive_parity {n : Nat} (b : TowerSourceBlock n)
    (z : Assignment n) (hx : towerSourceBlockIsXor b=true)
    (hg : TowerSourceBlockGraph z b) :
    xagAffineParity (towerSourceBlockAffine b) z=false := by
  cases b with
  | gf4 w => contradiction
  | gf16 w => contradiction
  | xor row => exact hg

structure TowerSourceXorObservation (n m : Nat) where
  sourceBlock : Fin m
  output : Fin n
  inputs : List (Fin n)
  constant : Bool

def towerSourceXorIdeal {n m : Nat} (o : TowerSourceXorObservation n m) : Affine n :=
  [.constant (if o.constant then 1 else 0)] ++ xagSupportAffine (o.output::o.inputs)

def TowerSourceXorCertificate {n m : Nat}
    (blocks : List (TowerSourceBlock n)) (hl : blocks.length=m)
    (o : TowerSourceXorObservation n m) : Prop :=
  let b := blocks.get ⟨o.sourceBlock.val,by rw [hl]; exact o.sourceBlock.isLt⟩
  towerSourceBlockIsXor b=true ∧
  xagAffineConstant (towerSourceBlockAffine b)%2=xagAffineConstant (towerSourceXorIdeal o)%2 ∧
  ∀ i, xagAffineLinear (towerSourceBlockAffine b) i%2=
    xagAffineLinear (towerSourceXorIdeal o) i%2

instance {n m : Nat} (blocks : List (TowerSourceBlock n)) (hl : blocks.length=m)
    (o : TowerSourceXorObservation n m) : Decidable (TowerSourceXorCertificate blocks hl o) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))

theorem tower_source_xor_ideal_parity {n m : Nat}
    (o : TowerSourceXorObservation n m) (z : Assignment n) :
    xagAffineParity (towerSourceXorIdeal o) z=
      Bool.xor o.constant (Bool.xor (z o.output) (xagSupportParity o.inputs z)) := by
  rw [towerSourceXorIdeal,xag_affine_parity_append,xag_support_affine_parity]
  change Bool.xor (xagAffineParity [.constant (if o.constant then 1 else 0)] z)
      (Bool.xor (z o.output) (xagSupportParity o.inputs z))=_
  cases hc : o.constant <;> rfl

theorem tower_xor_parity_equation (a b c : Bool)
    (h : Bool.xor c (Bool.xor a b)=false) : a=Bool.xor c b := by
  cases a <;> cases b <;> cases c <;> simp_all

theorem tower_source_xor_equation {n m : Nat}
    (blocks : List (TowerSourceBlock n)) (hl : blocks.length=m)
    (o : TowerSourceXorObservation n m) (hc : TowerSourceXorCertificate blocks hl o)
    (z : Assignment n) (hg : ∀ b ∈ blocks, TowerSourceBlockGraph z b) :
    z o.output=Bool.xor o.constant (xagSupportParity o.inputs z) := by
  let i : Fin blocks.length := ⟨o.sourceBlock.val,by rw [hl]; exact o.sourceBlock.isLt⟩
  let b := blocks.get i
  have hb := tower_source_xor_primitive_parity b z hc.1 (hg b (List.get_mem blocks i))
  have hp := xag_affine_parity_coefficients (towerSourceBlockAffine b)
    (towerSourceXorIdeal o) hc.2.1 hc.2.2 z
  rw [hp,tower_source_xor_ideal_parity] at hb
  exact tower_xor_parity_equation _ _ _ hb
end CryptoQUBO
