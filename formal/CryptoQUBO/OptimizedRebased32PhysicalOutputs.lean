module
public import CryptoQUBO.XagPhysicalOutputRows
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal observed output rows with a finite affine coefficient certificate.
def optimizedRebased32PhysicalOutputRow0 : XagPhysicalOutputRow 134 :=
  ⟨[⟨22,by decide⟩, ⟨23,by decide⟩, ⟨25,by decide⟩, ⟨26,by decide⟩, ⟨8,by decide⟩, ⟨9,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨48,by decide⟩
    | 1 => ⟨49,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine0 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨22,by decide⟩, .linear (-1) ⟨23,by decide⟩, .linear (-1) ⟨25,by decide⟩, .linear (-1) ⟨26,by decide⟩, .linear (2) ⟨48,by decide⟩, .linear (4) ⟨49,by decide⟩, .linear (-1) ⟨8,by decide⟩, .linear (-1) ⟨9,by decide⟩]

def optimizedRebased32PhysicalOutputRow1 : XagPhysicalOutputRow 134 :=
  ⟨[⟨22,by decide⟩, ⟨23,by decide⟩, ⟨29,by decide⟩, ⟨30,by decide⟩, ⟨8,by decide⟩, ⟨11,by decide⟩], false, ⟨22,by decide⟩, fun i => match i.val with
    | 0 => ⟨50,by decide⟩
    | 1 => ⟨51,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine1 : Affine 134 :=
  [.linear (-1) ⟨22,by decide⟩, .linear (1) ⟨23,by decide⟩, .linear (1) ⟨29,by decide⟩, .linear (1) ⟨30,by decide⟩, .linear (-2) ⟨50,by decide⟩, .linear (-4) ⟨51,by decide⟩, .linear (1) ⟨8,by decide⟩, .linear (1) ⟨11,by decide⟩]

def optimizedRebased32PhysicalOutputRow2 : XagPhysicalOutputRow 134 :=
  ⟨[⟨22,by decide⟩, ⟨24,by decide⟩, ⟨25,by decide⟩, ⟨27,by decide⟩, ⟨11,by decide⟩, ⟨12,by decide⟩], false, ⟨22,by decide⟩, fun i => match i.val with
    | 0 => ⟨52,by decide⟩
    | 1 => ⟨53,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine2 : Affine 134 :=
  [.linear (-1) ⟨22,by decide⟩, .linear (1) ⟨24,by decide⟩, .linear (1) ⟨25,by decide⟩, .linear (1) ⟨27,by decide⟩, .linear (-2) ⟨52,by decide⟩, .linear (-4) ⟨53,by decide⟩, .linear (1) ⟨11,by decide⟩, .linear (1) ⟨12,by decide⟩]

def optimizedRebased32PhysicalOutputRow3 : XagPhysicalOutputRow 134 :=
  ⟨[⟨32,by decide⟩, ⟨33,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨8,by decide⟩, ⟨9,by decide⟩, ⟨11,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨54,by decide⟩
    | 1 => ⟨55,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine3 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨32,by decide⟩, .linear (-1) ⟨33,by decide⟩, .linear (-1) ⟨38,by decide⟩, .linear (-1) ⟨40,by decide⟩, .linear (2) ⟨54,by decide⟩, .linear (4) ⟨55,by decide⟩, .linear (-1) ⟨8,by decide⟩, .linear (-1) ⟨9,by decide⟩, .linear (-1) ⟨11,by decide⟩]

def optimizedRebased32PhysicalOutputRow4 : XagPhysicalOutputRow 134 :=
  ⟨[⟨32,by decide⟩, ⟨34,by decide⟩, ⟨38,by decide⟩, ⟨41,by decide⟩, ⟨8,by decide⟩, ⟨10,by decide⟩, ⟨13,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨56,by decide⟩
    | 1 => ⟨57,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine4 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨32,by decide⟩, .linear (-1) ⟨34,by decide⟩, .linear (-1) ⟨38,by decide⟩, .linear (-1) ⟨41,by decide⟩, .linear (2) ⟨56,by decide⟩, .linear (4) ⟨57,by decide⟩, .linear (-1) ⟨8,by decide⟩, .linear (-1) ⟨10,by decide⟩, .linear (-1) ⟨13,by decide⟩]

def optimizedRebased32PhysicalOutputRow5 : XagPhysicalOutputRow 134 :=
  ⟨[⟨35,by decide⟩, ⟨36,by decide⟩, ⟨38,by decide⟩, ⟨40,by decide⟩, ⟨11,by decide⟩, ⟨12,by decide⟩, ⟨15,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨58,by decide⟩
    | 1 => ⟨59,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine5 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨35,by decide⟩, .linear (-1) ⟨36,by decide⟩, .linear (-1) ⟨38,by decide⟩, .linear (-1) ⟨40,by decide⟩, .linear (2) ⟨58,by decide⟩, .linear (4) ⟨59,by decide⟩, .linear (-1) ⟨11,by decide⟩, .linear (-1) ⟨12,by decide⟩, .linear (-1) ⟨15,by decide⟩]

def optimizedRebased32PhysicalOutputRow6 : XagPhysicalOutputRow 134 :=
  ⟨[⟨36,by decide⟩, ⟨37,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨9,by decide⟩, ⟨10,by decide⟩, ⟨12,by decide⟩, ⟨14,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨60,by decide⟩
    | 1 => ⟨61,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine6 : Affine 134 :=
  [.constant (1), .linear (-1) ⟨36,by decide⟩, .linear (-1) ⟨37,by decide⟩, .linear (-1) ⟨40,by decide⟩, .linear (-1) ⟨41,by decide⟩, .linear (2) ⟨60,by decide⟩, .linear (4) ⟨61,by decide⟩, .linear (-1) ⟨9,by decide⟩, .linear (-1) ⟨10,by decide⟩, .linear (-1) ⟨12,by decide⟩, .linear (-1) ⟨14,by decide⟩]

def optimizedRebased32PhysicalOutputRow7 : XagPhysicalOutputRow 134 :=
  ⟨[⟨22,by decide⟩, ⟨24,by decide⟩, ⟨25,by decide⟩, ⟨26,by decide⟩, ⟨30,by decide⟩, ⟨31,by decide⟩, ⟨14,by decide⟩, ⟨15,by decide⟩], false, ⟨22,by decide⟩, fun i => match i.val with
    | 0 => ⟨62,by decide⟩
    | 1 => ⟨63,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedRebased32PhysicalSourceOutputAffine7 : Affine 134 :=
  [.linear (-1) ⟨22,by decide⟩, .linear (1) ⟨24,by decide⟩, .linear (1) ⟨25,by decide⟩, .linear (1) ⟨26,by decide⟩, .linear (1) ⟨30,by decide⟩, .linear (1) ⟨31,by decide⟩, .linear (-2) ⟨62,by decide⟩, .linear (-4) ⟨63,by decide⟩, .linear (1) ⟨14,by decide⟩, .linear (1) ⟨15,by decide⟩]

def optimizedRebased32PhysicalOutputRowAt (i : Fin 8) : XagPhysicalOutputRow 134 :=
  match i.val with
  | 0 => optimizedRebased32PhysicalOutputRow0
  | 1 => optimizedRebased32PhysicalOutputRow1
  | 2 => optimizedRebased32PhysicalOutputRow2
  | 3 => optimizedRebased32PhysicalOutputRow3
  | 4 => optimizedRebased32PhysicalOutputRow4
  | 5 => optimizedRebased32PhysicalOutputRow5
  | 6 => optimizedRebased32PhysicalOutputRow6
  | 7 => optimizedRebased32PhysicalOutputRow7
  | _ => optimizedRebased32PhysicalOutputRow0

def optimizedRebased32PhysicalSourceOutputAffineAt (i : Fin 8) : Affine 134 :=
  match i.val with
  | 0 => optimizedRebased32PhysicalSourceOutputAffine0
  | 1 => optimizedRebased32PhysicalSourceOutputAffine1
  | 2 => optimizedRebased32PhysicalSourceOutputAffine2
  | 3 => optimizedRebased32PhysicalSourceOutputAffine3
  | 4 => optimizedRebased32PhysicalSourceOutputAffine4
  | 5 => optimizedRebased32PhysicalSourceOutputAffine5
  | 6 => optimizedRebased32PhysicalSourceOutputAffine6
  | 7 => optimizedRebased32PhysicalSourceOutputAffine7
  | _ => optimizedRebased32PhysicalSourceOutputAffine0

def optimizedRebased32PhysicalOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedRebased32PhysicalSourceOutputAffineAt i)=xagAffineConstant (xagPhysicalOutputAffine (optimizedRebased32PhysicalOutputRowAt i)) ∧
  (∀ j : Fin 134, xagAffineLinear (optimizedRebased32PhysicalSourceOutputAffineAt i) j=xagAffineLinear (xagPhysicalOutputAffine (optimizedRebased32PhysicalOutputRowAt i)) j)
instance (i : Fin 8) : Decidable (optimizedRebased32PhysicalOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_rebased32_physical_output_coefficients : ∀ i : Fin 8, optimizedRebased32PhysicalOutputCoefficientCertificate i := by
  decide

theorem optimized_rebased32_physical_source_output_affine_eval (i : Fin 8) (z : Assignment 134) :
    affineEval (optimizedRebased32PhysicalSourceOutputAffineAt i) z=xagPhysicalOutputResidual (optimizedRebased32PhysicalOutputRowAt i) z := by
  have h := optimized_rebased32_physical_output_coefficients i
  rw [← xag_physical_output_affine_eval]
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

theorem optimized_rebased32_physical_source_output_zero_sound (i : Fin 8) (z : Assignment 134)
    (hz : affineEval (optimizedRebased32PhysicalSourceOutputAffineAt i) z=0) :
    xagSupportParity (optimizedRebased32PhysicalOutputRowAt i).support z=(optimizedRebased32PhysicalOutputRowAt i).constant := by
  rw [optimized_rebased32_physical_source_output_affine_eval] at hz
  exact xag_physical_output_residual_sound _ _ hz

end CryptoQUBO
