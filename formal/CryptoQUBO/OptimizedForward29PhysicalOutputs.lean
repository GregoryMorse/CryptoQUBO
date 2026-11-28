module
public import CryptoQUBO.XagPhysicalOutputRows
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 100000
set_option maxHeartbeats 80000000
namespace CryptoQUBO

-- Literal observed output rows with a finite affine coefficient certificate.
def optimizedForward29PhysicalOutputRow0 : XagPhysicalOutputRow 217 :=
  ⟨[⟨25,by decide⟩, ⟨26,by decide⟩, ⟨31,by decide⟩, ⟨32,by decide⟩, ⟨33,by decide⟩, ⟨37,by decide⟩, ⟨2,by decide⟩, ⟨7,by decide⟩, ⟨8,by decide⟩, ⟨9,by decide⟩, ⟨10,by decide⟩, ⟨13,by decide⟩], false, ⟨25,by decide⟩, fun i => match i.val with
    | 0 => ⟨45,by decide⟩
    | 1 => ⟨46,by decide⟩
    | 2 => ⟨47,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine0 : Affine 217 :=
  [.linear (-1) ⟨25,by decide⟩, .linear (1) ⟨26,by decide⟩, .linear (1) ⟨31,by decide⟩, .linear (1) ⟨32,by decide⟩, .linear (1) ⟨33,by decide⟩, .linear (1) ⟨37,by decide⟩, .linear (-2) ⟨45,by decide⟩, .linear (-4) ⟨46,by decide⟩, .linear (-8) ⟨47,by decide⟩, .linear (1) ⟨2,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (1) ⟨8,by decide⟩, .linear (1) ⟨9,by decide⟩, .linear (1) ⟨10,by decide⟩, .linear (1) ⟨13,by decide⟩]

def optimizedForward29PhysicalOutputRow1 : XagPhysicalOutputRow 217 :=
  ⟨[⟨22,by decide⟩, ⟨25,by decide⟩, ⟨33,by decide⟩, ⟨36,by decide⟩, ⟨4,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩, ⟨8,by decide⟩, ⟨10,by decide⟩, ⟨11,by decide⟩, ⟨12,by decide⟩, ⟨15,by decide⟩], false, ⟨22,by decide⟩, fun i => match i.val with
    | 0 => ⟨48,by decide⟩
    | 1 => ⟨49,by decide⟩
    | 2 => ⟨50,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine1 : Affine 217 :=
  [.linear (-1) ⟨22,by decide⟩, .linear (1) ⟨25,by decide⟩, .linear (1) ⟨33,by decide⟩, .linear (1) ⟨36,by decide⟩, .linear (-2) ⟨48,by decide⟩, .linear (-4) ⟨49,by decide⟩, .linear (-8) ⟨50,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (1) ⟨8,by decide⟩, .linear (1) ⟨10,by decide⟩, .linear (1) ⟨11,by decide⟩, .linear (1) ⟨12,by decide⟩, .linear (1) ⟨15,by decide⟩]

def optimizedForward29PhysicalOutputRow2 : XagPhysicalOutputRow 217 :=
  ⟨[⟨29,by decide⟩, ⟨31,by decide⟩, ⟨34,by decide⟩, ⟨35,by decide⟩, ⟨36,by decide⟩, ⟨37,by decide⟩, ⟨38,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨1,by decide⟩, ⟨2,by decide⟩, ⟨9,by decide⟩, ⟨11,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨51,by decide⟩
    | 1 => ⟨52,by decide⟩
    | 2 => ⟨53,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine2 : Affine 217 :=
  [.constant (1), .linear (-1) ⟨29,by decide⟩, .linear (-1) ⟨31,by decide⟩, .linear (-1) ⟨34,by decide⟩, .linear (-1) ⟨35,by decide⟩, .linear (-1) ⟨36,by decide⟩, .linear (-1) ⟨37,by decide⟩, .linear (-1) ⟨38,by decide⟩, .linear (-1) ⟨39,by decide⟩, .linear (-1) ⟨40,by decide⟩, .linear (2) ⟨51,by decide⟩, .linear (4) ⟨52,by decide⟩, .linear (8) ⟨53,by decide⟩, .linear (-1) ⟨1,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨9,by decide⟩, .linear (-1) ⟨11,by decide⟩]

def optimizedForward29PhysicalOutputRow3 : XagPhysicalOutputRow 217 :=
  ⟨[⟨23,by decide⟩, ⟨24,by decide⟩, ⟨25,by decide⟩, ⟨26,by decide⟩, ⟨34,by decide⟩, ⟨35,by decide⟩, ⟨36,by decide⟩, ⟨37,by decide⟩, ⟨0,by decide⟩, ⟨3,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨8,by decide⟩, ⟨12,by decide⟩], false, ⟨23,by decide⟩, fun i => match i.val with
    | 0 => ⟨54,by decide⟩
    | 1 => ⟨55,by decide⟩
    | 2 => ⟨56,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine3 : Affine 217 :=
  [.linear (-1) ⟨23,by decide⟩, .linear (1) ⟨24,by decide⟩, .linear (1) ⟨25,by decide⟩, .linear (1) ⟨26,by decide⟩, .linear (1) ⟨34,by decide⟩, .linear (1) ⟨35,by decide⟩, .linear (1) ⟨36,by decide⟩, .linear (1) ⟨37,by decide⟩, .linear (-2) ⟨54,by decide⟩, .linear (-4) ⟨55,by decide⟩, .linear (-8) ⟨56,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨8,by decide⟩, .linear (1) ⟨12,by decide⟩]

def optimizedForward29PhysicalOutputRow4 : XagPhysicalOutputRow 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨24,by decide⟩, ⟨26,by decide⟩, ⟨28,by decide⟩, ⟨29,by decide⟩, ⟨30,by decide⟩, ⟨31,by decide⟩, ⟨32,by decide⟩, ⟨0,by decide⟩, ⟨2,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨8,by decide⟩, ⟨9,by decide⟩], true, ⟨0,by decide⟩, fun i => match i.val with
    | 0 => ⟨57,by decide⟩
    | 1 => ⟨58,by decide⟩
    | 2 => ⟨59,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine4 : Affine 217 :=
  [.constant (1), .linear (-1) ⟨16,by decide⟩, .linear (-1) ⟨17,by decide⟩, .linear (-1) ⟨24,by decide⟩, .linear (-1) ⟨26,by decide⟩, .linear (-1) ⟨28,by decide⟩, .linear (-1) ⟨29,by decide⟩, .linear (-1) ⟨30,by decide⟩, .linear (-1) ⟨31,by decide⟩, .linear (-1) ⟨32,by decide⟩, .linear (2) ⟨57,by decide⟩, .linear (4) ⟨58,by decide⟩, .linear (8) ⟨59,by decide⟩, .linear (-1) ⟨0,by decide⟩, .linear (-1) ⟨2,by decide⟩, .linear (-1) ⟨3,by decide⟩, .linear (-1) ⟨5,by decide⟩, .linear (-1) ⟨8,by decide⟩, .linear (-1) ⟨9,by decide⟩]

def optimizedForward29PhysicalOutputRow5 : XagPhysicalOutputRow 217 :=
  ⟨[⟨19,by decide⟩, ⟨20,by decide⟩, ⟨23,by decide⟩, ⟨24,by decide⟩, ⟨34,by decide⟩, ⟨35,by decide⟩, ⟨39,by decide⟩, ⟨40,by decide⟩, ⟨41,by decide⟩, ⟨43,by decide⟩, ⟨0,by decide⟩, ⟨3,by decide⟩, ⟨5,by decide⟩, ⟨7,by decide⟩, ⟨13,by decide⟩], false, ⟨19,by decide⟩, fun i => match i.val with
    | 0 => ⟨60,by decide⟩
    | 1 => ⟨61,by decide⟩
    | 2 => ⟨62,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine5 : Affine 217 :=
  [.linear (-1) ⟨19,by decide⟩, .linear (1) ⟨20,by decide⟩, .linear (1) ⟨23,by decide⟩, .linear (1) ⟨24,by decide⟩, .linear (1) ⟨34,by decide⟩, .linear (1) ⟨35,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨40,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (-2) ⟨60,by decide⟩, .linear (-4) ⟨61,by decide⟩, .linear (-8) ⟨62,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨3,by decide⟩, .linear (1) ⟨5,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (1) ⟨13,by decide⟩]

def optimizedForward29PhysicalOutputRow6 : XagPhysicalOutputRow 217 :=
  ⟨[⟨16,by decide⟩, ⟨18,by decide⟩, ⟨27,by decide⟩, ⟨28,by decide⟩, ⟨30,by decide⟩, ⟨34,by decide⟩, ⟨37,by decide⟩, ⟨39,by decide⟩, ⟨41,by decide⟩, ⟨0,by decide⟩, ⟨4,by decide⟩, ⟨6,by decide⟩, ⟨9,by decide⟩, ⟨12,by decide⟩, ⟨15,by decide⟩], false, ⟨16,by decide⟩, fun i => match i.val with
    | 0 => ⟨63,by decide⟩
    | 1 => ⟨64,by decide⟩
    | 2 => ⟨65,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine6 : Affine 217 :=
  [.linear (-1) ⟨16,by decide⟩, .linear (1) ⟨18,by decide⟩, .linear (1) ⟨27,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨30,by decide⟩, .linear (1) ⟨34,by decide⟩, .linear (1) ⟨37,by decide⟩, .linear (1) ⟨39,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (-2) ⟨63,by decide⟩, .linear (-4) ⟨64,by decide⟩, .linear (-8) ⟨65,by decide⟩, .linear (1) ⟨0,by decide⟩, .linear (1) ⟨4,by decide⟩, .linear (1) ⟨6,by decide⟩, .linear (1) ⟨9,by decide⟩, .linear (1) ⟨12,by decide⟩, .linear (1) ⟨15,by decide⟩]

def optimizedForward29PhysicalOutputRow7 : XagPhysicalOutputRow 217 :=
  ⟨[⟨16,by decide⟩, ⟨17,by decide⟩, ⟨24,by decide⟩, ⟨26,by decide⟩, ⟨28,by decide⟩, ⟨35,by decide⟩, ⟨37,by decide⟩, ⟨41,by decide⟩, ⟨42,by decide⟩, ⟨43,by decide⟩, ⟨7,by decide⟩, ⟨8,by decide⟩, ⟨12,by decide⟩, ⟨14,by decide⟩, ⟨15,by decide⟩], false, ⟨16,by decide⟩, fun i => match i.val with
    | 0 => ⟨66,by decide⟩
    | 1 => ⟨67,by decide⟩
    | 2 => ⟨68,by decide⟩
    | _ => ⟨0,by decide⟩⟩
def optimizedForward29PhysicalSourceOutputAffine7 : Affine 217 :=
  [.linear (-1) ⟨16,by decide⟩, .linear (1) ⟨17,by decide⟩, .linear (1) ⟨24,by decide⟩, .linear (1) ⟨26,by decide⟩, .linear (1) ⟨28,by decide⟩, .linear (1) ⟨35,by decide⟩, .linear (1) ⟨37,by decide⟩, .linear (1) ⟨41,by decide⟩, .linear (1) ⟨42,by decide⟩, .linear (1) ⟨43,by decide⟩, .linear (-2) ⟨66,by decide⟩, .linear (-4) ⟨67,by decide⟩, .linear (-8) ⟨68,by decide⟩, .linear (1) ⟨7,by decide⟩, .linear (1) ⟨8,by decide⟩, .linear (1) ⟨12,by decide⟩, .linear (1) ⟨14,by decide⟩, .linear (1) ⟨15,by decide⟩]

def optimizedForward29PhysicalOutputRowAt (i : Fin 8) : XagPhysicalOutputRow 217 :=
  match i.val with
  | 0 => optimizedForward29PhysicalOutputRow0
  | 1 => optimizedForward29PhysicalOutputRow1
  | 2 => optimizedForward29PhysicalOutputRow2
  | 3 => optimizedForward29PhysicalOutputRow3
  | 4 => optimizedForward29PhysicalOutputRow4
  | 5 => optimizedForward29PhysicalOutputRow5
  | 6 => optimizedForward29PhysicalOutputRow6
  | 7 => optimizedForward29PhysicalOutputRow7
  | _ => optimizedForward29PhysicalOutputRow0

def optimizedForward29PhysicalSourceOutputAffineAt (i : Fin 8) : Affine 217 :=
  match i.val with
  | 0 => optimizedForward29PhysicalSourceOutputAffine0
  | 1 => optimizedForward29PhysicalSourceOutputAffine1
  | 2 => optimizedForward29PhysicalSourceOutputAffine2
  | 3 => optimizedForward29PhysicalSourceOutputAffine3
  | 4 => optimizedForward29PhysicalSourceOutputAffine4
  | 5 => optimizedForward29PhysicalSourceOutputAffine5
  | 6 => optimizedForward29PhysicalSourceOutputAffine6
  | 7 => optimizedForward29PhysicalSourceOutputAffine7
  | _ => optimizedForward29PhysicalSourceOutputAffine0

def optimizedForward29PhysicalOutputCoefficientCertificate (i : Fin 8) : Prop :=
  xagAffineConstant (optimizedForward29PhysicalSourceOutputAffineAt i)=xagAffineConstant (xagPhysicalOutputAffine (optimizedForward29PhysicalOutputRowAt i)) ∧
  (∀ j : Fin 217, xagAffineLinear (optimizedForward29PhysicalSourceOutputAffineAt i) j=xagAffineLinear (xagPhysicalOutputAffine (optimizedForward29PhysicalOutputRowAt i)) j)
instance (i : Fin 8) : Decidable (optimizedForward29PhysicalOutputCoefficientCertificate i) :=
  inferInstanceAs (Decidable (_ ∧ _))

theorem optimized_forward29_physical_output_coefficients : ∀ i : Fin 8, optimizedForward29PhysicalOutputCoefficientCertificate i := by
  decide

theorem optimized_forward29_physical_source_output_affine_eval (i : Fin 8) (z : Assignment 217) :
    affineEval (optimizedForward29PhysicalSourceOutputAffineAt i) z=xagPhysicalOutputResidual (optimizedForward29PhysicalOutputRowAt i) z := by
  have h := optimized_forward29_physical_output_coefficients i
  rw [← xag_physical_output_affine_eval]
  exact xag_affine_coefficient_extensional _ _ h.1 h.2 z

theorem optimized_forward29_physical_source_output_zero_sound (i : Fin 8) (z : Assignment 217)
    (hz : affineEval (optimizedForward29PhysicalSourceOutputAffineAt i) z=0) :
    xagSupportParity (optimizedForward29PhysicalOutputRowAt i).support z=(optimizedForward29PhysicalOutputRowAt i).constant := by
  rw [optimized_forward29_physical_source_output_affine_eval] at hz
  exact xag_physical_output_residual_sound _ _ hz

end CryptoQUBO
