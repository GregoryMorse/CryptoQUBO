module
public import CryptoQUBO.CurrentCnfCommonAuxSourceCertificates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Verbatim four Nusslein coefficient lists in max_three_sat_qubo.
def cnfNussleinPacket (kind : Fin 4) : Fin 11 → Int :=
  match kind.val with
  | 0 => ![0,0,-1,2,0,0,-2,-2,1,1,1]
  | 1 => ![0,0,1,2,0,0,-2,-2,-1,2,0]
  | 2 => ![2,0,1,-2,0,0,-2,2,-1,0,0]
  | _ => ![-1,-1,-1,1,1,1,1,1,1,-1,1]

def cnfNussleinTruth (kind : Fin 4) (a b c : Bool) : Bool :=
  match kind.val with
  | 0 => a || b || c
  | 1 => a || b || !c
  | 2 => a || !b || !c
  | _ => !a || !b || !c

def cnfNussleinWitness (kind : Fin 4) (a b c : Bool) : Bool :=
  match kind.val with
  | 0 => a || b
  | 1 => a || b
  | 2 => a || !b
  | _ => !a && !b && !c

theorem current_cnf_nusslein_packet_lower (kind : Fin 4) (a b c s : Bool) :
    (if cnfNussleinTruth kind a b c then 0 else 1) ≤
      cnfCommonAuxEnergy (cnfNussleinPacket kind) a b c s := by
  fin_cases kind <;> cases a <;> cases b <;> cases c <;> cases s <;>
    norm_num [cnfNussleinTruth,cnfNussleinPacket,cnfCommonAuxEnergy]

theorem current_cnf_nusslein_packet_witness (kind : Fin 4) (a b c : Bool)
    (ht : cnfNussleinTruth kind a b c=true) :
    cnfCommonAuxEnergy (cnfNussleinPacket kind) a b c (cnfNussleinWitness kind a b c)=0 := by
  fin_cases kind <;> cases a <;> cases b <;> cases c <;>
    simp_all [cnfNussleinTruth,cnfNussleinWitness,cnfNussleinPacket,cnfCommonAuxEnergy]

theorem current_cnf_nusslein_packet_nonnegative (kind : Fin 4) (a b c s : Bool) :
    0 ≤ cnfCommonAuxEnergy (cnfNussleinPacket kind) a b c s := by
  have h := current_cnf_nusslein_packet_lower kind a b c s
  cases ht : cnfNussleinTruth kind a b c <;> simp only [ht,Bool.false_eq_true,↓reduceIte] at h <;> omega

theorem current_cnf_nusslein_packet_zero (kind : Fin 4) (a b c : Bool) :
    (∃ s,cnfCommonAuxEnergy (cnfNussleinPacket kind) a b c s=0) ↔
      cnfNussleinTruth kind a b c=true := by
  constructor
  · rintro ⟨s,hs⟩
    have h := current_cnf_nusslein_packet_lower kind a b c s
    cases ht : cnfNussleinTruth kind a b c <;> simp_all
  · intro ht
    exact ⟨cnfNussleinWitness kind a b c,current_cnf_nusslein_packet_witness kind a b c ht⟩

-- Source sign cases in the existing eight-kind order; no new polarity convention.
def cnfNussleinSignedKind (kind : Fin 8) : Fin 4 :=
  match kind.val with
  | 0 => 0
  | 1 => 1
  | 2 => 1
  | 3 => 1
  | 4 => 2
  | 5 => 2
  | 6 => 2
  | _ => 3

def cnfNussleinSignedArgs (kind : Fin 8) (a b c : Bool) : Bool × Bool × Bool :=
  match kind.val with
  | 2 => (a,c,b)
  | 3 => (c,b,a)
  | 5 => (b,a,c)
  | 6 => (c,b,a)
  | _ => (a,b,c)

def cnfNussleinSignedEnergy (kind : Fin 8) (a b c s : Bool) : Int :=
  let args := cnfNussleinSignedArgs kind a b c
  cnfCommonAuxEnergy (cnfNussleinPacket (cnfNussleinSignedKind kind)) args.1 args.2.1 args.2.2 s

theorem current_cnf_nusslein_signed_truth (kind : Fin 8) (a b c : Bool) :
    let args := cnfNussleinSignedArgs kind a b c
    cnfNussleinTruth (cnfNussleinSignedKind kind) args.1 args.2.1 args.2.2=
      cnfCommonAuxTruth kind a b c := by
  fin_cases kind <;> cases a <;> cases b <;> cases c <;> rfl

theorem current_cnf_nusslein_signed_lower (kind : Fin 8) (a b c s : Bool) :
    (if cnfCommonAuxTruth kind a b c then 0 else 1) ≤ cnfNussleinSignedEnergy kind a b c s := by
  rw [←current_cnf_nusslein_signed_truth kind a b c]
  exact current_cnf_nusslein_packet_lower _ _ _ _ _

theorem current_cnf_nusslein_signed_zero (kind : Fin 8) (a b c : Bool) :
    (∃ s,cnfNussleinSignedEnergy kind a b c s=0) ↔ cnfCommonAuxTruth kind a b c=true := by
  rw [←current_cnf_nusslein_signed_truth kind a b c]
  exact current_cnf_nusslein_packet_zero _ _ _ _

end CryptoQUBO
