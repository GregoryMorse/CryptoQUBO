module
public import CryptoQUBO.CurrentAffineXorCnfCheckedReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Source raw marker split plus SAME checked numeric backend result.
    β keeps every unused raw metadata field explicit and unchanged. -/
inductive CurrentAffineRawCheckedMarker (β : Type) where
  | mk : (outputs inputs : List String) → (m : Nat) → (C : Int) → (coeff : Option Int) →
      (known strong : List Int) → Option (List (Assignment (inputs++outputs).length → Bool)) →
      (Assignment (inputs++outputs).length → Bool) → OlderPackedBackendStatus → Nat →
      Option (List Int) → (List Int × List Int) → β → CurrentAffineRawCheckedMarker β

def currentAffineRawMarkerReply {β : Type} : CurrentAffineRawCheckedMarker β → CurrentCnfRetainedBackendReply
  | .mk outputs inputs m C coeff known strong subs f status solutions candidate result _ =>
      .mk (inputs++outputs).length m (inputs++outputs).get C coeff known strong subs f status solutions candidate result

def currentAffineRawMarkerOutputs {β : Type} : CurrentAffineRawCheckedMarker β → List String
  | .mk outputs _ _ _ _ _ _ _ _ _ _ _ _ _ => outputs

def currentAffineRawMarkerInputs {β : Type} : CurrentAffineRawCheckedMarker β → List String
  | .mk _ inputs _ _ _ _ _ _ _ _ _ _ _ _ => inputs

theorem current_affine_raw_marker_reply_wires {β : Type} (packet : CurrentAffineRawCheckedMarker β) :
    currentCnfRetainedBackendWires (currentAffineRawMarkerReply packet)=
      currentAffineRawMarkerInputs packet++currentAffineRawMarkerOutputs packet := by
  cases packet
  exact List.ofFn_get _

def currentAffineRawMarkerStored {β : Type} (packet : CurrentAffineRawCheckedMarker β)
    (map : MixedSourceMap) : CurrentAffineStoredMap :=
  (currentAffineRawMarkerOutputs packet,currentAffineRawMarkerInputs packet,map)

theorem current_affine_raw_marker_stored_encoded {β : Type}
    (packet : CurrentAffineRawCheckedMarker β) (map : MixedSourceMap)
    (matched : CurrentCnfRetainedBackendMatches (currentAffineRawMarkerReply packet) map) :
    CurrentAffineStoredMapEncoded (currentAffineRawMarkerStored packet map) := by
  exact (current_cnf_retained_backend_matches_semantics (currentAffineRawMarkerReply packet) map matched).1.trans
    (current_affine_raw_marker_reply_wires packet)

/-- Actual source-order attachment, with no reconstructed outputs or provider oracle. -/
def currentAffineRawMarkerAttach {β : Type} (packets : List (CurrentAffineRawCheckedMarker β))
    (maps : List MixedSourceMap) : List CurrentAffineStoredMap :=
  packets.zipWith currentAffineRawMarkerStored maps

/-- BOTH formerly supplied encoding/linkage guards follow from SAME checked payloads. -/
theorem current_affine_raw_marker_attach_exact {β : Type}
    (packets : List (CurrentAffineRawCheckedMarker β)) (maps : List MixedSourceMap)
    (matching : List.Forall₂ CurrentCnfRetainedBackendMatches (packets.map currentAffineRawMarkerReply) maps) :
    currentAffineStoredMaps (currentAffineRawMarkerAttach packets maps)=maps ∧
      (∀ entry∈currentAffineRawMarkerAttach packets maps,CurrentAffineStoredMapEncoded entry) := by
  induction packets generalizing maps with
  | nil =>
    cases maps with
    | nil => exact ⟨rfl,by simp [currentAffineRawMarkerAttach]⟩
    | cons map maps => cases matching
  | cons packet packets ih =>
    cases maps with
    | nil => cases matching
    | cons map maps =>
      have both : CurrentCnfRetainedBackendMatches (currentAffineRawMarkerReply packet) map ∧
          List.Forall₂ CurrentCnfRetainedBackendMatches (packets.map currentAffineRawMarkerReply) maps := by
        simpa only [List.map_cons,List.forall₂_cons] using matching
      obtain ⟨same,encoded⟩ := ih maps both.2
      constructor
      · change map::currentAffineStoredMaps (currentAffineRawMarkerAttach packets maps)=map::maps
        exact congrArg (fun tail => map::tail) same
      · change ∀ entry∈currentAffineRawMarkerStored packet map::currentAffineRawMarkerAttach packets maps,
          CurrentAffineStoredMapEncoded entry
        intro entry member
        rcases List.mem_cons.mp member with rfl | member
        · exact current_affine_raw_marker_stored_encoded packet map both.1
        · exact encoded entry member

end CryptoQUBO
