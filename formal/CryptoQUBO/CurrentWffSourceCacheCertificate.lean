module
public import CryptoQUBO.CurrentWffSourceHeldRefinement
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Cache evidence uses the actual final registered key and selected output0.
def CurrentWffSourceCacheOutput {N : Nat} {Payload : Type}
    (final : CurrentWffSourceState N Payload)
    (input : CurrentWffScalarLogicalEventInput Payload) (wire : String) : Prop :=
  ∃ outputs, final.2.2.2.2.1.1.2.1 (currentWffScalarLogicalRegisteredEvent input).1 = some outputs ∧
    outputs[0]? = some wire

-- Compositional source bridge: same shared-heap jobs as ObjectRun, with EVERY
-- actual operand/output justified by its final source cache key. This relation
-- is not yet claimed to follow from an arbitrary operational or ObjectRun trace.
inductive CurrentWffSourceCacheRun {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (final : CurrentWffSourceState N Payload) :
    CurrentWffObjectJob N → (Fin N → Option String) → List String → (Fin N → Option String) → Prop where
  | cached : ∀ (node : Fin N) (heap : Fin N → Option String) (wire : String)
      (_hit : heap node = some wire),
      CurrentWffSourceCacheRun original payloads final (.node node) heap [wire] heap
  | variable : ∀ (node : Fin N) (heap : Fin N → Option String) (wire : String)
      (_shape : original node = .variable wire),
      CurrentWffSourceCacheRun original payloads final (.node node) heap [wire] heap
  | constant : ∀ (node : Fin N) (heap : Fin N → Option String) (value : Bool) (wire : String)
      (_shape : original node = .constant value)
      (_selected : CurrentWffSourceCacheOutput final (.inl (.constant value)) wire),
      CurrentWffSourceCacheRun original payloads final (.node node) heap [wire] heap
  | negative : ∀ (node child : Fin N) (before middle : Fin N → Option String) (input wire : String)
      (_shape : original node = .negative child)
      (_child : CurrentWffSourceCacheRun original payloads final (.node child) before [input] middle)
      (_selected : CurrentWffSourceCacheOutput final (.inl (.negative input)) wire),
      CurrentWffSourceCacheRun original payloads final (.node node) before [wire]
        (Function.update middle node (some wire))
  | binary : ∀ (node left right : Fin N) (code : Fin 16)
      (before middle after : Fin N → Option String) (a b wire : String)
      (_shape : original node = .binary code left right)
      (_left : CurrentWffSourceCacheRun original payloads final (.node left) before [a] middle)
      (_right : CurrentWffSourceCacheRun original payloads final (.node right) middle [b] after)
      (_selected : CurrentWffSourceCacheOutput final (.inl (.binary code a b)) wire),
      CurrentWffSourceCacheRun original payloads final (.node node) before [wire]
        (Function.update after node (some wire))
  | marker : ∀ (node : Fin N) (code payload : Nat) (kind : CurrentWffLogicalKind)
      (children : List (Fin N)) (before after : Fin N → Option String) (inputs : List String) (wire : String)
      (_shape : original node = .marker code 0 payload children)
      (_tag : currentWffSourceLogicalKind code = some kind)
      (_children : CurrentWffSourceCacheRun original payloads final (.children children) before inputs after)
      (_selected : CurrentWffSourceCacheOutput final (.inr (kind,payloads payload,inputs)) wire),
      CurrentWffSourceCacheRun original payloads final (.node node) before [wire]
        (Function.update after node (some wire))
  | nil : ∀ (heap : Fin N → Option String),
      CurrentWffSourceCacheRun original payloads final (.children []) heap [] heap
  | cons : ∀ (node : Fin N) (nodes : List (Fin N)) (before middle after : Fin N → Option String)
      (wire : String) (wires : List String)
      (_head : CurrentWffSourceCacheRun original payloads final (.node node) before [wire] middle)
      (_tail : CurrentWffSourceCacheRun original payloads final (.children nodes) middle wires after),
      CurrentWffSourceCacheRun original payloads final (.children (node::nodes)) before (wire::wires) after


-- Exact old lookup preservation is the existing operational cache frame. This
-- transports the complete source certificate to ONE later cache, not new names.
theorem current_wff_source_cache_run_mono {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (before final : CurrentWffSourceState N Payload)
    (frame : ∀ key outputs, before.2.2.2.2.1.1.2.1 key = some outputs →
      final.2.2.2.2.1.1.2.1 key = some outputs)
    (job : CurrentWffObjectJob N) (initial result : Fin N → Option String) (wires : List String)
    (run : CurrentWffSourceCacheRun original payloads before job initial wires result) :
    CurrentWffSourceCacheRun original payloads final job initial wires result := by
  have selected : ∀ input wire, CurrentWffSourceCacheOutput before input wire → CurrentWffSourceCacheOutput final input wire := by
    intro input wire found
    obtain ⟨outputs,cached,indexed⟩ := found
    exact ⟨outputs,frame _ _ cached,indexed⟩
  induction run with
  | cached node heap wire hit => exact .cached node heap wire hit
  | «variable» node heap wire shape => exact .variable node heap wire shape
  | constant node heap value wire shape output => exact .constant node heap value wire shape (selected _ _ output)
  | negative node child initial middle input wire shape childRun output ih =>
    exact .negative node child initial middle input wire shape ih (selected _ _ output)
  | binary node left right code initial middle result a b wire shape leftRun rightRun output ihl ihr =>
    exact .binary node left right code initial middle result a b wire shape ihl ihr (selected _ _ output)
  | marker node code payload kind children initial result inputs wire shape tag childRun output ih =>
    exact .marker node code payload kind children initial result inputs wire shape tag ih (selected _ _ output)
  | nil heap => exact .nil heap
  | cons node nodes initial middle result wire wires headRun tailRun ihh iht =>
    exact .cons node nodes initial middle result wire wires ihh iht

end CryptoQUBO
