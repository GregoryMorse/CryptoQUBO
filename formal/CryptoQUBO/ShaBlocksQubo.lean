module
public import CryptoQUBO.ShaCompressQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Reuse general existential-primary composition for one complete chaining state. -/
def shaBlocksHideState {P : Nat} (k : Nat) (cs : List (CompiledConstraint (P+k))) : CompiledConstraint P where
  auxiliaryCount := k+constraintFamilyAuxiliaryCount cs
  qubo := existentialPrimaryQubo P k _ (constraintFamilyQubo cs)
  relation := fun x => ∃ r : Assignment k,∀ c ∈ cs,c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P k _ _ _ (constraint_family_encodes cs)

def sha1BlocksConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P :=
  match blocks with
  | [] => sha1RunEndConstraint initial out
  | block::tail =>
    let lift := inputIndex P (32*5)
    let fresh := fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)
    shaBlocksHideState (32*5) [
      sha1CompressConstraint b6 (fun j i => lift (initial j i)) (fun j i => lift (block j i)) fresh,
      sha1BlocksConstraint b6 (tail.map (fun msg j i => lift (msg j i))) fresh (fun j i => lift (out j i))]
termination_by blocks.length
 decreasing_by simp_wf

namespace ShaBlockRelationProof

private theorem composeStateWitness {Wire State : Type} (decode : Wire → State)
    (first out : State) (finish : State → State)
    (left right : Wire → Prop) (available : ∃ w, decode w = first)
    (leftSpec : ∀ w, left w ↔ decode w = first)
    (rightSpec : ∀ w, right w ↔ out = finish (decode w)) :
    (∃ w, left w ∧ right w) ↔ out = finish first := by
  constructor
  · rintro ⟨w, hl, hr⟩
    exact ((rightSpec w).mp hr).trans (congrArg finish ((leftSpec w).mp hl))
  · intro h
    obtain ⟨w, hw⟩ := available
    exact ⟨w, (leftSpec w).mpr hw,
      (rightSpec w).mpr (h.trans (congrArg finish hw.symm))⟩

private theorem hidePair {P k : Nat} (head rest : CompiledConstraint (P+k)) (x : Assignment P) :
    (shaBlocksHideState k [head, rest]).relation x ↔
      ∃ r : Assignment k, head.relation (joinAssignment x r) ∧
        rest.relation (joinAssignment x r) := by
  simp only [shaBlocksHideState, List.forall_mem_cons]
  constructor
  · rintro ⟨r, hh, hr, _⟩
    exact ⟨r, hh, hr⟩
  · rintro ⟨r, hh, hr⟩
    exact ⟨r, hh, hr, List.forall_mem_nil _⟩

private theorem liftMessage {P k : Nat} (x : Assignment P) (r : Assignment k)
    (msg : Fin 16 → Fin 32 → Fin P) :
    md5RunMessage (joinAssignment x r) (fun j i => inputIndex P k (msg j i)) =
      md5RunMessage x msg := by
  funext j
  simp only [md5RunMessage, joinAssignment_input]

private theorem liftMessages {P k : Nat} (x : Assignment P) (r : Assignment k)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) :
    (blocks.map (fun msg j i => inputIndex P k (msg j i))).map
      (md5RunMessage (joinAssignment x r)) = blocks.map (md5RunMessage x) := by
  simp only [List.map_map, Function.comp_def, liftMessage]

private theorem liftedBlockInduction {Block : Nat → Type} (k : Nat)
    (lift : (p : Nat) → Block p → Block (p + k))
    (claim : (p : Nat) → List (Block p) → Prop)
    (nilCase : ∀ p, claim p [])
    (consCase : ∀ p (block : Block p) (tail : List (Block p)),
      claim (p + k) (tail.map (lift p)) → claim p (block :: tail))
    (p : Nat) (blocks : List (Block p)) : claim p blocks := by
  generalize hlen : blocks.length = count
  induction count generalizing p blocks with
  | zero =>
    have he := List.eq_nil_of_length_eq_zero hlen
    subst blocks
    exact nilCase p
  | succ count ih =>
    cases blocks with
    | nil => simp at hlen
    | cons block tail =>
      apply consCase p block tail
      exact ih (p + k) (tail.map (lift p)) (by
        simpa only [List.length_map] using Nat.succ.inj hlen)

end ShaBlockRelationProof

namespace Sha1BlockProof

private abbrev chainingState (target : Assignment 160) : Sha1Registers :=
  sha1WireState target (fun j => quboBlockAuxIndex j)

private theorem chainingStateSurjective (state : Sha1Registers) :
    ∃ target : Assignment 160, chainingState target = state :=
  ⟨quboBlockAuxPack (fun j => hashWordBits 32 (sha1RegisterWords state j)),
    sha1_packed_registers state⟩

private theorem consProjection (b6 : Bool) {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P)
    (x : Assignment P) :
    (sha1BlocksConstraint b6 (block :: tail) initial out).relation x =
      (shaBlocksHideState (32*5) [
        sha1CompressConstraint b6 (fun j i => inputIndex P (32*5) (initial j i))
          (fun j i => inputIndex P (32*5) (block j i))
          (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)),
        sha1BlocksConstraint b6 (tail.map (fun msg j i => inputIndex P (32*5) (msg j i)))
          (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i))
          (fun j i => inputIndex P (32*5) (out j i))]).relation x := by
  rw [sha1BlocksConstraint]

private theorem compressView (b6 : Bool) {P : Nat} (x : Assignment P)
    (initial : Fin 5 → Fin 32 → Fin P) (block : Fin 16 → Fin 32 → Fin P)
    (r : Assignment (32*5)) :
    (sha1CompressConstraint b6 (fun j i => inputIndex P (32*5) (initial j i))
      (fun j i => inputIndex P (32*5) (block j i))
      (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i))).relation (joinAssignment x r) ↔
      chainingState r = sha1FipsCompress (sha1WireState x initial) (md5RunMessage x block) := by
  have hLift := sha1_wire_state_lift initial x r
  have hFresh : sha1WireState (joinAssignment x r)
      (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) = chainingState r := by
    simp only [sha1WireState, joinAssignment_aux, chainingState]
  simp only [sha1CompressConstraint, hFresh, hLift, ShaBlockRelationProof.liftMessage]

private theorem tailView {P : Nat} (x : Assignment P) (out : Fin 5 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P)) (r : Assignment (32*5)) :
    (sha1WireState (joinAssignment x r) (fun j i => inputIndex P (32*5) (out j i)) =
      ((tail.map (fun msg j i => inputIndex P (32*5) (msg j i))).map
        (md5RunMessage (joinAssignment x r))).foldl sha1FipsCompress
          (sha1WireState (joinAssignment x r) (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)))) ↔
      sha1WireState x out = (tail.map (md5RunMessage x)).foldl sha1FipsCompress (chainingState r) := by
  have hFresh : sha1WireState (joinAssignment x r)
      (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) = chainingState r := by
    simp only [sha1WireState, joinAssignment_aux, chainingState]
  simp only [sha1_wire_state_lift, ShaBlockRelationProof.liftMessages, hFresh]

private def chainClaim (b6 : Bool) (p : Nat) (blocks : List (Fin 16 → Fin 32 → Fin p)) : Prop :=
  ∀ (initial out : Fin 5 → Fin 32 → Fin p) (x : Assignment p),
    (sha1BlocksConstraint b6 blocks initial out).relation x ↔
      sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial)

private theorem chainNil (b6 : Bool) (p : Nat) : chainClaim b6 p [] := by
  intro initial out x
  rw [sha1BlocksConstraint]
  exact sha1_run_end_relation initial out x

private theorem chainCons (b6 : Bool) {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P))
    (ih : chainClaim b6 (P+(32*5)) (tail.map (fun msg j i => inputIndex P (32*5) (msg j i)))) :
    chainClaim b6 P (block :: tail) := by
  intro initial out x
  let liftInput := fun j i => inputIndex P (32*5) (initial j i)
  let liftBlock := fun j i => inputIndex P (32*5) (block j i)
  let liftOut := fun j i => inputIndex P (32*5) (out j i)
  let fresh := fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)
  let head := sha1CompressConstraint b6 liftInput liftBlock fresh
  let rest := sha1BlocksConstraint b6 (tail.map (fun msg j i => inputIndex P (32*5) (msg j i))) fresh liftOut
  let first := sha1FipsCompress (sha1WireState x initial) (md5RunMessage x block)
  let finish := (tail.map (md5RunMessage x)).foldl sha1FipsCompress
  have hleft (r : Assignment (32*5)) : head.relation (joinAssignment x r) ↔ chainingState r = first :=
    compressView b6 x initial block r
  have hright (r : Assignment (32*5)) : rest.relation (joinAssignment x r) ↔
      sha1WireState x out = finish (chainingState r) :=
    (ih fresh liftOut (joinAssignment x r)).trans (tailView x out tail r)
  have hproject : (sha1BlocksConstraint b6 (block :: tail) initial out).relation x ↔
      (shaBlocksHideState (32*5) [head, rest]).relation x :=
    Iff.of_eq (consProjection b6 block tail initial out x)
  change (sha1BlocksConstraint b6 (block :: tail) initial out).relation x ↔
    sha1WireState x out = ((block :: tail).map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial)
  rw [List.map_cons, List.foldl_cons]
  exact hproject.trans ((ShaBlockRelationProof.hidePair head rest x).trans
    (ShaBlockRelationProof.composeStateWitness chainingState first (sha1WireState x out) finish
      (fun r => head.relation (joinAssignment x r)) (fun r => rest.relation (joinAssignment x r))
      (chainingStateSurjective first) hleft hright))

private theorem exactRelation (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P) (x : Assignment P) :
    (sha1BlocksConstraint b6 blocks initial out).relation x ↔
      sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial) :=
  ShaBlockRelationProof.liftedBlockInduction (32*5) (fun p msg j i => inputIndex p (32*5) (msg j i))
    (chainClaim b6) (chainNil b6) (fun _ => chainCons b6) P blocks initial out x

end Sha1BlockProof

theorem sha1_blocks_constraint_relation (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P) (x : Assignment P) :
    (sha1BlocksConstraint b6 blocks initial out).relation x ↔
      sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial) :=
  Sha1BlockProof.exactRelation b6 blocks initial out x

theorem sha1_blocks_qubo_encodes (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1BlocksConstraint b6 blocks initial out).auxiliaryCount) =>
        (sha1BlocksConstraint b6 blocks initial out).qubo.eval (joinAssignment x s))
      (fun x => sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial)) := by
  have he := (sha1BlocksConstraint b6 blocks initial out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (sha1_blocks_constraint_relation b6 blocks initial out x)⟩

def sha1BlockChainConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1BlocksConstraint b6 blocks initial out).auxiliaryCount
  qubo := (sha1BlocksConstraint b6 blocks initial out).qubo
  relation := fun x => sha1WireState x out = (blocks.map (md5RunMessage x)).foldl sha1FipsCompress (sha1WireState x initial)
  certificate := sha1_blocks_qubo_encodes b6 blocks initial out

def sha1InitialBits : Assignment (32*5) :=
  quboBlockAuxPack (fun j : Fin 5 => hashWordBits 32 (sha1RegisterWords sha1FipsInitial j))

def sha1InitialChain {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint (P+(32*5)) :=
  sha1BlockChainConstraint b6 (blocks.map (fun msg j i => inputIndex P (32*5) (msg j i)))
    (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) (fun j i => inputIndex P (32*5) (out j i))

def sha1InitialBlocksQubo {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : Quadratic (P+(sha1InitialChain b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P (32*5) _ sha1InitialBits (sha1InitialChain b6 blocks out).qubo

theorem sha1_initial_blocks_qubo_encodes {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 5 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha1InitialChain b6 blocks out).auxiliaryCount) =>
      (sha1InitialBlocksQubo b6 blocks out).eval (joinAssignment x s))
      (fun x => sha1WireState x out = sha1FipsBlocks (blocks.map (md5RunMessage x))) := by
  have he := restrict_primary_encodes P (32*5) _ sha1InitialBits _ _ (sha1InitialChain b6 blocks out).certificate
  refine ⟨he.nonnegative,?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x sha1InitialBits) (fun j i => inputIndex P (32*5) (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    simp only [md5RunMessage,joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P (32*5) (msg j i))).map
      (md5RunMessage (joinAssignment x sha1InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map,Function.comp_def,hmsg]
  have hiv : sha1WireState (joinAssignment x sha1InitialBits)
      (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i)) = sha1FipsInitial := by
    simpa only [sha1WireState,joinAssignment_aux,sha1InitialBits] using (sha1_packed_registers sha1FipsInitial)
  exact (he.zero_iff x).trans (by
    change (sha1InitialChain b6 blocks out).relation (joinAssignment x sha1InitialBits) ↔ _
    change sha1WireState (joinAssignment x sha1InitialBits) (fun j i => inputIndex P (32*5) (out j i)) =
      ((blocks.map (fun msg j i => inputIndex P (32*5) (msg j i))).map (md5RunMessage (joinAssignment x sha1InitialBits))).foldl
        sha1FipsCompress (sha1WireState (joinAssignment x sha1InitialBits) (fun j i => auxIndex P (32*5) (quboBlockAuxIndex j i))) ↔ _
    rw [sha1_wire_state_lift,hm,hiv]
    rfl)

def sha1InitialBlocksConstraint {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1InitialChain b6 blocks out).auxiliaryCount
  qubo := sha1InitialBlocksQubo b6 blocks out
  relation := fun x => sha1WireState x out = sha1FipsBlocks (blocks.map (md5RunMessage x))
  certificate := sha1_initial_blocks_qubo_encodes b6 blocks out

def sha256BlocksConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P :=
  match blocks with
  | [] => sha256RunEndConstraint initial out
  | block::tail =>
    let lift := inputIndex P (32*8)
    let fresh := fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)
    shaBlocksHideState (32*8) [
      sha256CompressConstraint b6 (fun j i => lift (initial j i)) (fun j i => lift (block j i)) fresh,
      sha256BlocksConstraint b6 (tail.map (fun msg j i => lift (msg j i))) fresh (fun j i => lift (out j i))]
termination_by blocks.length
 decreasing_by simp_wf

namespace Sha256BlockProof

private abbrev chainingState (target : Assignment 256) : Sha256Registers :=
  sha256WireState target (fun j => quboBlockAuxIndex j)

private theorem chainingStateSurjective (state : Sha256Registers) :
    ∃ target : Assignment 256, chainingState target = state :=
  ⟨quboBlockAuxPack (fun j => hashWordBits 32 (sha256RegisterWords state j)),
    sha256_packed_registers state⟩

private theorem consProjection (b6 : Bool) {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P)
    (x : Assignment P) :
    (sha256BlocksConstraint b6 (block :: tail) initial out).relation x =
      (shaBlocksHideState (32*8) [
        sha256CompressConstraint b6 (fun j i => inputIndex P (32*8) (initial j i))
          (fun j i => inputIndex P (32*8) (block j i))
          (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)),
        sha256BlocksConstraint b6 (tail.map (fun msg j i => inputIndex P (32*8) (msg j i)))
          (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i))
          (fun j i => inputIndex P (32*8) (out j i))]).relation x := by
  rw [sha256BlocksConstraint]

private theorem compressView (b6 : Bool) {P : Nat} (x : Assignment P)
    (initial : Fin 8 → Fin 32 → Fin P) (block : Fin 16 → Fin 32 → Fin P)
    (r : Assignment (32*8)) :
    (sha256CompressConstraint b6 (fun j i => inputIndex P (32*8) (initial j i))
      (fun j i => inputIndex P (32*8) (block j i))
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i))).relation (joinAssignment x r) ↔
      chainingState r = sha256FipsCompress (sha256WireState x initial) (md5RunMessage x block) := by
  have hLift := sha256_wire_state_lift initial x r
  have hFresh : sha256WireState (joinAssignment x r)
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) = chainingState r := by
    simp only [sha256WireState, joinAssignment_aux, chainingState]
  simp only [sha256CompressConstraint, hFresh, hLift, ShaBlockRelationProof.liftMessage]

private theorem tailView {P : Nat} (x : Assignment P) (out : Fin 8 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P)) (r : Assignment (32*8)) :
    (sha256WireState (joinAssignment x r) (fun j i => inputIndex P (32*8) (out j i)) =
      ((tail.map (fun msg j i => inputIndex P (32*8) (msg j i))).map
        (md5RunMessage (joinAssignment x r))).foldl sha256FipsCompress
          (sha256WireState (joinAssignment x r) (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)))) ↔
      sha256WireState x out = (tail.map (md5RunMessage x)).foldl sha256FipsCompress (chainingState r) := by
  have hFresh : sha256WireState (joinAssignment x r)
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) = chainingState r := by
    simp only [sha256WireState, joinAssignment_aux, chainingState]
  simp only [sha256_wire_state_lift, ShaBlockRelationProof.liftMessages, hFresh]

private def chainClaim (b6 : Bool) (p : Nat) (blocks : List (Fin 16 → Fin 32 → Fin p)) : Prop :=
  ∀ (initial out : Fin 8 → Fin 32 → Fin p) (x : Assignment p),
    (sha256BlocksConstraint b6 blocks initial out).relation x ↔
      sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial)

private theorem chainNil (b6 : Bool) (p : Nat) : chainClaim b6 p [] := by
  intro initial out x
  rw [sha256BlocksConstraint]
  exact sha256_run_end_relation initial out x

private theorem chainCons (b6 : Bool) {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P))
    (ih : chainClaim b6 (P+(32*8)) (tail.map (fun msg j i => inputIndex P (32*8) (msg j i)))) :
    chainClaim b6 P (block :: tail) := by
  intro initial out x
  let liftInput := fun j i => inputIndex P (32*8) (initial j i)
  let liftBlock := fun j i => inputIndex P (32*8) (block j i)
  let liftOut := fun j i => inputIndex P (32*8) (out j i)
  let fresh := fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)
  let head := sha256CompressConstraint b6 liftInput liftBlock fresh
  let rest := sha256BlocksConstraint b6 (tail.map (fun msg j i => inputIndex P (32*8) (msg j i))) fresh liftOut
  let first := sha256FipsCompress (sha256WireState x initial) (md5RunMessage x block)
  let finish := (tail.map (md5RunMessage x)).foldl sha256FipsCompress
  have hleft (r : Assignment (32*8)) : head.relation (joinAssignment x r) ↔ chainingState r = first :=
    compressView b6 x initial block r
  have hright (r : Assignment (32*8)) : rest.relation (joinAssignment x r) ↔
      sha256WireState x out = finish (chainingState r) :=
    (ih fresh liftOut (joinAssignment x r)).trans (tailView x out tail r)
  have hproject : (sha256BlocksConstraint b6 (block :: tail) initial out).relation x ↔
      (shaBlocksHideState (32*8) [head, rest]).relation x :=
    Iff.of_eq (consProjection b6 block tail initial out x)
  change (sha256BlocksConstraint b6 (block :: tail) initial out).relation x ↔
    sha256WireState x out = ((block :: tail).map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial)
  rw [List.map_cons, List.foldl_cons]
  exact hproject.trans ((ShaBlockRelationProof.hidePair head rest x).trans
    (ShaBlockRelationProof.composeStateWitness chainingState first (sha256WireState x out) finish
      (fun r => head.relation (joinAssignment x r)) (fun r => rest.relation (joinAssignment x r))
      (chainingStateSurjective first) hleft hright))

private theorem exactRelation (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P) (x : Assignment P) :
    (sha256BlocksConstraint b6 blocks initial out).relation x ↔
      sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial) :=
  ShaBlockRelationProof.liftedBlockInduction (32*8) (fun p msg j i => inputIndex p (32*8) (msg j i))
    (chainClaim b6) (chainNil b6) (fun _ => chainCons b6) P blocks initial out x

end Sha256BlockProof

theorem sha256_blocks_constraint_relation (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P) (x : Assignment P) :
    (sha256BlocksConstraint b6 blocks initial out).relation x ↔
      sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial) :=
  Sha256BlockProof.exactRelation b6 blocks initial out x

theorem sha256_blocks_qubo_encodes (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256BlocksConstraint b6 blocks initial out).auxiliaryCount) =>
        (sha256BlocksConstraint b6 blocks initial out).qubo.eval (joinAssignment x s))
      (fun x => sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial)) := by
  have he := (sha256BlocksConstraint b6 blocks initial out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (sha256_blocks_constraint_relation b6 blocks initial out x)⟩

def sha256BlockChainConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (initial out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256BlocksConstraint b6 blocks initial out).auxiliaryCount
  qubo := (sha256BlocksConstraint b6 blocks initial out).qubo
  relation := fun x => sha256WireState x out = (blocks.map (md5RunMessage x)).foldl sha256FipsCompress (sha256WireState x initial)
  certificate := sha256_blocks_qubo_encodes b6 blocks initial out

def sha256InitialBits : Assignment (32*8) :=
  quboBlockAuxPack (fun j : Fin 8 => hashWordBits 32 (sha256RegisterWords sha256FipsInitial j))

def sha256InitialChain {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint (P+(32*8)) :=
  sha256BlockChainConstraint b6 (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i)))
    (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) (fun j i => inputIndex P (32*8) (out j i))

def sha256InitialBlocksQubo {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : Quadratic (P+(sha256InitialChain b6 blocks out).auxiliaryCount) :=
  restrictPrimaryQubo P (32*8) _ sha256InitialBits (sha256InitialChain b6 blocks out).qubo

theorem sha256_initial_blocks_qubo_encodes {P : Nat} (b6 : Bool)
    (blocks : List (Fin 16 → Fin 32 → Fin P)) (out : Fin 8 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment (sha256InitialChain b6 blocks out).auxiliaryCount) =>
      (sha256InitialBlocksQubo b6 blocks out).eval (joinAssignment x s))
      (fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))) := by
  have he := restrict_primary_encodes P (32*8) _ sha256InitialBits _ _ (sha256InitialChain b6 blocks out).certificate
  refine ⟨he.nonnegative,?_⟩
  intro x
  have hmsg : ∀ msg : Fin 16 → Fin 32 → Fin P,
      md5RunMessage (joinAssignment x sha256InitialBits) (fun j i => inputIndex P (32*8) (msg j i)) = md5RunMessage x msg := by
    intro msg
    funext j
    simp only [md5RunMessage,joinAssignment_input]
  have hm : (blocks.map (fun msg j i => inputIndex P (32*8) (msg j i))).map
      (md5RunMessage (joinAssignment x sha256InitialBits)) = blocks.map (md5RunMessage x) := by
    simp only [List.map_map,Function.comp_def,hmsg]
  have hiv : sha256WireState (joinAssignment x sha256InitialBits)
      (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i)) = sha256FipsInitial := by
    simpa only [sha256WireState,joinAssignment_aux,sha256InitialBits] using (sha256_packed_registers sha256FipsInitial)
  exact (he.zero_iff x).trans (by
    change (sha256InitialChain b6 blocks out).relation (joinAssignment x sha256InitialBits) ↔ _
    change sha256WireState (joinAssignment x sha256InitialBits) (fun j i => inputIndex P (32*8) (out j i)) =
      ((blocks.map (fun msg j i => inputIndex P (32*8) (msg j i))).map (md5RunMessage (joinAssignment x sha256InitialBits))).foldl
        sha256FipsCompress (sha256WireState (joinAssignment x sha256InitialBits) (fun j i => auxIndex P (32*8) (quboBlockAuxIndex j i))) ↔ _
    rw [sha256_wire_state_lift,hm,hiv]
    rfl)

def sha256InitialBlocksConstraint {P : Nat} (b6 : Bool) (blocks : List (Fin 16 → Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256InitialChain b6 blocks out).auxiliaryCount
  qubo := sha256InitialBlocksQubo b6 blocks out
  relation := fun x => sha256WireState x out = sha256FipsBlocks (blocks.map (md5RunMessage x))
  certificate := sha256_initial_blocks_qubo_encodes b6 blocks out

end CryptoQUBO
