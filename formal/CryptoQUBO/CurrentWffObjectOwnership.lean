module
public import CryptoQUBO.CurrentWffCompilerStack
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Administrative postorder view of the source generator/compiler handshake.
-- The map records clear(); append(wire). A cached object is a variable leaf;
-- constants and original variables are not cleared. Names are arbitrary data,
-- not supplied truth witnesses. The list job preserves order and shared IDs.
inductive CurrentWffObjectJob (N : Nat) where
  | node : Fin N → CurrentWffObjectJob N
  | children : List (Fin N) → CurrentWffObjectJob N

def currentWffObjectJobRoots {N : Nat} : CurrentWffObjectJob N → List (Fin N)
  | .node node => [node]
  | .children nodes => nodes

-- The closing log records the value visible through each object's identity
-- immediately BEFORE it is cleared. No constructor assumes that value is none.
-- Proving it below is precisely the active-ancestor ownership obligation.
inductive CurrentWffObjectRun {N : Nat} (original : Fin N → CurrentWffHeapShape N) :
    CurrentWffObjectJob N → (Fin N → Option String) →
      List (CurrentWffStackTree N) → (Fin N → Option String) →
      List (Fin N × Option String) → Prop where
  | cached : ∀ (node : Fin N) (state : Fin N → Option String) (wire : String)
      (_hit : state node = some wire),
      CurrentWffObjectRun original (.node node) state [.variable wire] state []
  | variable : ∀ (node : Fin N) (state : Fin N → Option String) (wire : String)
      (_miss : state node = none) (_shape : original node = .variable wire),
      CurrentWffObjectRun original (.node node) state [.variable wire] state []
  | constant : ∀ (node : Fin N) (state : Fin N → Option String) (value : Bool)
      (_miss : state node = none) (_shape : original node = .constant value),
      CurrentWffObjectRun original (.node node) state [.constant value] state []
  | negative : ∀ (node child : Fin N) (before middle : Fin N → Option String)
      (tree : CurrentWffStackTree N) (log : List (Fin N × Option String)) (wire : String)
      (_miss : before node = none) (_shape : original node = .negative child)
      (_childRun : CurrentWffObjectRun original (.node child) before [tree] middle log),
      CurrentWffObjectRun original (.node node) before [.negative node tree]
        (Function.update middle node (some wire)) (log ++ [(node,middle node)])
  | binary : ∀ (node left right : Fin N) (code : Fin 16)
      (before middle after : Fin N → Option String)
      (a b : CurrentWffStackTree N) (la lb : List (Fin N × Option String)) (wire : String)
      (_miss : before node = none) (_shape : original node = .binary code left right)
      (_leftRun : CurrentWffObjectRun original (.node left) before [a] middle la)
      (_rightRun : CurrentWffObjectRun original (.node right) middle [b] after lb),
      CurrentWffObjectRun original (.node node) before [.binary node code a b]
        (Function.update after node (some wire)) (la ++ lb ++ [(node,after node)])
  | marker : ∀ (node : Fin N) (code index payload : Nat) (children : List (Fin N))
      (before after : Fin N → Option String) (trees : List (CurrentWffStackTree N))
      (log : List (Fin N × Option String)) (wire : String)
      (_miss : before node = none) (_shape : original node = .marker code index payload children)
      (_childRun : CurrentWffObjectRun original (.children children) before trees after log),
      CurrentWffObjectRun original (.node node) before [.marker node trees]
        (Function.update after node (some wire)) (log ++ [(node,after node)])
  | nil : ∀ (state : Fin N → Option String),
      CurrentWffObjectRun original (.children []) state [] state []
  | cons : ∀ (node : Fin N) (nodes : List (Fin N))
      (before middle after : Fin N → Option String)
      (tree : CurrentWffStackTree N) (trees : List (CurrentWffStackTree N))
      (headLog tailLog : List (Fin N × Option String))
      (_headRun : CurrentWffObjectRun original (.node node) before [tree] middle headLog)
      (_tailRun : CurrentWffObjectRun original (.children nodes) middle trees after tailLog),
      CurrentWffObjectRun original (.children (node::nodes)) before (tree::trees)
        after (headLog ++ tailLog)

-- Every write belongs to a root or a strict descendant. Consequently even
-- physically shared children cannot clear an ancestor currently being closed.
theorem current_wff_object_run_rank_frame {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log)
    (probe : Fin N)
    (above : ∀ node ∈ currentWffObjectJobRoots job, rank node < rank probe) :
    after probe = before probe := by
  induction run with
  | cached => rfl
  | «variable» => rfl
  | constant => rfl
  | negative node child before middle tree log wire miss shape childRun ih =>
    have hp := above node (by simp [currentWffObjectJobRoots])
    have hc := acyclic node child (by simp [shape,currentWffHeapChildren])
    have ne : probe ≠ node := by intro h; subst probe; omega
    rw [Function.update_of_ne ne]
    apply ih
    intro x hx
    simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
    subst x
    omega
  | binary node left right code before middle after a b la lb wire miss shape leftRun rightRun ihl ihr =>
    have hp := above node (by simp [currentWffObjectJobRoots])
    have hl := acyclic node left (by simp [shape,currentWffHeapChildren])
    have hr := acyclic node right (by simp [shape,currentWffHeapChildren])
    have ne : probe ≠ node := by intro h; subst probe; omega
    rw [Function.update_of_ne ne]
    have hrf : after probe = middle probe := by
      apply ihr
      intro x hx
      simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
      subst x
      omega
    rw [hrf]
    apply ihl
    intro x hx
    simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
    subst x
    omega
  | marker node code index payload children before after trees log wire miss shape childRun ih =>
    have hp := above node (by simp [currentWffObjectJobRoots])
    have ne : probe ≠ node := by intro h; subst probe; omega
    rw [Function.update_of_ne ne]
    apply ih
    intro x hx
    have hc := acyclic node x (by simpa [shape,currentWffHeapChildren,currentWffObjectJobRoots] using hx)
    omega
  | nil => rfl
  | cons node nodes before middle after tree trees headLog tailLog headRun tailRun ihh iht =>
    rw [iht (by intro x hx; exact above x (by simpa [currentWffObjectJobRoots] using List.mem_cons_of_mem node hx))]
    apply ihh
    intro x hx
    simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
    subst x
    exact above node (by simp [currentWffObjectJobRoots])

theorem current_wff_object_run_closing_uncompiled {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log) :
    ∀ record ∈ log, record.2 = none := by
  induction run with
  | cached => simp
  | «variable» => simp
  | constant => simp
  | negative node child before middle tree log wire miss shape childRun ih =>
    have frame := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ childRun node
      (by intro x hx; simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
          subst x; exact acyclic node child (by simp [shape,currentWffHeapChildren]))
    intro record hm
    rcases List.mem_append.mp hm with hm | hm
    · exact ih record hm
    · have he := List.mem_singleton.mp hm
      subst record
      exact frame.trans miss
  | binary node left right code before middle after a b la lb wire miss shape leftRun rightRun ihl ihr =>
    have fl := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ leftRun node
      (by intro x hx; simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
          subst x; exact acyclic node left (by simp [shape,currentWffHeapChildren]))
    have fr := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ rightRun node
      (by intro x hx; simp only [currentWffObjectJobRoots,List.mem_singleton] at hx
          subst x; exact acyclic node right (by simp [shape,currentWffHeapChildren]))
    intro record hm
    rcases List.mem_append.mp hm with hm | hm
    · rcases List.mem_append.mp hm with hm | hm
      · exact ihl record hm
      · exact ihr record hm
    · have he := List.mem_singleton.mp hm
      subst record
      exact fr.trans (fl.trans miss)
  | marker node code index payload children before after trees log wire miss shape childRun ih =>
    have frame := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ childRun node
      (by intro x hx; exact acyclic node x (by simpa [shape,currentWffHeapChildren,currentWffObjectJobRoots] using hx))
    intro record hm
    rcases List.mem_append.mp hm with hm | hm
    · exact ih record hm
    · have he := List.mem_singleton.mp hm
      subst record
      exact frame.trans miss
  | nil => simp
  | cons node nodes before middle after tree trees headLog tailLog headRun tailRun ihh iht =>
    intro record hm
    rcases List.mem_append.mp hm with hm | hm
    · exact ihh record hm
    · exact iht record hm

-- This is the complete live object, hence includes marker code/index/payload
-- and the original child list/arity, rather than merely a token count bound.
theorem current_wff_object_children_live_owner {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (owner : Fin N) (children : List (Fin N))
    (before after : Fin N → Option String) (trees : List (CurrentWffStackTree N))
    (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original (.children children) before trees after log)
    (miss : before owner = none)
    (edges : ∀ child ∈ children, child ∈ currentWffHeapChildren (original owner)) :
    after owner = none ∧ currentWffReadHeap original after owner = original owner := by
  have frame := current_wff_object_run_rank_frame original rank acyclic _ _ _ _ _ run owner
    (by intro child hc; exact acyclic owner child (edges child hc))
  have hn := frame.trans miss
  exact ⟨hn,by simp [currentWffReadHeap,hn]⟩

theorem current_wff_object_run_tree_count {N : Nat}
    (original : Fin N → CurrentWffHeapShape N)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log) :
    trees.length = (currentWffObjectJobRoots job).length := by
  induction run <;> simp_all [currentWffObjectJobRoots]

-- A completed shared object retains its wire through every later subtree.
theorem current_wff_object_run_preserves_completed {N : Nat}
    (original : Fin N → CurrentWffHeapShape N)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log)
    (probe : Fin N) (wire : String) (hit : before probe = some wire) :
    after probe = some wire := by
  induction run with
  | cached => exact hit
  | «variable» => exact hit
  | constant => exact hit
  | negative node child before middle tree log output miss shape childRun ih =>
    have ne : probe ≠ node := by intro he; subst probe; rw [miss] at hit; cases hit
    rw [Function.update_of_ne ne]
    exact ih hit
  | binary node left right code before middle after a b la lb output miss shape leftRun rightRun ihl ihr =>
    have ne : probe ≠ node := by intro he; subst probe; rw [miss] at hit; cases hit
    rw [Function.update_of_ne ne]
    exact ihr (ihl hit)
  | marker node code index payload children before after trees log output miss shape childRun ih =>
    have ne : probe ≠ node := by intro he; subst probe; rw [miss] at hit; cases hit
    rw [Function.update_of_ne ne]
    exact ih hit
  | nil => exact hit
  | cons node nodes before middle after tree trees headLog tailLog headRun tailRun ihh iht =>
    exact iht (ihh hit)

theorem current_wff_object_marker_closing_layout {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (owner : Fin N) (code index payload : Nat) (children : List (Fin N))
    (before after : Fin N → Option String) (trees : List (CurrentWffStackTree N))
    (log : List (Fin N × Option String))
    (shape : original owner = .marker code index payload children)
    (run : CurrentWffObjectRun original (.children children) before trees after log)
    (miss : before owner = none) :
    currentWffReadHeap original after owner = .marker code index payload children ∧
      trees.length = children.length := by
  have ownerLive := current_wff_object_children_live_owner original rank acyclic owner children
    before after trees log run miss
    (by intro child hc; simpa [shape,currentWffHeapChildren] using hc)
  exact ⟨ownerLive.2.trans shape,
    current_wff_object_run_tree_count original _ _ _ _ _ run⟩

-- Every finite acyclic heap has such an administrative run. Thus ownership
-- is not obtained by assuming that a supplied evaluator succeeds. This theorem
-- chooses only opaque wire data; allocation and gate semantics remain separate.
theorem current_wff_object_node_total {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (names : Fin N → String) (node : Fin N) (before : Fin N → Option String) :
    ∃ tree after log, CurrentWffObjectRun original (.node node) before [tree] after log := by
  suffices total : ∀ k, ∀ node, rank node = k → ∀ before,
      ∃ tree after log, CurrentWffObjectRun original (.node node) before [tree] after log
      from total _ node rfl before
  intro k
  refine Nat.strongRecOn k ?_
  intro k ih node hn before
  cases hc : before node with
  | some wire => exact ⟨.variable wire,before,[],.cached node before wire hc⟩
  | none =>
    cases hs : original node with
    | «variable» wire => exact ⟨.variable wire,before,[],.variable node before wire hc hs⟩
    | constant value => exact ⟨.constant value,before,[],.constant node before value hc hs⟩
    | negative child =>
      have hl := acyclic node child (by simp [hs,currentWffHeapChildren])
      rw [hn] at hl
      obtain ⟨tree,middle,log,run⟩ := ih (rank child) hl child rfl before
      exact ⟨_,_,_,.negative node child before middle tree log (names node) hc hs run⟩
    | binary code left right =>
      have hl := acyclic node left (by simp [hs,currentWffHeapChildren])
      have hr := acyclic node right (by simp [hs,currentWffHeapChildren])
      rw [hn] at hl hr
      obtain ⟨a,middle,la,runl⟩ := ih (rank left) hl left rfl before
      obtain ⟨b,after,lb,runr⟩ := ih (rank right) hr right rfl middle
      exact ⟨_,_,_,.binary node left right code before middle after a b la lb (names node) hc hs runl runr⟩
    | marker code index payload children =>
      have listTotal : ∀ xs : List (Fin N), (∀ child ∈ xs, rank child < k) →
          ∀ state, ∃ trees after log,
            CurrentWffObjectRun original (.children xs) state trees after log := by
        intro xs
        induction xs with
        | nil => intro _ state; exact ⟨[],state,[],.nil state⟩
        | cons child rest ihr =>
          intro lower state
          obtain ⟨tree,middle,headLog,headRun⟩ :=
            ih (rank child) (lower child (by simp)) child rfl state
          obtain ⟨trees,after,tailLog,tailRun⟩ :=
            ihr (by intro x hx; exact lower x (List.mem_cons_of_mem child hx)) middle
          exact ⟨_,_,_,.cons child rest state middle after tree trees headLog tailLog headRun tailRun⟩
      obtain ⟨trees,after,log,run⟩ := listTotal children
        (by intro child hm; have h := acyclic node child (by simpa [hs,currentWffHeapChildren] using hm)
            simpa only [hn] using h) before
      exact ⟨_,_,_,.marker node code index payload children before after trees log (names node) hc hs run⟩

-- A dynamic cache cut can remove a negative root, never introduce one.
theorem current_wff_object_negative_origin {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (node : Fin N)
    (before after : Fin N → Option String) (tree : CurrentWffStackTree N)
    (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original (.node node) before [tree] after log)
    (negative : currentWffStackTreeNegative tree = true) :
    ∃ child, original node = .negative child := by
  cases run <;> simp_all [currentWffStackTreeNegative]

-- This is the compiler's explicit no-double-NOT boundary, not a restriction
-- silently added to either full manuscript claim. Producer normalization still
-- has to establish it before applying the stack theorem to the actual caller.
def CurrentWffHeapNoDoubleNot {N : Nat} (original : Fin N → CurrentWffHeapShape N) : Prop :=
  ∀ node child, original node = .negative child →
    ∀ grandchild, original child ≠ .negative grandchild

theorem current_wff_object_run_safe_trees {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (safe : CurrentWffHeapNoDoubleNot original)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String)
    (trees : List (CurrentWffStackTree N)) (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original job before trees after log) :
    ∀ tree ∈ trees, currentWffStackTreeSafe tree := by
  induction run with
  | cached => simp [currentWffStackTreeSafe]
  | «variable» => simp [currentWffStackTreeSafe]
  | constant => simp [currentWffStackTreeSafe]
  | negative node child before middle tree log wire miss shape childRun ih =>
    have notNegative : currentWffStackTreeNegative tree = false := by
      cases h : currentWffStackTreeNegative tree with
      | false => rfl
      | true =>
        obtain ⟨grandchild,hg⟩ := current_wff_object_negative_origin original child before middle tree log childRun h
        exact False.elim (safe node child shape grandchild hg)
    simpa only [List.mem_singleton,forall_eq,currentWffStackTreeSafe] using
      And.intro notNegative (ih tree (by simp))
  | binary node left right code before middle after a b la lb wire miss shape leftRun rightRun ihl ihr =>
    simpa only [List.mem_singleton,forall_eq,currentWffStackTreeSafe] using
      And.intro (ihl a (by simp)) (ihr b (by simp))
  | marker node code index payload children before after trees log wire miss shape childRun ih =>
    simpa only [List.mem_singleton,forall_eq,currentWffStackTreeSafe] using ih
  | nil => simp
  | cons node nodes before middle after tree trees headLog tailLog headRun tailRun ihh iht =>
    intro t ht
    rcases List.mem_cons.mp ht with he | hm
    · subst t; exact ihh tree (by simp)
    · exact iht t hm

-- The existing accepted stack kernel now applies to the tree extracted from
-- the changing shared-object run. Matching its emitted code to Python's held
-- token loop and deriving the actual gate/cache names are separate obligations.
theorem current_wff_object_run_stack_root {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (safe : CurrentWffHeapNoDoubleNot original)
    (node : Fin N) (before after : Fin N → Option String) (tree : CurrentWffStackTree N)
    (log : List (Fin N × Option String))
    (run : CurrentWffObjectRun original (.node node) before [tree] after log)
    (names : Fin N → String) (constants : Bool → String) :
    currentWffStackRun names constants (currentWffStackTreeCode tree) [] =
      some [.variable (currentWffStackTreeWire names constants tree)] := by
  apply current_wff_stack_tree_root
  exact current_wff_object_run_safe_trees original safe _ _ _ _ _ run tree (by simp)

end CryptoQUBO
