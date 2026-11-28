module
public import CryptoQUBO.CurrentCnfGroupAccounting
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Input order is the source's normalized traversal order. The normalization
-- codec is separate; repeated absolute ids and repeated rows are allowed here.
def cnfBinaryKey (row : List Int) : Finset Nat := (row.map Int.natAbs).toFinset

def cnfBinaryInsert (buckets : Finset Nat → List (List Int)) (row : List Int) :
    Finset Nat → List (List Int) :=
  if row.length=2 then fun key =>
    if key=cnfBinaryKey row then buckets key++[row] else buckets key
  else buckets

def cnfBinaryPass (rows : List (List Int)) : Finset Nat → List (List Int) :=
  rows.foldl cnfBinaryInsert (fun _ => [])

theorem current_cnf_binary_insert_lookup
    (buckets : Finset Nat → List (List Int)) (row : List Int) (key : Finset Nat) :
    cnfBinaryInsert buckets row key = buckets key ++
      (if row.length=2 ∧ key=cnfBinaryKey row then [row] else []) := by
  by_cases hl : row.length=2 <;> by_cases hk : key=cnfBinaryKey row <;>
    simp [cnfBinaryInsert,hl,hk]

theorem current_cnf_binary_fold_lookup
    (rows : List (List Int)) (buckets : Finset Nat → List (List Int)) (key : Finset Nat) :
    rows.foldl cnfBinaryInsert buckets key = buckets key ++
      rows.filter (fun row => decide (row.length=2 ∧ key=cnfBinaryKey row)) := by
  induction rows generalizing buckets with
  | nil => simp
  | cons row rows ih =>
    rw [List.foldl_cons,ih,current_cnf_binary_insert_lookup]
    by_cases h : row.length=2 ∧ key=cnfBinaryKey row <;>
      simp [h,List.append_assoc]

theorem current_cnf_binary_pass_lookup (rows : List (List Int)) (key : Finset Nat) :
    cnfBinaryPass rows key =
      rows.filter (fun row => decide (row.length=2 ∧ key=cnfBinaryKey row)) := by
  simpa [cnfBinaryPass] using current_cnf_binary_fold_lookup rows (fun _ => []) key

theorem current_cnf_binary_pass_member (rows : List (List Int))
    (key : Finset Nat) (row : List Int) :
    row∈cnfBinaryPass rows key ↔ row∈rows ∧ row.length=2 ∧ key=cnfBinaryKey row := by
  simp [current_cnf_binary_pass_lookup]

-- Three lookups, in exactly (a,b), (b,c), (a,c) source order. Equal keys
-- deliberately duplicate their buckets; no partition/disjointness is asserted.
def cnfBinaryThreeGroup (rows : List (List Int)) (a b c : Int) : List (List Int) :=
  [[a,b,c]] ++ cnfBinaryPass rows {a.natAbs,b.natAbs} ++
    cnfBinaryPass rows {b.natAbs,c.natAbs} ++
    cnfBinaryPass rows {a.natAbs,c.natAbs}

def cnfBinaryThreeEmit (rows : List (List Int)) (row : List Int) : List (List (List Int)) :=
  match row with
  | [a,b,c] => let group := cnfBinaryThreeGroup rows a b c
              if 2≤group.length then [group] else []
  | _ => []

def cnfBinaryThreeFinder (rows : List (List Int)) : List (List (List Int)) :=
  rows.flatMap (cnfBinaryThreeEmit rows)

theorem current_cnf_binary_three_group_member (rows : List (List Int))
    (a b c : Int) (row : List Int) :
    row∈cnfBinaryThreeGroup rows a b c ↔ row=[a,b,c] ∨
      row∈cnfBinaryPass rows {a.natAbs,b.natAbs} ∨
      row∈cnfBinaryPass rows {b.natAbs,c.natAbs} ∨
      row∈cnfBinaryPass rows {a.natAbs,c.natAbs} := by
  simp [cnfBinaryThreeGroup]

theorem current_cnf_binary_three_emit_member (rows : List (List Int))
    (head : List Int) (group : List (List Int)) :
    group∈cnfBinaryThreeEmit rows head ↔ ∃ a b c,
      head=[a,b,c] ∧ group=cnfBinaryThreeGroup rows a b c ∧ 2≤group.length := by
  cases head with
  | nil => simp [cnfBinaryThreeEmit]
  | cons a tail => cases tail with
    | nil => simp [cnfBinaryThreeEmit]
    | cons b tail => cases tail with
      | nil => simp [cnfBinaryThreeEmit]
      | cons c tail => cases tail with
        | nil =>
          simp [cnfBinaryThreeEmit]
          constructor
          · rintro ⟨hl,rfl⟩; exact ⟨rfl,hl⟩
          · rintro ⟨rfl,hl⟩; exact ⟨hl,rfl⟩
        | cons d tail => simp [cnfBinaryThreeEmit]

theorem current_cnf_binary_three_finder_member (rows : List (List Int))
    (group : List (List Int)) :
    group∈cnfBinaryThreeFinder rows ↔ ∃ a b c,
      [a,b,c]∈rows ∧ group=cnfBinaryThreeGroup rows a b c ∧ 2≤group.length := by
  simp only [cnfBinaryThreeFinder,List.mem_flatMap,current_cnf_binary_three_emit_member]
  constructor
  · rintro ⟨head,hh,a,b,c,rfl,hg,hl⟩
    exact ⟨a,b,c,hh,hg,hl⟩
  · rintro ⟨a,b,c,hh,hg,hl⟩
    exact ⟨[a,b,c],hh,a,b,c,rfl,hg,hl⟩

theorem current_cnf_binary_three_finder_subgroup (rows : List (List Int)) :
    ∀ group∈cnfBinaryThreeFinder rows,∀ row∈group,row∈rows := by
  intro group hg row hr
  obtain ⟨a,b,c,hh,rfl,_⟩ := (current_cnf_binary_three_finder_member rows group).mp hg
  rcases (current_cnf_binary_three_group_member rows a b c row).mp hr with h|h|h|h
  · simpa [h] using hh
  all_goals exact ((current_cnf_binary_pass_member rows _ row).mp h).1

theorem current_cnf_binary_three_finder_accounting (rows : List (List Int))
    (sat : List Int → Prop) :
    ((∀ group∈cnfBinaryThreeFinder rows,∀ row∈group,sat row) ∧
      (∀ row∈rows,¬cnfGroupConsumed (cnfBinaryThreeFinder rows) row → sat row)) ↔
      ∀ row∈rows,sat row :=
  current_cnf_group_exclusion_accounting rows (cnfBinaryThreeFinder rows) sat
    (current_cnf_binary_three_finder_subgroup rows)

-- Every emitted head is consumed; no claim that every ternary is emitted.
theorem current_cnf_binary_three_head_consumed (rows : List (List Int))
    (a b c : Int) (hh : [a,b,c]∈rows)
    (hl : 2≤(cnfBinaryThreeGroup rows a b c).length) :
    cnfGroupConsumed (cnfBinaryThreeFinder rows) [a,b,c] := by
  refine ⟨cnfBinaryThreeGroup rows a b c,?_,?_⟩
  · exact (current_cnf_binary_three_finder_member rows _).mpr ⟨a,b,c,hh,rfl,hl⟩
  · exact (current_cnf_binary_three_group_member rows a b c _).mpr (Or.inl rfl)

-- The exact first-pass formula also proves absence/presence without relying
-- on a separate finite-map implementation or assuming distinct variable ids.
theorem current_cnf_binary_pass_empty (rows : List (List Int)) (key : Finset Nat) :
    cnfBinaryPass rows key=[] ↔
      ¬∃ row∈rows,row.length=2 ∧ key=cnfBinaryKey row := by
  rw [List.eq_nil_iff_forall_not_mem]
  simp only [current_cnf_binary_pass_member]
  constructor
  · intro h ⟨row,hr,hl,hk⟩; exact h row ⟨hr,hl,hk⟩
  · intro h row ⟨hr,hl,hk⟩; exact h ⟨row,hr,hl,hk⟩

end CryptoQUBO
