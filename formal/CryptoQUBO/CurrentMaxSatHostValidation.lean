module
public import CryptoQUBO.CurrentMaxSatSourceReconstruction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
noncomputable section
namespace CryptoQUBO

/-- Exact scalar tags at the caller's finite post-dictionary/iterator boundary.
`other` includes every object failing all three exact type tests. It does not
identify Python equality, hashing, subclasses, or dictionary construction. -/
inductive CnfMaxSatHostScalar where
  | integer : Int → CnfMaxSatHostScalar
  | boolean : Bool → CnfMaxSatHostScalar
  | string : String → CnfMaxSatHostScalar
  | other : Nat → CnfMaxSatHostScalar

inductive CnfMaxSatHostError where
  | primaryType : CnfMaxSatHostError
  | weightType : CnfMaxSatHostError
  | negativeWeight : CnfMaxSatHostError
  | literalType : CnfMaxSatHostError
  | missingIndex : Nat → CnfMaxSatHostError
  | reservedType : CnfMaxSatHostError
  | boundary : Nat → CnfMaxSatHostError

def cnfMaxSatHostPrimary : List (CnfMaxSatHostScalar × CnfMaxSatHostScalar) →
    Except CnfMaxSatHostError (List (Nat × String))
  | [] => .ok []
  | (.integer index,.string name)::rest =>
      if 0 ≤ index then do
        let tail ← cnfMaxSatHostPrimary rest
        pure ((index.toNat,name)::tail)
      else .error .primaryType
  | _::_ => .error .primaryType

def cnfMaxSatHostPrimaryEncoding (primary : List (Nat × String)) :
    List (CnfMaxSatHostScalar × CnfMaxSatHostScalar) :=
  primary.map (fun entry => (.integer (entry.1 : Int),.string entry.2))

def CnfMaxSatPrimaryAvailable (primary : List (Nat × String)) (clause : List Int) : Prop :=
  ∀ literal ∈ clause,(cnfMaxSatPrimaryLookup primary literal.natAbs).isSome

def cnfMaxSatHostClause (primary : List (Nat × String)) : List CnfMaxSatHostScalar →
    Except CnfMaxSatHostError (List Int)
  | [] => .ok []
  | (.integer literal)::rest =>
      if (cnfMaxSatPrimaryLookup primary literal.natAbs).isSome then do
        let tail ← cnfMaxSatHostClause primary rest
        pure (literal::tail)
      else .error (.missingIndex literal.natAbs)
  | _::_ => .error .literalType

/-- A boundary error is propagated, not replaced by a successful iterable.
Outer iteration/unpacking and clause materialization remain explicit cuts. -/
def CnfMaxSatHostRow := Except CnfMaxSatHostError
  ((Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) × CnfMaxSatHostScalar)

def cnfMaxSatHostRows (primary : List (Nat × String)) : List CnfMaxSatHostRow →
    Except CnfMaxSatHostError (List (List Int × Int))
  | [] => .ok []
  | (.error error)::_ => .error error
  | (.ok (clause,.integer weight))::rest =>
      if 0 ≤ weight then do
        let values ← clause
        let literals ← cnfMaxSatHostClause primary values
        let tail ← cnfMaxSatHostRows primary rest
        pure ((literals,weight)::tail)
      else .error .negativeWeight
  | (.ok (_, _))::_ => .error .weightType

def cnfMaxSatHostRowsEncoding (rows : List (List Int × Int)) : List CnfMaxSatHostRow :=
  rows.map (fun row => .ok (.ok (row.1.map CnfMaxSatHostScalar.integer),.integer row.2))

def cnfMaxSatHostReserved : List CnfMaxSatHostScalar → Except CnfMaxSatHostError (List String)
  | [] => .ok []
  | (.string name)::rest => do
      let tail ← cnfMaxSatHostReserved rest
      pure (name::tail)
  | _::_ => .error .reservedType

/-- The exact validation order after boundary materializations: primary-map
items, raw rows (weights BEFORE clauses), then the reserved-name set view.
Normalization is performed only after this whole prefix succeeds. -/
def cnfMaxSatHostValidate
    (primary : Except CnfMaxSatHostError (List (CnfMaxSatHostScalar × CnfMaxSatHostScalar)))
    (rows : List CnfMaxSatHostRow)
    (reserved : Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) :
    Except CnfMaxSatHostError (List (Nat × String) × List (List Int × Int) × List String) := do
  let items ← primary
  let decoded ← cnfMaxSatHostPrimary items
  let clauses ← cnfMaxSatHostRows decoded rows
  let names ← reserved
  let used ← cnfMaxSatHostReserved names
  pure (decoded,clauses,used)

theorem current_cnf_maxsat_host_primary (input : List (CnfMaxSatHostScalar × CnfMaxSatHostScalar))
    (primary : List (Nat × String)) :
    cnfMaxSatHostPrimary input = .ok primary ↔ input = cnfMaxSatHostPrimaryEncoding primary := by

  constructor
  · intro accepted
    induction input generalizing primary with
    | nil =>
      have equal : []=primary := Except.ok.inj accepted
      subst primary
      rfl
    | cons entry rest ih =>
      rcases entry with ⟨key,value⟩
      cases key with
      | integer index =>
        cases value with
        | string name =>
          by_cases h : 0 ≤ index
          · cases hr : cnfMaxSatHostPrimary rest with
            | error error => simp [cnfMaxSatHostPrimary,h,hr,Functor.map,Except.map] at accepted
            | ok tail =>
              have equal : (index.toNat,name)::tail=primary := by
                simpa only [cnfMaxSatHostPrimary,h,ite_true,hr,Bind.bind,Except.bind,pure,Except.pure,Except.ok.injEq] using accepted
              subst primary
              have encoded := ih tail hr
              have cast : (index.toNat : Int)=index := Int.toNat_of_nonneg h
              simp only [cnfMaxSatHostPrimaryEncoding,List.map_cons,cast]
              exact congrArg (List.cons (.integer index,.string name)) encoded
          · simp [cnfMaxSatHostPrimary,h] at accepted
        | integer value => simp [cnfMaxSatHostPrimary] at accepted
        | boolean value => simp [cnfMaxSatHostPrimary] at accepted
        | other value => simp [cnfMaxSatHostPrimary] at accepted
      | boolean value => simp [cnfMaxSatHostPrimary] at accepted
      | string value => simp [cnfMaxSatHostPrimary] at accepted
      | other value => simp [cnfMaxSatHostPrimary] at accepted
  · rintro rfl
    induction primary with
    | nil => rfl
    | cons entry rest ih =>
      simp only [cnfMaxSatHostPrimaryEncoding,List.map_cons,cnfMaxSatHostPrimary,
        Int.natCast_nonneg,ite_true,Int.toNat_natCast] at ih ⊢
      rw [ih]
      rfl

theorem current_cnf_maxsat_host_clause (primary : List (Nat × String))
    (input : List CnfMaxSatHostScalar) (clause : List Int) :
    cnfMaxSatHostClause primary input = .ok clause ↔
      input = clause.map CnfMaxSatHostScalar.integer ∧ CnfMaxSatPrimaryAvailable primary clause := by

  constructor
  · intro accepted
    induction input generalizing clause with
    | nil =>
      have equal : []=clause := Except.ok.inj accepted
      subst clause
      exact ⟨rfl,by simp [CnfMaxSatPrimaryAvailable]⟩
    | cons value rest ih =>
      cases value with
      | integer literal =>
        by_cases h : (cnfMaxSatPrimaryLookup primary literal.natAbs).isSome
        · cases hr : cnfMaxSatHostClause primary rest with
          | error error => simp [cnfMaxSatHostClause,h,hr,Functor.map,Except.map] at accepted
          | ok tail =>
            have equal : literal::tail=clause := by
              simpa only [cnfMaxSatHostClause,h,ite_true,hr,Bind.bind,Except.bind,pure,Except.pure,Except.ok.injEq] using accepted
            subst clause
            obtain ⟨encoded,ready⟩ := ih tail hr
            refine ⟨?_,?_⟩
            · exact congrArg (List.cons (.integer literal)) encoded
            · intro value member
              rcases List.mem_cons.mp member with rfl | tail
              · exact h
              · exact ready value tail
        · simp [cnfMaxSatHostClause,h] at accepted
      | boolean value => simp [cnfMaxSatHostClause] at accepted
      | string value => simp [cnfMaxSatHostClause] at accepted
      | other value => simp [cnfMaxSatHostClause] at accepted
  · rintro ⟨rfl,ready⟩
    induction clause with
    | nil => rfl
    | cons literal rest ih =>
      have h := ready literal List.mem_cons_self
      have ht := ih (fun value hm => ready value (List.mem_cons_of_mem literal hm))
      simp only [List.map_cons,cnfMaxSatHostClause,h,ite_true,ht,Bind.bind,Except.bind,pure,Except.pure]

theorem current_cnf_maxsat_host_rows (primary : List (Nat × String))
    (input : List CnfMaxSatHostRow) (rows : List (List Int × Int)) :
    cnfMaxSatHostRows primary input = .ok rows ↔
      input = cnfMaxSatHostRowsEncoding rows ∧
        ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1 := by

  constructor
  · intro accepted
    induction input generalizing rows with
    | nil =>
      have equal : []=rows := Except.ok.inj accepted
      subst rows
      exact ⟨rfl,by simp⟩
    | cons entry rest ih =>
      cases entry with
      | error error => simp [cnfMaxSatHostRows] at accepted
      | ok entry =>
        rcases entry with ⟨clause,weight⟩
        cases weight with
        | integer weight =>
          by_cases h : 0 ≤ weight
          · cases clause with
            | error error => simp [cnfMaxSatHostRows,h,Bind.bind,Except.bind] at accepted
            | ok values =>
              cases hc : cnfMaxSatHostClause primary values with
              | error error => simp [cnfMaxSatHostRows,h,Bind.bind,Except.bind,hc] at accepted
              | ok literals =>
                cases hr : cnfMaxSatHostRows primary rest with
                | error error => simp [cnfMaxSatHostRows,h,Bind.bind,Except.bind,hc,hr] at accepted
                | ok tail =>
                  have equal : (literals,weight)::tail=rows := by
                    simpa only [cnfMaxSatHostRows,h,ite_true,Bind.bind,Except.bind,hc,hr,
                      Functor.map,Except.map,pure,Except.pure,Except.ok.injEq] using accepted
                  subst rows
                  obtain ⟨encoded,ready⟩ := (current_cnf_maxsat_host_clause primary values literals).mp hc
                  obtain ⟨encodedTail,readyTail⟩ := ih tail hr
                  refine ⟨?_,?_⟩
                  · change Except.ok (Except.ok values,CnfMaxSatHostScalar.integer weight)::rest =
                      Except.ok (Except.ok (literals.map CnfMaxSatHostScalar.integer),CnfMaxSatHostScalar.integer weight)::
                        cnfMaxSatHostRowsEncoding tail
                    rw [encoded,encodedTail]
                  · intro row member
                    rcases List.mem_cons.mp member with rfl | tail
                    · exact ⟨h,ready⟩
                    · exact readyTail row tail
          · simp [cnfMaxSatHostRows,h] at accepted
        | boolean value => simp [cnfMaxSatHostRows] at accepted
        | string value => simp [cnfMaxSatHostRows] at accepted
        | other value => simp [cnfMaxSatHostRows] at accepted
  · rintro ⟨rfl,ready⟩
    induction rows with
    | nil => rfl
    | cons row rest ih =>
      have head := ready row List.mem_cons_self
      have ht := ih (fun entry hm => ready entry (List.mem_cons_of_mem row hm))
      have hc := (current_cnf_maxsat_host_clause primary (row.1.map CnfMaxSatHostScalar.integer) row.1).mpr ⟨rfl,head.2⟩
      change cnfMaxSatHostRows primary
        (Except.ok (Except.ok (row.1.map CnfMaxSatHostScalar.integer),CnfMaxSatHostScalar.integer row.2)::
          cnfMaxSatHostRowsEncoding rest) = Except.ok (row::rest)
      simp only [cnfMaxSatHostRows,head.1,ite_true,Bind.bind,Except.bind,hc,ht,pure,Except.pure]

theorem current_cnf_maxsat_host_reserved (input : List CnfMaxSatHostScalar) (reserved : List String) :
    cnfMaxSatHostReserved input = .ok reserved ↔ input = reserved.map CnfMaxSatHostScalar.string := by

  induction input generalizing reserved with
  | nil => cases reserved <;> simp [cnfMaxSatHostReserved]
  | cons value rest ih =>
    cases value with
    | string name =>
      cases reserved <;> cases hr : cnfMaxSatHostReserved rest <;>
        simp [cnfMaxSatHostReserved,hr,Functor.map,Except.map] at * <;> grind
    | integer value => cases reserved <;> simp [cnfMaxSatHostReserved]
    | boolean value => cases reserved <;> simp [cnfMaxSatHostReserved]
    | other value => cases reserved <;> simp [cnfMaxSatHostReserved]

/-- Exact success characterization, including all supplied boundary failures.
No malformed scalar, negative row, missing literal, or later cancellation can
be hidden behind a precondition on the normalized aggregate. -/
theorem current_cnf_maxsat_host_validation
    (primaryInput : Except CnfMaxSatHostError (List (CnfMaxSatHostScalar × CnfMaxSatHostScalar)))
    (rowInput : List CnfMaxSatHostRow)
    (reservedInput : Except CnfMaxSatHostError (List CnfMaxSatHostScalar))
    (primary : List (Nat × String)) (rows : List (List Int × Int)) (reserved : List String) :
    cnfMaxSatHostValidate primaryInput rowInput reservedInput = .ok (primary,rows,reserved) ↔
      primaryInput = .ok (cnfMaxSatHostPrimaryEncoding primary) ∧
      rowInput = cnfMaxSatHostRowsEncoding rows ∧
      (∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1) ∧
      reservedInput = .ok (reserved.map CnfMaxSatHostScalar.string) := by

  have bind_success {α β : Type} (value : Except CnfMaxSatHostError α)
      (next : α → Except CnfMaxSatHostError β) (output : β) :
      (value >>= next)=.ok output ↔ ∃ input,value=.ok input ∧ next input=.ok output := by
    cases value <;> simp [Bind.bind,Except.bind]
  constructor
  · intro accepted
    simp only [cnfMaxSatHostValidate,bind_success,pure,Except.pure,Except.ok.injEq] at accepted
    obtain ⟨entries,he,decoded,hp,clauses,hr,names,hn,used,hu,equal⟩ := accepted
    have p : decoded=primary := congrArg Prod.fst equal
    have r : clauses=rows := congrArg (fun triple => triple.2.1) equal
    have u : used=reserved := congrArg (fun triple => triple.2.2) equal
    subst decoded;subst clauses;subst used
    have pp := (current_cnf_maxsat_host_primary entries primary).mp hp
    have rr := (current_cnf_maxsat_host_rows primary rowInput rows).mp hr
    have nn := (current_cnf_maxsat_host_reserved names reserved).mp hu
    exact ⟨he.trans (congrArg Except.ok pp),rr.1,rr.2,hn.trans (congrArg Except.ok nn)⟩
  · rintro ⟨rfl,rfl,ready,rfl⟩
    have hp := (current_cnf_maxsat_host_primary (cnfMaxSatHostPrimaryEncoding primary) primary).mpr rfl
    have hr := (current_cnf_maxsat_host_rows primary (cnfMaxSatHostRowsEncoding rows) rows).mpr ⟨rfl,ready⟩
    have hn := (current_cnf_maxsat_host_reserved (reserved.map CnfMaxSatHostScalar.string) reserved).mpr rfl
    simp only [cnfMaxSatHostValidate,Bind.bind,Except.bind,hp,hr,hn,pure,Except.pure]

theorem current_cnf_maxsat_host_weight_precedes_clause (primary : List (Nat × String))
    (clause : Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) (weight : Int)
    (rest : List CnfMaxSatHostRow) (negative : weight < 0) :
    cnfMaxSatHostRows primary (.ok (clause,.integer weight)::rest) = .error .negativeWeight := by
  simp [cnfMaxSatHostRows,show ¬0 ≤ weight by omega]

theorem current_cnf_maxsat_host_boolean_weight_rejected (primary : List (Nat × String))
    (clause : Except CnfMaxSatHostError (List CnfMaxSatHostScalar)) (value : Bool)
    (rest : List CnfMaxSatHostRow) :
    cnfMaxSatHostRows primary (.ok (clause,.boolean value)::rest) = .error .weightType := by
  rfl

/-- Erase only the String payload for an availability query. This reuses the
accepted arbitrary-row normalizer availability proof, not a physical codec. -/
def cnfMaxSatPrimaryPresence (primary : List (Nat × String)) : Nat → Option (Fin 1) :=
  fun index => (cnfMaxSatPrimaryLookup primary index).map (fun _ => ⟨0,by omega⟩)

theorem current_cnf_maxsat_primary_normalized_ready (primary : List (Nat × String))
    (rows : List (List Int × Int))
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1) :
    ∀ row ∈ cnfMaxSatNormalizeWeighted rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1 := by
  have weights := current_cnf_maxsat_normalize_nonnegative_weights rows (fun row hm => (ready row hm).1)
  have available : ∀ row ∈ rows,CnfMaxSatRawAvailable (cnfMaxSatPrimaryPresence primary) row.1 := by
    simpa [CnfMaxSatRawAvailable,cnfMaxSatPrimaryPresence,CnfMaxSatPrimaryAvailable] using
      (fun row hm => (ready row hm).2)
  have normalized := current_cnf_maxsat_normalized_available (cnfMaxSatPrimaryPresence primary) rows available
  intro row hm
  refine ⟨weights row hm,?_⟩
  simpa [CnfMaxSatRawAvailable,cnfMaxSatPrimaryPresence,CnfMaxSatPrimaryAvailable] using normalized row hm

def cnfMaxSatLabeledRow (primary : List (Nat × String)) (row : List Int × Int) : CnfMaxSatFreshRow :=
  ⟨row.1.length,cnfMaxSatRawFlags row.1,
    (fun i => (cnfMaxSatPrimaryLookup primary (row.1.get i).natAbs).getD ""),row.2⟩

def cnfMaxSatLabeledRows (primary : List (Nat × String)) (rows : List (List Int × Int)) :
    List CnfMaxSatFreshRow := rows.map (cnfMaxSatLabeledRow primary)

def cnfMaxSatPrimaryValues (primary : List (Nat × String)) (assignment : String → Bool) : Nat → Bool :=
  fun index => assignment ((cnfMaxSatPrimaryLookup primary index).getD "")

theorem current_cnf_maxsat_labeled_inputs (primary : List (Nat × String)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatPrimaryAvailable primary row.1) :
    CnfMaxSatSourceInputs (primary.map Prod.snd) (cnfMaxSatLabeledRows primary rows) := by
  intro row member i
  obtain ⟨entry,he,rfl⟩ := List.mem_map.mp member
  have found := available entry he (entry.1.get i) (List.get_mem entry.1 i)
  cases hl : cnfMaxSatPrimaryLookup primary (entry.1.get i).natAbs with
  | none => simp [hl] at found
  | some name =>
    change (cnfMaxSatPrimaryLookup primary (entry.1.get i).natAbs).getD "" ∈ _
    rw [hl]
    exact current_cnf_maxsat_primary_lookup_values primary _ name hl

theorem current_cnf_maxsat_labeled_weights (primary : List (Nat × String)) (rows : List (List Int × Int))
    (weights : ∀ row ∈ rows,0 ≤ row.2) :
    ∀ row ∈ cnfMaxSatLabeledRows primary rows,0 ≤ row.2.2.2 := by
  intro row member
  obtain ⟨entry,he,rfl⟩ := List.mem_map.mp member
  exact weights entry he

theorem current_cnf_maxsat_labeled_payload (primary : List (Nat × String)) (row : List Int × Int) :
    List.ofFn (fun i => ((cnfMaxSatLabeledRow primary row).2.1 i,
      (cnfMaxSatLabeledRow primary row).2.2.1 i)) =
      row.1.map (fun literal => (decide (literal<0),
        (cnfMaxSatPrimaryLookup primary literal.natAbs).getD "")) := by
  change List.ofFn ((fun literal : Int => (decide (literal<0),
    (cnfMaxSatPrimaryLookup primary literal.natAbs).getD "")) ∘ row.1.get) = _
  rw [←List.map_ofFn,List.ofFn_get]

theorem current_cnf_maxsat_labeled_population (primary : List (Nat × String)) (row : List Int × Int)
    (assignment : String → Bool) :
    0 < population (cnfMaxSatLabeledRow primary row).1
      (fun i => Bool.xor (assignment ((cnfMaxSatLabeledRow primary row).2.2.1 i))
        ((cnfMaxSatLabeledRow primary row).2.1 i)) ↔
      cnfSignedTruth row.1 (cnfMaxSatPrimaryValues primary assignment) = true := by
  rw [population_positive_iff,manuscript_eq17_disjunction_iff_exists_true]
  simp only [cnfSignedTruth,List.any_eq_true,cnfMaxSatLabeledRow,cnfMaxSatRawFlags,cnfMaxSatPrimaryValues]
  constructor
  · rintro ⟨i,hi⟩
    exact ⟨row.1.get i,List.get_mem row.1 i,hi⟩
  · rintro ⟨literal,hm,ht⟩
    obtain ⟨i,rfl⟩ := List.mem_iff_get.mp hm
    exact ⟨i,ht⟩

/-- All fresh allocation cursors disappear from the objective, while every
raw occurrence, weight, sign, alias and literal zero is retained. -/
theorem current_cnf_maxsat_labeled_packet_cost (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (available : ∀ row ∈ rows,CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    cnfMaxSatPreparedCost
      (cnfMaxSatSourceNames (primary.map Prod.snd) cursor (cnfMaxSatLabeledRows primary rows))
      (cnfMaxSatSourcePackets (primary.map Prod.snd) cursor (cnfMaxSatLabeledRows primary rows)
        (current_cnf_maxsat_labeled_inputs primary rows available)) assignment =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  let labeled := cnfMaxSatLabeledRows primary rows
  let ready := current_cnf_maxsat_labeled_inputs primary rows available
  let cost : CnfMaxSatFreshRow → Int := fun row => row.2.2.2 *
    (if population row.1 (fun i => Bool.xor (assignment (row.2.2.1 i)) (row.2.1 i))=0 then 1 else 0)
  have packet : ∀ record : {r // r ∈ cnfMaxSatFreshAllocated cursor labeled},
      (cnfMaxSatSourcePacket (primary.map Prod.snd) cursor labeled ready record.val record.property).2.2.2.2.1 *
      cnfMaxSatPreparedUnitCost (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
        (cnfMaxSatSourcePacket (primary.map Prod.snd) cursor labeled ready record.val record.property)
        assignment = cost record.val.2 := by
    intro record
    simp only [cnfMaxSatSourcePacket,cnfMaxSatDictionaryPreparedRow,cnfMaxSatPreparedUnitCost]
    simp_rw [current_cnf_maxsat_source_input_index]
    rfl
  trans ((cnfMaxSatFreshAllocated cursor labeled).attach.map (fun record => cost record.val.2)).sum
  · unfold cnfMaxSatPreparedCost cnfMaxSatSourcePackets
    rw [List.map_map]
    apply congrArg List.sum
    apply List.map_congr_left
    intro record _
    exact packet record
  have erase : (cnfMaxSatFreshAllocated cursor labeled).attach.map (fun record => cost record.val.2) =
      labeled.map cost := by
    have mapped : (cnfMaxSatFreshAllocated cursor labeled).attach.map (fun record => cost record.val.2) =
        ((cnfMaxSatFreshAllocated cursor labeled).map Prod.snd).map cost := by
      rw [List.map_map]
      exact List.attach_map_val (l:=cnfMaxSatFreshAllocated cursor labeled)
        (f:=fun record : (List String × Int) × CnfMaxSatFreshRow => cost record.2)
    rw [mapped,current_cnf_maxsat_fresh_recorded_rows]
  rw [erase]
  unfold labeled cnfMaxSatLabeledRows cnfWeightedViolationCost
  rw [List.map_map]
  apply congrArg List.sum
  apply List.map_congr_left
  intro row _
  have positive := current_cnf_maxsat_labeled_population primary row assignment
  have zero : population (cnfMaxSatLabeledRow primary row).1
      (fun i => Bool.xor (assignment ((cnfMaxSatLabeledRow primary row).2.2.1 i))
        ((cnfMaxSatLabeledRow primary row).2.1 i))=0 ↔
      cnfSignedTruth row.1 (cnfMaxSatPrimaryValues primary assignment)=false := by
    cases truth : cnfSignedTruth row.1 (cnfMaxSatPrimaryValues primary assignment) <;> simp [truth] at positive ⊢ <;> omega
  let count := population row.1.length (fun i => Bool.xor
    (assignment ((cnfMaxSatPrimaryLookup primary (row.1.get i).natAbs).getD ""))
    (decide (row.1.get i<0)))
  have hz : count=0 ↔ cnfSignedTruth row.1 (cnfMaxSatPrimaryValues primary assignment)=false := zero
  change row.2 * (if count=0 then 1 else 0) = _
  cases truth : cnfSignedTruth row.1 (cnfMaxSatPrimaryValues primary assignment) with
  | false =>
    have hc := hz.mpr truth
    simp only [hc,ite_true,Bool.false_eq_true,ite_false]
  | true =>
    have hc : count≠0 := by
      intro equal
      have bad := hz.mp equal
      simp [truth] at bad
    simp only [hc,ite_true,ite_false]

theorem current_cnf_maxsat_normalized_source_cost (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    cnfMaxSatPreparedCost
      (cnfMaxSatSourceNames (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)))
      (cnfMaxSatSourcePackets (primary.map Prod.snd) cursor
        (cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows))
        (current_cnf_maxsat_labeled_inputs primary _
          (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2))) assignment =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  rw [current_cnf_maxsat_labeled_packet_cost]
  · exact current_cnf_maxsat_normalize_exact_cost rows _
  · exact fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2

theorem current_cnf_maxsat_raw_source_attains (primary : List (Nat × String))
    (rows : List (List Int × Int)) (reserved : List String) (counter : Int)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved counter
    let inputs := current_cnf_maxsat_labeled_inputs primary _
      (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2)
    pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
      (cnfMaxSatSourceStore (primary.map Prod.snd) cursor labeled inputs)
      (cnfMaxSatFreshWitness cursor labeled assignment) =
      cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  dsimp only
  rw [current_cnf_maxsat_source_store_attains]
  exact current_cnf_maxsat_normalized_source_cost primary rows _ ready assignment

theorem current_cnf_maxsat_raw_source_lower_bound (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int)
    (ready : ∀ row ∈ rows,0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1)
    (assignment : String → Bool) :
    let labeled := cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)
    let inputs := current_cnf_maxsat_labeled_inputs primary _
      (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).2)
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor labeled)
        (cnfMaxSatSourceStore (primary.map Prod.snd) cursor labeled inputs) assignment := by
  dsimp only
  rw [←current_cnf_maxsat_normalized_source_cost primary rows cursor ready assignment]
  exact current_cnf_maxsat_source_store_lower_bound _ _ _ _
    (current_cnf_maxsat_labeled_weights primary _
      (fun row hm => (current_cnf_maxsat_primary_normalized_ready primary rows ready row hm).1)) assignment

end CryptoQUBO
