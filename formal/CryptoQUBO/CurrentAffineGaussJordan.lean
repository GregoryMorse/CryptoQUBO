module
public import CryptoQUBO.CurrentAffineRankLoop
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentAffineGaussPrefix (width column : Nat) (rows : Nat → Nat) : Prop :=
  column≤width ∧ ∀ i,i<width → ∀ j,j<column → (rows i).testBit j=decide (i=j)

def currentAffineGaussFullRank (width : Nat) (rows : Nat → Nat) : Prop :=
  ∀ value,(∀ i,i<width → currentAffineMaskParity width (rows i) value=false) →
    ∀ j,j<width → value j=false

def currentAffineGaussSwap (rows : Nat → Nat) (column pivot : Nat) : Nat → Nat :=
  fun i => if i=column then rows pivot else if i=pivot then rows column else rows i

def currentAffineGaussClear (rows : Nat → Nat) (column : Nat) : Nat → Nat :=
  fun i => if i≠column ∧ (rows i).testBit column=true then rows i ^^^ rows column else rows i

def currentAffineGaussColumn (rows : Nat → Nat) (column pivot : Nat) : Nat → Nat :=
  currentAffineGaussClear (currentAffineGaussSwap rows column pivot) column

def currentAffineGaussRealizes (width : Nat) (original reduced inverse : Nat → Nat) : Prop :=
  ∀ value i,i<width → currentAffineMaskParity width (reduced i) value=
    currentAffineMaskParity width (inverse i)
      (fun j => currentAffineMaskParity width (original j) value)

theorem current_affine_mask_parity_truncate (width cutoff mask : Nat) (value : Nat → Bool)
    (le : cutoff≤width) (zero : ∀ j,cutoff≤j → j<width → value j=false) :
    currentAffineMaskParity width mask value=currentAffineMaskParity cutoff mask value := by
  induction width with
  | zero =>
    have he : cutoff=0 := by omega
    subst cutoff
    rfl
  | succ width ih =>
    by_cases he : cutoff=width+1
    · rw [he]
    · have hl : cutoff≤width := by omega
      rw [currentAffineMaskParity,zero width hl (by omega)]
      simp only [Bool.and_false,Bool.xor_false]
      exact ih hl (fun j hj hb => zero j hj (by omega))

theorem current_affine_mask_parity_prefix_unit (column row mask : Nat) (value : Nat → Bool)
    (hprefix : ∀ j,j<column → mask.testBit j=decide (row=j)) :
    currentAffineMaskParity column mask value=if row<column then value row else false := by
  induction column with
  | zero => simp [currentAffineMaskParity]
  | succ column ih =>
    rw [currentAffineMaskParity,ih (fun j hj => hprefix j (by omega)),hprefix column (by omega)]
    by_cases he : row=column
    · subst row;simp
    · by_cases hr : row<column
      · simp [he,hr,Nat.lt_succ_of_lt hr]
      · have hn : ¬row<column+1 := by omega
        simp [he,hr,hn]

/-- Full rank makes the source's search over rows column..width-1 succeed. -/
theorem current_affine_gauss_pivot_exists (width column : Nat) (rows : Nat → Nat)
    (hprefix : currentAffineGaussPrefix width column rows) (lt : column<width)
    (rank : currentAffineGaussFullRank width rows) :
    ∃ pivot,column≤pivot ∧ pivot<width ∧ (rows pivot).testBit column=true := by
  by_contra missing
  have absent : ∀ i,column≤i → i<width → (rows i).testBit column=false := by
    intro i hi hb
    cases h : (rows i).testBit column with
    | false => rfl
    | true => exact False.elim (missing ⟨i,hi,hb,h⟩)
  let value : Nat → Bool := fun j => if j<column then (rows j).testBit column else decide (j=column)
  have zero : ∀ i,i<width → currentAffineMaskParity width (rows i) value=false := by
    intro i hi
    rw [current_affine_mask_parity_truncate width (column+1) (rows i) value (by omega)
      (by
        intro j hj _
        have h1 : ¬j<column := by omega
        have h2 : j≠column := by omega
        simp only [value,ite_eq_right h1,decide_eq_false h2])]
    rw [currentAffineMaskParity,current_affine_mask_parity_prefix_unit column i (rows i) value
      (hprefix.2 i hi)]
    by_cases h : i<column
    · simp only [value,ite_eq_left h,lt_irrefl,ite_false,decide_true,Bool.and_true]
      cases (rows i).testBit column <;> rfl
    · have hz := absent i (by omega) hi
      simp [h,hz,value]
  have bad := rank value zero column lt
  simp [value] at bad

theorem current_affine_gauss_swap_rank (width column pivot : Nat) (rows : Nat → Nat)
    (hc : column<width) (hp : pivot<width) (rank : currentAffineGaussFullRank width rows) :
    currentAffineGaussFullRank width (currentAffineGaussSwap rows column pivot) := by
  intro value zero
  apply rank value
  intro i hi
  by_cases he : i=pivot
  · subst i
    have h := zero column hc
    simpa [currentAffineGaussSwap] using h
  · by_cases hec : i=column
    · subst i
      have h := zero pivot hp
      simpa [currentAffineGaussSwap,he,Ne.symm he] using h
    · simpa [currentAffineGaussSwap,hec,he] using zero i hi

theorem current_affine_gauss_clear_rank (width column : Nat) (rows : Nat → Nat)
    (hc : column<width) (rank : currentAffineGaussFullRank width rows) :
    currentAffineGaussFullRank width (currentAffineGaussClear rows column) := by
  intro value zero
  have pivot : currentAffineMaskParity width (rows column) value=false := by
    simpa [currentAffineGaussClear] using zero column hc
  apply rank value
  intro i hi
  have h := zero i hi
  unfold currentAffineGaussClear at h
  split at h
  · rw [current_affine_mask_parity_xor,pivot,Bool.xor_false] at h;exact h
  · exact h

theorem current_affine_gauss_swap_realizes (width column pivot : Nat)
    (original reduced inverse : Nat → Nat)
    (hc : column<width) (hp : pivot<width)
    (before : currentAffineGaussRealizes width original reduced inverse) :
    currentAffineGaussRealizes width original
      (currentAffineGaussSwap reduced column pivot) (currentAffineGaussSwap inverse column pivot) := by
  intro value i hi
  unfold currentAffineGaussSwap
  split
  · exact before value pivot hp
  · split
    · exact before value column hc
    · exact before value i hi

/-- Companion clears both arrays using the REDUCED row's pivot test. -/
def currentAffineGaussClearCompanion (reduced inverse : Nat → Nat) (column : Nat) : Nat → Nat :=
  fun i => if i≠column ∧ (reduced i).testBit column=true then inverse i ^^^ inverse column else inverse i

theorem current_affine_gauss_clear_realizes (width column : Nat)
    (original reduced inverse : Nat → Nat) (hc : column<width)
    (before : currentAffineGaussRealizes width original reduced inverse) :
    currentAffineGaussRealizes width original (currentAffineGaussClear reduced column)
      (currentAffineGaussClearCompanion reduced inverse column) := by
  intro value i hi
  unfold currentAffineGaussClear currentAffineGaussClearCompanion
  split
  · rw [current_affine_mask_parity_xor,current_affine_mask_parity_xor,
      before value i hi,before value column hc]
  · exact before value i hi

theorem current_affine_gauss_swap_prefix (width column pivot : Nat) (rows : Nat → Nat)
    (hprefix : currentAffineGaussPrefix width column rows)
    (hc : column<width) (hp : pivot<width) (cp : column≤pivot) :
    currentAffineGaussPrefix width column (currentAffineGaussSwap rows column pivot) := by
  refine ⟨hprefix.1,?_⟩
  intro i hi j hj
  unfold currentAffineGaussSwap
  split
  · rename_i he
    subst i
    have hpj : pivot≠j := by omega
    have hcj : column≠j := by omega
    simpa only [decide_eq_false hpj,decide_eq_false hcj] using hprefix.2 pivot hp j hj
  · split
    · rename_i he
      subst i
      have hpj : pivot≠j := by omega
      have hcj : column≠j := by omega
      simpa only [decide_eq_false hpj,decide_eq_false hcj] using hprefix.2 column hc j hj
    · exact hprefix.2 i hi j hj

theorem current_affine_gauss_clear_prefix (width column : Nat) (rows : Nat → Nat)
    (hprefix : currentAffineGaussPrefix width column rows) (hc : column<width)
    (pivot : (rows column).testBit column=true) :
    currentAffineGaussPrefix width (column+1) (currentAffineGaussClear rows column) := by
  refine ⟨by omega,?_⟩
  intro i hi j hj
  by_cases he : j=column
  · subst j
    unfold currentAffineGaussClear
    by_cases hic : i=column
    · subst i;simp [pivot]
    · cases hb : (rows i).testBit column <;> simp [hic,hb,Nat.testBit_xor,pivot]
  · have hlt : j<column := by omega
    have hpj : (rows column).testBit j=false := by
      have hn : column≠j := by omega
      simpa only [decide_eq_false hn] using hprefix.2 column hc j hlt
    unfold currentAffineGaussClear
    split
    · simp only [Nat.testBit_xor,hpj,Bool.bne_false]
      exact hprefix.2 i hi j hlt
    · exact hprefix.2 i hi j hlt

theorem current_affine_gauss_column_prefix (width column pivot : Nat) (rows : Nat → Nat)
    (hprefix : currentAffineGaussPrefix width column rows) (hc : column<width)
    (hp : pivot<width) (cp : column≤pivot) (bit : (rows pivot).testBit column=true) :
    currentAffineGaussPrefix width (column+1) (currentAffineGaussColumn rows column pivot) := by
  apply current_affine_gauss_clear_prefix width column _
    (current_affine_gauss_swap_prefix width column pivot rows hprefix hc hp cp) hc
  simpa only [currentAffineGaussSwap,ite_true] using bit

theorem current_affine_gauss_initial_realizes (width : Nat) (original : Nat → Nat) :
    currentAffineGaussRealizes width original original (fun i => 2^i) := by
  intro value i hi
  simp only [current_affine_mask_parity_unit,ite_eq_left hi]

theorem current_affine_gauss_swap_bound (width column pivot : Nat) (rows : Nat → Nat)
    (hc : column<width) (hp : pivot<width) (bound : ∀ i,i<width → rows i<2^width) :
    ∀ i,i<width → currentAffineGaussSwap rows column pivot i<2^width := by
  intro i hi
  unfold currentAffineGaussSwap
  split
  · exact bound pivot hp
  · split
    · exact bound column hc
    · exact bound i hi

theorem current_affine_gauss_clear_companion_bound (width column : Nat)
    (reduced inverse : Nat → Nat) (hc : column<width)
    (bound : ∀ i,i<width → inverse i<2^width) :
    ∀ i,i<width → currentAffineGaussClearCompanion reduced inverse column i<2^width := by
  intro i hi
  unfold currentAffineGaussClearCompanion
  split
  · exact Nat.xor_lt_two_pow (bound i hi) (bound column hc)
  · exact bound i hi

/-- First matching source row in range(column,width). -/
def currentAffineGaussPivot (width column : Nat) (rows : Nat → Nat) : Option Nat :=
  (List.range' column (width-column)).find? (fun i => (rows i).testBit column)

theorem current_affine_gauss_pivot_search (width column : Nat) (rows : Nat → Nat)
    (hprefix : currentAffineGaussPrefix width column rows) (hc : column<width)
    (rank : currentAffineGaussFullRank width rows) :
    ∃ pivot,currentAffineGaussPivot width column rows=some pivot ∧
      column≤pivot ∧ pivot<width ∧ (rows pivot).testBit column=true := by
  obtain ⟨p,hcp,hp,hbit⟩ := current_affine_gauss_pivot_exists width column rows hprefix hc rank
  have mem : p∈List.range' column (width-column) := by
    apply List.mem_range'.mpr
    refine ⟨p-column,by omega,?_⟩
    simp only [Nat.one_mul];omega
  unfold currentAffineGaussPivot
  cases h : (List.range' column (width-column)).find? (fun i => (rows i).testBit column) with
  | none => exact False.elim ((List.find?_eq_none.mp h) p mem hbit)
  | some pivot =>
    obtain ⟨i,hi,he⟩ := List.mem_range'.mp (List.mem_of_find?_eq_some h)
    refine ⟨pivot,rfl,?_,?_,List.find?_some (p:=fun i => (rows i).testBit column) h⟩ <;> simp only [Nat.one_mul] at he <;> omega

/-- Fuel is exactly the number of remaining source columns, never a resource timeout. -/
def currentAffineGaussRun (width : Nat) : Nat → Nat → (Nat → Nat) → (Nat → Nat) →
    Option ((Nat → Nat) × (Nat → Nat))
  | 0,_,reduced,inverse => some (reduced,inverse)
  | remaining+1,column,reduced,inverse =>
    match currentAffineGaussPivot width column reduced with
    | none => none
    | some pivot =>
      let swapped := currentAffineGaussSwap reduced column pivot
      let invSwapped := currentAffineGaussSwap inverse column pivot
      currentAffineGaussRun width remaining (column+1)
        (currentAffineGaussClear swapped column)
        (currentAffineGaussClearCompanion swapped invSwapped column)

theorem current_affine_gauss_run_complete (width remaining column : Nat)
    (original reduced inverse : Nat → Nat) (columns : column+remaining=width)
    (hprefix : currentAffineGaussPrefix width column reduced)
    (rank : currentAffineGaussFullRank width reduced)
    (realizes : currentAffineGaussRealizes width original reduced inverse)
    (bound : ∀ i,i<width → reduced i<2^width)
    (invBound : ∀ i,i<width → inverse i<2^width) :
    ∃ final packet,currentAffineGaussRun width remaining column reduced inverse=some (final,packet) ∧
      currentAffineGaussPrefix width width final ∧
      currentAffineGaussRealizes width original final packet ∧
      (∀ i,i<width → final i<2^width) ∧ (∀ i,i<width → packet i<2^width) := by
  induction remaining generalizing column reduced inverse with
  | zero =>
    have he : column=width := by omega
    exact ⟨reduced,inverse,rfl,he ▸ hprefix,realizes,bound,invBound⟩
  | succ remaining ih =>
    have hc : column<width := by omega
    obtain ⟨pivot,hp,hcp,hpw,hbit⟩ := current_affine_gauss_pivot_search width column reduced hprefix hc rank
    let swapped := currentAffineGaussSwap reduced column pivot
    let invSwapped := currentAffineGaussSwap inverse column pivot
    have sRank := current_affine_gauss_swap_rank width column pivot reduced hc hpw rank
    have sRealizes := current_affine_gauss_swap_realizes width column pivot original reduced inverse hc hpw realizes
    have sBound := current_affine_gauss_swap_bound width column pivot reduced hc hpw bound
    have sInvBound := current_affine_gauss_swap_bound width column pivot inverse hc hpw invBound
    obtain ⟨final,packet,run,hpfx,hreal,hbound,hibound⟩ := ih (column+1)
      (currentAffineGaussClear swapped column)
      (currentAffineGaussClearCompanion swapped invSwapped column) (by omega)
      (current_affine_gauss_column_prefix width column pivot reduced hprefix hc hpw hcp hbit)
      (current_affine_gauss_clear_rank width column swapped hc sRank)
      (current_affine_gauss_clear_realizes width column original swapped invSwapped hc sRealizes)
      (current_affine_gauss_clear_companion_bound width column swapped swapped hc sBound)
      (current_affine_gauss_clear_companion_bound width column swapped invSwapped hc sInvBound)
    refine ⟨final,packet,?_,hpfx,hreal,hbound,hibound⟩
    simpa only [currentAffineGaussRun,hp] using run

theorem current_affine_gauss_rank_from_original_guard (width : Nat) (rows : Nat → Nat)
    (keys : Finset Nat) (values : Nat → Nat)
    (trace : CurrentAffineRankTrace (List.ofFn (fun i : Fin width => rows i)) keys values)
    (bound : ∀ i,i<width → rows i<2^width) (full : keys.card=width) :
    currentAffineGaussFullRank width rows := by
  intro residual inputs
  apply current_affine_rank_guard_residual_zero trace width ?_ full residual
  · intro v hv
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hv
    exact inputs i i.isLt
  · intro v hv
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hv
    exact bound i i.isLt

/-- Successful original rank guard guarantees the complete arithmetic producer run,
    with a bounded inverse packet recovering EVERY original residual coordinate. -/
theorem current_affine_gauss_producer_from_rank_guard (width : Nat) (rows : Nat → Nat)
    (keys : Finset Nat) (values : Nat → Nat)
    (trace : CurrentAffineRankTrace (List.ofFn (fun i : Fin width => rows i)) keys values)
    (bound : ∀ i,i<width → rows i<2^width) (full : keys.card=width) :
    ∃ final packet,currentAffineGaussRun width width 0 rows (fun i => 2^i)=some (final,packet) ∧
      (∀ i,i<width → final i=2^i) ∧ (∀ i,i<width → packet i<2^width) ∧
      (∀ residual i,i<width → currentAffineMaskParity width (packet i)
        (fun j => currentAffineMaskParity width (rows j) residual)=residual i) := by
  have rank := current_affine_gauss_rank_from_original_guard width rows keys values trace bound full
  obtain ⟨final,packet,run,hprefix,realizes,fb,pb⟩ := current_affine_gauss_run_complete width width 0
    rows rows (fun i => 2^i) (by omega) ⟨by omega,by intro i hi j hj;omega⟩ rank
    (current_affine_gauss_initial_realizes width rows) bound
    (fun i hi => Nat.pow_lt_pow_right (by decide) hi)
  have identity : ∀ i,i<width → final i=2^i := by
    intro i hi
    apply Nat.eq_of_testBit_eq
    intro j
    by_cases hj : j<width
    · rw [hprefix.2 i hi j hj,Nat.testBit_two_pow]
    · have hn : width≤j := by omega
      have hpow : 2^width≤2^j := Nat.pow_le_pow_of_le (by decide) hn
      rw [Nat.testBit_lt_two_pow (lt_of_lt_of_le (fb i hi) hpow),Nat.testBit_two_pow]
      have he : i≠j := by omega
      simp only [decide_eq_false he]
  refine ⟨final,packet,run,identity,pb,?_⟩
  intro residual i hi
  have h := realizes residual i hi
  rw [identity i hi,current_affine_mask_parity_unit,ite_eq_left hi] at h
  exact h.symm

end CryptoQUBO
