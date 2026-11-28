module
public import CryptoQUBO.CurrentCnfConcreteGroupCodec
public import Mathlib.Order.Prod.Lex.Basic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option warn.classDefReducibility false
namespace CryptoQUBO

-- Extend the exact finite iterator position to all integers. The second
-- coordinate orders values outside the iterator and makes the map injective.
def cnfSourceIteratorOrder (items : List Int) : LinearOrder Int :=
  LinearOrder.lift' (fun value => toLex (items.idxOf value,value))
    (fun _ _ same => congrArg (fun pair => (ofLex pair).2) same)

-- Every complete distinct finite-set iterator is realized by the order codec
-- already used by the accepted normalized group/cache/full-return theorem.
-- Natural/reverse iteration are examples, not restrictions on Python order.
theorem current_cnf_source_iterator_order (key : Finset Int) (items : List Int)
    (distinct : items.Nodup) (complete : items.toFinset = key) :
    letI : LinearOrder Int := cnfSourceIteratorOrder items
    letI : LE Int := (cnfSourceIteratorOrder items).toLE
    letI : LT Int := (cnfSourceIteratorOrder items).toLT
    key.sort (· ≤ ·) = items := by
  let : LinearOrder Int := cnfSourceIteratorOrder items
  let : LE Int := (cnfSourceIteratorOrder items).toLE
  let : LT Int := (cnfSourceIteratorOrder items).toLT
  have ordered : items.Pairwise (· ≤ ·) := by
    apply List.pairwise_iff_getElem.mpr
    intro i j hi hj hij
    apply Prod.Lex.left
    rw [distinct.idxOf_getElem,distinct.idxOf_getElem]
    exact hij
  have perm : (key.sort (· ≤ ·)).Perm items := by
    apply (List.perm_ext_iff_of_nodup (Finset.sort_nodup key (· ≤ ·)) distinct).mpr
    intro value
    rw [Finset.mem_sort,←complete,List.mem_toFinset]
  exact List.Perm.eq_of_pairwise' (Finset.pairwise_sort key (· ≤ ·)) ordered perm

-- Versioned repair: the old definition's inferred LE instance was the built-in
-- Int order, so its orders parameter did not affect the actual enumeration.
-- Bind the comparison projections explicitly; retain the frozen old theorem.
def cnfSourceLiteralEnumerationV2 (orders : Finset Int → LinearOrder Int)
    (key : Finset Int) : List Int :=
  letI : LinearOrder Int := orders key
  letI : LE Int := (orders key).toLE
  letI : LT Int := (orders key).toLT
  key.sort (· ≤ ·)

theorem current_cnf_source_literal_enumeration_v2
    (orders : Finset Int → LinearOrder Int) (key : Finset Int) :
    (cnfSourceLiteralEnumerationV2 orders key).toFinset = key ∧
      (cnfSourceLiteralEnumerationV2 orders key).Nodup := by
  let : LinearOrder Int := orders key
  let : LE Int := (orders key).toLE
  let : LT Int := (orders key).toLT
  unfold cnfSourceLiteralEnumerationV2
  exact ⟨Finset.sort_toFinset _ _,Finset.sort_nodup _ _⟩

theorem current_cnf_source_actual_iterator_enumeration
    (iterator : Finset Int → List Int)
    (distinct : ∀ key, (iterator key).Nodup)
    (complete : ∀ key, (iterator key).toFinset = key) :
    cnfSourceLiteralEnumerationV2 (fun key => cnfSourceIteratorOrder (iterator key)) = iterator := by
  funext key
  exact current_cnf_source_iterator_order key (iterator key) (distinct key) (complete key)

end CryptoQUBO
