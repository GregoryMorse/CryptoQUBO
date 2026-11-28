module
public import CryptoQUBO.CurrentCnfPreludeJointWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeDictionaryValid (dictionary : PesOrderedTaggedDictionary) : Prop :=
  ∀ name value,dictionary.values name=some value → name∈dictionary.keys ∧ pesTaggedRecognized value

theorem current_cnf_prelude_dictionary_empty : cnfPreludeDictionaryValid ⟨[],fun _ => none⟩ := by
  intro name value hv
  cases hv

theorem current_cnf_prelude_dictionary_insert (dictionary : PesOrderedTaggedDictionary)
    (h : cnfPreludeDictionaryValid dictionary) (name : String) (value : PesTaggedMetadata)
    (hv : pesTaggedRecognized value) : cnfPreludeDictionaryValid (pesOrderedTaggedInsert dictionary name value) := by
  intro key payload he
  by_cases hk : key=name
  · subst key
    have hp : value=payload := by simpa only [pesOrderedTaggedInsert,Function.update_self,Option.some.injEq] using he
    subst payload
    refine ⟨?_,hv⟩
    change name∈if name∈dictionary.keys then dictionary.keys else dictionary.keys++[name]
    split_ifs with hn
    · exact hn
    · exact List.mem_append_right _ (List.mem_singleton_self _)
  · have ho : dictionary.values key=some payload := by simpa [pesOrderedTaggedInsert,Function.update_apply,hk] using he
    obtain ⟨hm,hr⟩ := h key payload ho
    refine ⟨?_,hr⟩
    change key∈if name∈dictionary.keys then dictionary.keys else dictionary.keys++[name]
    split_ifs
    · exact hm
    · exact List.mem_append_left _ hm

theorem current_cnf_prelude_dictionary_insert_many (dictionary : PesOrderedTaggedDictionary)
    (h : cnfPreludeDictionaryValid dictionary) (entries : List (String × PesTaggedMetadata))
    (he : ∀ p∈entries,pesTaggedRecognized p.2) :
    cnfPreludeDictionaryValid (pesOrderedTaggedInsertMany dictionary entries) := by
  induction entries generalizing dictionary with
  | nil => exact h
  | cons p rest ih =>
    exact ih _ (current_cnf_prelude_dictionary_insert dictionary h p.1 p.2 (he p (List.mem_cons_self)))
      (fun p hp => he p (List.mem_cons_of_mem _ hp))

theorem current_cnf_prelude_dictionary_step (state : PesTaggedCallerState)
    (op : PesLiteralCallerOperation) (h : cnfPreludeDictionaryValid state.dictionary) :
    cnfPreludeDictionaryValid (pesLiteralCallerStep state op).dictionary := by
  cases op with
  | equality C limit candidate =>
    exact current_cnf_prelude_dictionary_insert state.dictionary h _ _ (Or.inr rfl)
  | nf call =>
    apply current_cnf_prelude_dictionary_insert_many state.dictionary h
    intro p hp
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hp
    exact Or.inr rfl

theorem current_cnf_prelude_dictionary_run (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) (h : cnfPreludeDictionaryValid state.dictionary) :
    cnfPreludeDictionaryValid (pesLiteralCallerRun state operations).dictionary := by
  induction operations generalizing state with
  | nil => exact h
  | cons op rest ih => exact ih _ (current_cnf_prelude_dictionary_step state op h)

end CryptoQUBO
