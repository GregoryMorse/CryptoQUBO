module
public import CryptoQUBO.CurrentPesCallerReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def PesCallerLabelListGraph {N : Nat} (graph : Fin N → PesReservationObject N)
    (root : Fin N) (names : List String) : Prop :=
  ∃ nodes : List (Fin N), graph root=.container nodes ∧
    ∀ name∈names, ∃ node∈nodes, graph node=.label name

def PesCallerVarmapGraph {N : Nat} (graph : Fin N → PesReservationObject N)
    (root : Fin N) (names : List String) : Prop :=
  ∃ keyNodes valueNodes : List (Fin N), graph root=.container (keyNodes++valueNodes) ∧
    ∀ name∈names, ∃ node∈valueNodes, graph node=.label name

-- Each row is (output names, input names), matching qubomap[0] and [1][1][1].
def PesCallerQuboRowsGraph {N : Nat} (graph : Fin N → PesReservationObject N)
    (root : Fin N) (rows : List (List String × List String)) : Prop :=
  ∃ rowNodes : List (Fin N), graph root=.container rowNodes ∧
    ∀ row∈rows, ∃ node∈rowNodes, ∃ outputRoot metadataRoot marker encodingRoot coefficientRoot inputRoot,
      graph node=.container [outputRoot,metadataRoot] ∧
      graph metadataRoot=.container [marker,encodingRoot] ∧
      graph encodingRoot=.container [coefficientRoot,inputRoot] ∧
      PesCallerLabelListGraph graph outputRoot row.1 ∧ PesCallerLabelListGraph graph inputRoot row.2

theorem current_pes_global_graph_child {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (node child : Fin N) (children : List (Fin N))
    (hr : PesReservationReachable graph roots node) (hg : graph node=.container children)
    (hc : child∈children) : PesReservationReachable graph roots child := by
  exact PesReservationReachable.child hr (by simp [hg,pesReservationChildren,hc])

theorem current_pes_global_list_reachable {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (root : Fin N) (names : List String)
    (hr : PesReservationReachable graph roots root) (hg : PesCallerLabelListGraph graph root names)
    (name : String) (hn : name∈names) :
    ∃ node, PesReservationReachable graph roots node ∧ graph node=.label name := by
  obtain ⟨nodes,hroot,hlabels⟩ := hg
  obtain ⟨node,hnode,hlabel⟩ := hlabels name hn
  exact ⟨node,current_pes_global_graph_child graph roots root node nodes hr hroot hnode,hlabel⟩

theorem current_pes_global_varmap_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N) (names : List String)
    (hr : root∈roots) (hg : PesCallerVarmapGraph graph root names) :
    ∀ name∈names, name∈pesCallerReserveMany graph roots initial := by
  obtain ⟨keys,values,hroot,hlabels⟩ := hg
  intro name hn
  obtain ⟨node,hnode,hlabel⟩ := hlabels name hn
  exact current_pes_caller_reserve_many_reachable graph roots initial root node name hr
    (current_pes_global_graph_child graph [root] root node (keys++values)
      (PesReservationReachable.root (by simp)) hroot (List.mem_append.mpr (Or.inr hnode))) hlabel

theorem current_pes_global_rows_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N)
    (rows : List (List String × List String)) (hr : root∈roots) (hg : PesCallerQuboRowsGraph graph root rows) :
    ∀ row∈rows, ∀ name∈row.1++row.2, name∈pesCallerReserveMany graph roots initial := by
  obtain ⟨rowNodes,hroot,hrows⟩ := hg
  intro row hrow name hn
  obtain ⟨node,hnode,outRoot,metaRoot,marker,encRoot,coeffRoot,inRoot,hpair,hmeta,henc,hout,hin⟩ := hrows row hrow
  have rn := current_pes_global_graph_child graph [root] root node rowNodes
    (PesReservationReachable.root (by simp)) hroot hnode
  have rout := current_pes_global_graph_child graph [root] node outRoot _ rn hpair (by simp)
  have rmeta := current_pes_global_graph_child graph [root] node metaRoot _ rn hpair (by simp)
  have renc := current_pes_global_graph_child graph [root] metaRoot encRoot _ rmeta hmeta (by simp)
  have rin := current_pes_global_graph_child graph [root] encRoot inRoot _ renc henc (by simp)
  rcases List.mem_append.mp hn with ho | hi
  · obtain ⟨label,hl,hlabel⟩ := current_pes_global_list_reachable graph [root] outRoot row.1 rout hout name ho
    exact current_pes_caller_reserve_many_reachable graph roots initial root label name hr hl hlabel
  · obtain ⟨label,hl,hlabel⟩ := current_pes_global_list_reachable graph [root] inRoot row.2 rin hin name hi
    exact current_pes_caller_reserve_many_reachable graph roots initial root label name hr hl hlabel

def pesCallerGlobalReserve {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String) : Finset String :=
  pesCallerReserveMany graph [varmapRoot,originalRowsRoot,processedRowsRoot] initial

theorem current_pes_global_initial_preserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String) :
    initial ⊆ pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial := by
  exact current_pes_caller_reserve_many_mono graph _ initial

theorem current_pes_global_varmap_covered {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String) (names : List String)
    (hg : PesCallerVarmapGraph graph varmapRoot names) :
    ∀ name∈names, name∈pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial := by
  exact current_pes_global_varmap_reserved graph _ initial varmapRoot names (by simp) hg

theorem current_pes_global_original_rows_covered {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String)
    (rows : List (List String × List String)) (hg : PesCallerQuboRowsGraph graph originalRowsRoot rows) :
    ∀ row∈rows, ∀ name∈row.1++row.2,
      name∈pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial := by
  exact current_pes_global_rows_reserved graph _ initial originalRowsRoot rows (by simp) hg

theorem current_pes_global_processed_rows_covered {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String)
    (rows : List (List String × List String)) (hg : PesCallerQuboRowsGraph graph processedRowsRoot rows) :
    ∀ row∈rows, ∀ name∈row.1++row.2,
      name∈pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial := by
  exact current_pes_global_rows_reserved graph _ initial processedRowsRoot rows (by simp) hg

theorem current_pes_global_empty_ready {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String) (names seeds : List String)
    (hg : PesCallerVarmapGraph graph varmapRoot names) (hs : ∀ name∈seeds, name∈names) :
    PesTaggedReady ⟨[],fun _ => none⟩ seeds
      (pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial).toList := by
  constructor
  · simp
  · simp
  · trivial
  · intro name hn
    exact Finset.mem_toList.mpr (current_pes_global_varmap_covered graph _ _ _ initial names hg name (hs name hn))
  · simp

theorem current_pes_global_future_name_persists (state : PesTaggedCallerState)
    (calls : List PesTaggedCall) (name : String) (h : name∈state.used) :
    name∈(pesTaggedCallerRun state calls).used := by
  exact current_pes_tagged_caller_run_used_mono state calls name h

theorem current_pes_global_future_aux_disjoint (state : PesTaggedCallerState)
    (earlierCalls : List PesTaggedCall) (call : PesTaggedCall) (name : String) (h : name∈state.used)
    (j : Fin (pesProducerWidth call.arity)) :
    pesFreshAuxLabels (pesTaggedCallerRun state earlierCalls).used call.candidates j≠name := by
  intro he
  exact current_pes_fresh_aux_disjoint _ call.candidates j (he.symm ▸ current_pes_global_future_name_persists state earlierCalls name h)

theorem current_pes_global_future_split_disjoint (state : PesTaggedCallerState)
    (earlierCalls : List PesTaggedCall) (candidate name : String) (h : name∈state.used) :
    pesFreshName (pesTaggedCallerRun state earlierCalls).used candidate≠name := by
  intro he
  exact current_pes_fresh_unused _ candidate (he.symm ▸ current_pes_global_future_name_persists state earlierCalls name h)

theorem current_pes_global_caller_reconstruction {N : Nat} (graph : Fin N → PesReservationObject N)
    (varmapRoot originalRowsRoot processedRowsRoot : Fin N) (initial : Finset String)
    (names seeds : List String) (hg : PesCallerVarmapGraph graph varmapRoot names)
    (hs : ∀ name∈seeds, name∈names) (counter : Int) (calls : List PesTaggedCall)
    (sol : String → Option Bool) (hsol : PesSolutionAvailable seeds sol)
    (ha : PesTaggedCallsAvailable seeds
      ⟨⟨[],fun _ => none⟩,(pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial).toList,counter⟩ calls) :
    let state : PesTaggedCallerState :=
      ⟨⟨[],fun _ => none⟩,(pesCallerGlobalReserve graph varmapRoot originalRowsRoot processedRowsRoot initial).toList,counter⟩
    let final := pesTaggedCallerRun state calls
    final.counter=counter+(calls.map (fun call => (pesProducerWidth call.arity : Int))).sum ∧
      ∃ completed, pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
        PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
        (∀ name∈seeds, completed name=sol name) ∧
        PesSolutionAvailable (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed := by
  dsimp only
  constructor
  · exact current_pes_tagged_caller_run_counter _ calls
  · exact current_pes_tagged_caller_run_reconstruction _ seeds calls
      (current_pes_global_empty_ready graph varmapRoot originalRowsRoot processedRowsRoot initial names seeds hg hs) ha sol hsol

end CryptoQUBO
