module
public import CryptoQUBO.CurrentPesProducerWeights
public import CryptoQUBO.OlderCoveringSelection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesCoverPairings (n width : Nat) : Nat := 2*2^width-n
def pesCoverFirstLength (n width : Nat) : Nat := (n-pesCoverPairings n width)/2

/-- Literal get_cover_set count rows, including the unused second coordinate. -/
def pesCoverCountRows (n width : Nat) : List (List Nat) :=
  (List.range (pesCoverFirstLength n width)).map (fun i=>[i/2]) ++
  (List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)).map
    (fun i=>[i/2,(i+pesCoverPairings n width)/2]) ++
  (List.range' (2*2^width-pesCoverFirstLength n width)
    (2*2^width-(2*2^width-pesCoverFirstLength n width))).map (fun i=>[i/2])

def pesCoverFirstStream (n width : Nat) : List Nat :=
  (List.range (2^width)).map (fun i=>i/2) ++
  (List.range' (2*2^width-(n-2^width)) (n-2^width)).map (fun i=>i/2)

def pesCoverClosedSeed (n width p : Nat) : Nat :=
  if p≤n-2^width then (2*2^width-p)/2 else (n-p)/2

def pesCoverReversedSeed (n width p : Nat) : Nat :=
  ((pesCoverCountRows n width).reverse[p-1]?.getD []).headD 0

def pesCoverSeedSet (n width : Nat) (j : Fin width) : Finset Nat :=
  ((Finset.range (pesCoverCountRows n width).length).filter
    (fun i=>Nat.testBit (((pesCoverCountRows n width).reverse[i]?.getD []).headD 0) j.val)).image (fun i=>i+1)

theorem current_pes_cover_first_length (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    pesCoverFirstLength n width=n-2^width := by
  unfold pesCoverFirstLength pesCoverPairings; omega

theorem current_pes_cover_block_lengths (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    pesCoverFirstLength n width+pesCoverPairings n width=2^width ∧
    2*2^width-(2*2^width-pesCoverFirstLength n width)=pesCoverFirstLength n width := by
  rw [current_pes_cover_first_length n width hlo hhi]
  unfold pesCoverPairings; omega

theorem current_pes_cover_count_rows_length (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    (pesCoverCountRows n width).length=n := by
  obtain ⟨h₁,h₂⟩:=current_pes_cover_block_lengths n width hlo hhi
  have hfirst:=current_pes_cover_first_length n width hlo hhi
  simp only [pesCoverCountRows,List.length_append,List.length_map,List.length_range,List.length_range']
  rw [h₂]; omega

theorem current_pes_cover_first_coordinate_stream (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    (pesCoverCountRows n width).map (fun row=>row.headD 0)=pesCoverFirstStream n width := by
  obtain ⟨h₁,h₂⟩:=current_pes_cover_block_lengths n width hlo hhi
  have hfirst:=current_pes_cover_first_length n width hlo hhi
  simp only [pesCoverCountRows,List.map_append,List.map_map,Function.comp_def,List.headD_cons]
  change (List.range (pesCoverFirstLength n width)).map (fun i=>i/2) ++
    (List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)).map (fun i=>i/2) ++
    (List.range' (2*2^width-pesCoverFirstLength n width)
      (2*2^width-(2*2^width-pesCoverFirstLength n width))).map (fun i=>i/2) = _
  rw [← List.map_append,List.range_eq_range']
  have hjoin : List.range' 0 (pesCoverFirstLength n width) ++
      List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)=
      List.range' 0 (pesCoverFirstLength n width+pesCoverPairings n width) := by
    simpa using (List.range'_append_1 (s:=0) (m:=pesCoverFirstLength n width) (n:=pesCoverPairings n width))
  rw [hjoin,h₁,h₂,hfirst]
  simp [pesCoverFirstStream,List.range_eq_range']

theorem current_pes_cover_first_stream_length (n width : Nat) (hlo : 2^width≤n) :
    (pesCoverFirstStream n width).length=n := by
  simp only [pesCoverFirstStream,List.length_append,List.length_map,List.length_range,List.length_range']
  omega

theorem current_pes_cover_first_stream_lookup (n width i : Nat)
    (hlo : 2^width≤n) (hi : i<n) :
    (pesCoverFirstStream n width)[i]?.getD 0 =
      if i<2^width then i/2 else (2*2^width-(n-2^width)+(i-2^width))/2 := by
  unfold pesCoverFirstStream
  simp only [List.getElem?_append,List.length_map,List.length_range]
  by_cases h : i<2^width
  · simp [h,List.getElem?_map,List.getElem?_range h]
  · have htail : i-2^width<n-2^width := by omega
    simp only [h,↓reduceIte,List.getElem?_map]
    rw [List.getElem?_range' (by simpa using htail)]
    simp only [Option.map_some,Option.getD_some]
    simp only [one_mul]

theorem current_pes_cover_map_head_lookup (rows : List (List Nat)) (i : Nat) :
    (rows[i]?.getD []).headD 0=((rows.map (fun row=>row.headD 0))[i]?).getD 0 := by
  rw [List.getElem?_map]
  cases h : rows[i]? <;> simp

theorem current_pes_cover_reversed_seed_exact (n width p : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) (hp : 1≤p) (hpn : p≤n) :
    pesCoverReversedSeed n width p=pesCoverClosedSeed n width p := by
  unfold pesCoverReversedSeed
  rw [current_pes_cover_map_head_lookup,List.map_reverse,current_pes_cover_first_coordinate_stream n width hlo hhi]
  have hlen:=current_pes_cover_first_stream_length n width hlo
  have hi : p-1<(pesCoverFirstStream n width).length := by omega
  rw [List.getElem?_reverse hi]
  have he : (pesCoverFirstStream n width).length-1-(p-1)=n-p := by omega
  rw [he,current_pes_cover_first_stream_lookup n width (n-p) hlo (by omega)]
  unfold pesCoverClosedSeed
  by_cases h : p≤n-2^width
  · have hh : ¬n-p<2^width := by omega
    simp only [h,hh,↓reduceIte]
    congr 1; omega
  · have hh : n-p<2^width := by omega
    simp [h,hh]

theorem current_pes_cover_seed_membership (n width : Nat) (j : Fin width) (p : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    p∈pesCoverSeedSet n width j ↔
      1≤p ∧ p≤n ∧ Nat.testBit (pesCoverClosedSeed n width p) j.val=true := by
  have hlen:=current_pes_cover_count_rows_length n width hlo hhi
  simp only [pesCoverSeedSet,Finset.mem_image,Finset.mem_filter,Finset.mem_range]
  constructor
  · rintro ⟨i,⟨hi,hbit⟩,he⟩
    have hp : 1≤p := by omega
    have hpn : p≤n := by omega
    refine ⟨hp,hpn,?_⟩
    have hs:=current_pes_cover_reversed_seed_exact n width p hlo hhi hp hpn
    unfold pesCoverReversedSeed at hs
    have heq : p-1=i := by omega
    rw [heq] at hs; rwa [← hs]
  · rintro ⟨hp,hpn,hbit⟩
    refine ⟨p-1,⟨by omega,?_⟩,by omega⟩
    have hs:=current_pes_cover_reversed_seed_exact n width p hlo hhi hp hpn
    unfold pesCoverReversedSeed at hs
    rwa [hs]

theorem current_pes_cover_source_dimension_brackets (n : Nat) (hn : 2≤n) :
    2^(pesProducerWidth n)≤n ∧ n≤2*2^(pesProducerWidth n) := by
  obtain ⟨hl,hu⟩:=log2_power_bracket (n-1) (by omega)
  rw [current_pes_producer_width_floor_log]
  simp only [Nat.pow_succ] at hu
  omega

theorem current_pes_cover_source_count_rows_length (n : Nat) (hn : 2≤n) :
    (pesCoverCountRows n (pesProducerWidth n)).length=n := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n hn
  exact current_pes_cover_count_rows_length n _ hl hu

theorem current_pes_cover_source_seed_membership (n : Nat) (hn : 2≤n)
    (j : Fin (pesProducerWidth n)) (p : Nat) :
    p∈pesCoverSeedSet n (pesProducerWidth n) j ↔
      1≤p ∧ p≤n ∧
        (pesCoverClosedSeed n (pesProducerWidth n) p &&& 2^j.val)≠0 := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n hn
  rw [current_pes_cover_seed_membership n _ j p hl hu,covering_source_bitmask_iff]

end CryptoQUBO
