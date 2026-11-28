module
public import CryptoQUBO.CurrentCnfNussleinGlobalFrames
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinPacketStreamRun (packets : List (Fin 8 × String × String × String × String))
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  packets.foldl (fun store packet => pesNamedEmissionEventRun store
    (cnfNussleinEvents packet.1 packet.2.1 packet.2.2.1 packet.2.2.2.1 packet.2.2.2.2)) initial

def cnfNussleinNamedPackets {p : Nat} (kind : Fin p → Fin 8) (a b c s : Fin p → String)
    (order : List (Fin p)) : List (Fin 8 × String × String × String × String) :=
  order.map (fun j => (kind j,a j,b j,c j,s j))

theorem current_cnf_nusslein_named_run_stream {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → String) (order : List (Fin p)) (initial : PesNamedSparseState String) :
    cnfNussleinNamedRun kind a b c s order initial=
      cnfNussleinPacketStreamRun (cnfNussleinNamedPackets kind a b c s order) initial := by
  simp only [cnfNussleinNamedRun,cnfNussleinPacketStreamRun,cnfNussleinNamedPackets,List.foldl_map]

theorem current_cnf_nusslein_stream_append (first rest : List (Fin 8 × String × String × String × String))
    (initial : PesNamedSparseState String) :
    cnfNussleinPacketStreamRun (first++rest) initial=
      cnfNussleinPacketStreamRun rest (cnfNussleinPacketStreamRun first initial) :=
  List.foldl_append

theorem current_cnf_nusslein_named_packets_aux {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → String) :
    (cnfNussleinNamedPackets kind a b c s (List.finRange p)).map (fun packet => packet.2.2.2.2)=List.ofFn s := by
  simp only [cnfNussleinNamedPackets,List.map_map,List.finRange,List.map_ofFn,Function.comp_def]

theorem current_cnf_nusslein_named_packets_length {p : Nat} (kind : Fin p → Fin 8)
    (a b c s : Fin p → String) :
    (cnfNussleinNamedPackets kind a b c s (List.finRange p)).length=p := by
  simp [cnfNussleinNamedPackets]

theorem current_cnf_nusslein_stream_indexed (packets : List (Fin 8 × String × String × String × String))
    (initial : PesNamedSparseState String) :
    cnfNussleinPacketStreamRun packets initial=
      cnfNussleinNamedRun (fun j : Fin packets.length => (packets.get j).1)
        (fun j => (packets.get j).2.1) (fun j => (packets.get j).2.2.1)
        (fun j => (packets.get j).2.2.2.1) (fun j => (packets.get j).2.2.2.2)
        (List.finRange packets.length) initial := by
  rw [current_cnf_nusslein_named_run_stream]
  congr 1
  simp only [cnfNussleinNamedPackets,List.finRange,List.map_ofFn]
  exact (List.ofFn_get packets).symm

end CryptoQUBO
