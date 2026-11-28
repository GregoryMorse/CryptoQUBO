# P07 integer inverse-cipher trace

Checkpoint A01 2409 / native2457. The 961-line, 93,764-byte Challenge uses
the concrete selected inverse-34 generator and the exact projected trace
graph for AES-128, AES-192 and AES-256. Solution proves the principal
integer encoding unconditionally. It applies the compared transport with
the proved equality of the entire polynomial and equality of auxiliary
widths, then uses the accepted original trace theorem.
[Challenge](../CryptoQUBO/Palomar/P07IntegerTraceChallenge.lean) ·
[Solution](../CryptoQUBO/Palomar/P07IntegerTraceSolution.lean) ·
[Comparator configuration](../comparator-p07-integer-trace-principal-v1.json).

The exact comparison matched the transport type, seven named definitions,
351 project values and 237 supporting proof types. Both owning checkers
and allowed-axiom audits passed. The Challenge has no project imports.
All 452 project imports of Solution matched accepted source and artifact
evidence. Earlier elaboration and comparison failures exposed numeric
instance and generated proof-name differences. The checked Challenge
restores those names and instances.
[Exact comparison](a01-2409-p07-int-strict-v2.log) ·
[Delivery record](a01-2409-p07-integer-trace-principal-v1.json).

The first stock Comparator run rejected the inductive `Encodes` in its
definition-target list. The strict comparison still checks `Encodes`
exactly. The next Comparator run and first Challenge import audit reached
the soft memory threshold. After scoped file-cache reclaim, the import
audit passed and Comparator reached NanoDa acceptance of the full Solution
export. Its 120-second deadline elapsed after it launched Lean. Direct
stock Lean replay of the same export also reached 120 seconds. Independent
Lean replay of this export and protected placement remain open. The earlier
exact comparison and independent checks of the original integer theorem are
retained.
[Comparator result](a01-2409-p07-int-comparator-v3.json) ·
[NanoDa output](a01-2409-p07-int-comparator-v3.log) ·
[Direct Lean result](a01-2409-p07-int-lean-export-v1.json) ·
[Original encoding composition](a01-2391-inverse34-encoding-composition-v1.json).

1. The older paper still needs confirmed human metadata, an eligible pinned
   public SHA, successful GitHub CI on that SHA, and protected Palomar
   acceptance covering all 62 selections. The local package has 57 direct
   capped placements and five checked compositions. Historical benchmark
   and search limits are documented.
2. The integer encryption and decryption readouts need their exact protected
   placement. Use the checked original proofs and the concrete polynomial
   and graphs in a separate capped packet. Preserve the checked integer and
   real proof compositions.
3. Return to stock Lean replay of the full trace export only with a concrete
   change to its expensive proof dependency path. Protected acceptance must
   include the exact definitions and the unconditional composition.

Both ledgers and the 1,127-line AES draft are preserved. Zero original
obligations closed and no new stock fresh results were recorded. The goal
remains active.
