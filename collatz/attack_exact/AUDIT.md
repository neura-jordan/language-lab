# Can different starts or events compare equal?

**I found no way for different records to pass the supplied comparison under its build and filesystem assumptions.** This audit checks the method and tests it with synthetic data. The full run must separately report 1,820,181,220 matches in 744 groups. Even a successful match cannot exclude a mathematical omission shared by both searches.

## Attempts to break the comparison

- I checked all 268,288 entries for nonterminal states in the 11-step lookup table. I enumerated parity words in order and solved each affine equation backwards for its starting residue. The 28,952 legal entries agreed on rank increment, multiplier, offset and next state. Every other entry was rejected. The largest multiplier was 6,561 and the largest offset was 6,551.
- I independently decoded 84,972 synthetic records from both disk formats across all 744 buckets. They included every event code, every padding length, a full flush and both extreme ranks. The comparator accepted shuffled data. It rejected swapped outcomes with unchanged totals, a changed start, duplicate starts, a missing final record and a missing highest bucket.
- Only the expected record total changed in the test copy of the comparator. The tests used an isolated directory and one comparison thread.

## Why the method works

For a fixed 154-step parity word the coefficient of the start in the numerator is a power of three. It is odd and therefore invertible modulo 2^154. Each word identifies at most one start below 2^154. Ranking the legal words gives 102,189,625,021,179 choices. The bucket preserves the high rank bits. The remaining 37 rank bits and seven event bits fit exactly in 44 bits. Event codes stop at 103, so padding ending in 127 is distinct. Strict rank ordering rules out duplicates. The decoder checks each record and the exact end position.

Both searches require the multiplicative factor to exceed one at every nonempty prefix through step 178 and forbid three consecutive odd steps. These conditions exclude any earlier descent and any residue 7 modulo 8 before step 176. Both event loops therefore begin in time. The two modular joins handle wraparound, and the six job lists cover all 65 cuts exactly once. I found no overflow or overlapping thread writes under the checked bounds.

## Reproduction

Run `python3 falsify.py /path/to/review` with GCC, GMP and OpenMP on little-endian 64-bit Linux. See `falsify.log` for the result. Keep assertions enabled in production. Defining `NDEBUG` removes essential operations including writes and modular inversion. Use fresh working files and a filesystem with atomic append. The inspected binaries retained assertions and the run used ext4.
