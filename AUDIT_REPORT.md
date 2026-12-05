> **See section 7 (latest corrections): several structural observations stated in sections 1-6 were falsified by the L=10 and L=12 runs.**

# Audit report: length-6 cyclic words, exceptional-prime support (and extension to L = 4, 5, 7)

Environment: fresh clone of New-Working-Bench (byte-identical to the working files); Python + sympy + scipy only.
Reproduce: `python verify_all.py; python verify_every_word.py; python verify_lower_bounds.py; python verify_stageC2.py; python verify_stageC3.py; python verify_pairs.py; python verify_census.py`

## 1. Verified from stored exact data (no solver in the verification path)
| Claim | Verifier |
|---|---|
| 4096 words = 4049 LP-feasible (exact primal-dual certificates, <=2 positive penalties) + 47 LP-infeasible (exact Farkas) | verify_every_word.py |
| exact s_min for all 4049 feasible words: 3027 / 950 / 72 | verify_lower_bounds.py |
| 700 rotation classes = 689 feasible + 11 infeasible (4 locally coverable, 7 locally infeasible; 47 words) | verify_census.py |
| census: s_min classes 511 / 163 / 15; gap histogram 674 / 7 (1/2) / 3 (1) / 4 (3/2) / 1 (2) | verify_census.py |
| all 15 s_min=2 classes: every one of the 16 supports of size <=2 (all five exceptional primes) is either an exact optimal dual or strictly below q_LP; unique attaining pair; distribution {7,11}x5 {7,13}x5 {11,13}x4 {13,37}x1 | verify_pairs.py |
| 21 period-three classes: strict complementarity, face dimensions, witnesses, integer lower bounds | verify_stageC3.py |

Additional exact results (verify_wheels.py, standalone, definition-only): all 689 explicit wheels verify; for 681 of the 689 classes q_DP is certified EXACTLY by (exact LP certificate: q_DP >= ceil(q_LP)) + (verified wheel: q_DP <= #primes), with no DP, solver or search. The remaining 8 classes (113113, 119119, 173173, 177177, 179179, 193193, 379379, 799799) have q_DP > ceil(q_LP); their lower bounds are the Stage C arguments (exact dual budget test + short cores / parity / branch coverage; DP and MILP agree).
Structural sanity check (structural_stats.py): the proven bound s_min <= #non-dominated exceptional primes has 0 violations at L=4,5,6,7.

## 2. Model/mask-universe audit
* exceptional masks = direct residue enumeration: 0 mismatches, all words, L = 4,5,6,7
* ordinary masks = direct recurrence simulation: complete for all primes 7 <= p < 300000 and every generated mask reproduced (L=4,5,6,7; L=7: 577,856 masks, largest prime ~5e7); primes above the bound: p | N_{i,e} algebra + factorization completeness (every N_{i,e} = product of listed prime powers, all factors prime): L=4,5,6,7, 0 failures
* mask systems rotation-equivariant (prime-labelled, hence capacity-preserving): 0 mismatches, L=4,5,6,7
* explicit integer wheels (modulus + CRT x0) verified from the DEFINITION for all 689 classes (no mask data): endpoint condition, selected endings never intercepted, rejected endings intercepted; wheel size = q_DP
* q_DP: exhaustive DP == MILP on all 689 classes; DFS agrees on the 21 period-three classes
* bug found and fixed in my own checker (p=7 ordinary for L != 6); L=6 unaffected (7 | R_6)

## 3. Extension to other lengths (same pipeline; exact LP/s_min certificates; q_DP by DP for L<=5, MILP for L=7 with every wheel verified)
| L | words | classes | locally infeasible (words) | LP-infeasible, locally coverable (words) | feasible (words) | max s_min | integrality gaps |
|---|---|---|---|---|---|---|---|
| 4 | 256 | 70 | 16 | 5 | 235 | 1 | none |
| 5 | 1024 | 208 | 10 | 3 | 1011 | 1 | none |
| 6 | 4096 | 700 | 42 | 5 | 4049 | 2 | 15 of 689 classes |
| 7 | 16384 | 2344 | 35 | 3 | 16346 | 0 | 1 class (3377937: q_LP 35/2, q_DP 18) |
| 8 | 65536 | 8230 | 40 | 9 | 65487 | 3 (one class: 11111111, support {11,73,101}) | 17 classes with fractional q_LP (all q_DP = ceil(q_LP)); beyond-ceiling gaps: none |
| 9 | 262144 | 29144 | 54 | 3 | 262087 | 1 (811 classes, every one with support {37}) | 25 classes with fractional q_LP (denominator 2; all q_DP = ceil(q_LP)); beyond-ceiling gaps: none |
The L=4 classification reproduces the earlier independent result (16 / 5 / 235).

## 4. Corrections to the two status documents
* q_LP = Q(all five exceptional primes), not "Q(empty ...)".
* 113113: minimum pair is {11,13} (Q({7,11}) = 20/3 < 7).
* Document tables of branch-wise MAX coverage for 193193 / 379379 reproduce; the quoted COUNTS of optimal selections (84, 44, 204, 128) do not (immaterial to any bound).

## 5. Still open / limits
* The problem definition itself (alphabet {1,3,7,9}; primes 2,5 excluded; 3 and other exceptional primes handled mod p) is taken as given. L=4 agreement with the earlier framework supports consistency, not independence.
* q_DP lower bounds for the 689 classes rest on exhaustive DP (cross-checked by MILP; DFS only on 21 classes); there is no short certificate. Short human proofs exist for 7 of the 8 beyond-ceiling classes; 379379 at N=8 is a finite branch computation (max core coverage 13 < 14).
* L=7 integer optima: solver-reported (DP cross-check on 16 classes incl. the gap class); wheels (upper bounds) exact.
* Structural statements are observations on the classes tested, not theorems. CORRECTION (supersedes an earlier version of this line): "s_min = 0 implies q_DP = q_LP" is FALSE (L=7, class 3377937: s_min=0, q_LP = 35/2, q_DP = 18). What holds in every class tested is  s_min = 0  =>  eps := q_DP - ceil(q_LP) = 0  (57 + 200 + 511 + 2336 classes at L=4,5,6,7). eps > 0 occurs at L=6 (8 classes, all period-three, all with s_min >= 1) and in NO class at L=4,5,7,8,9 (all censuses exhaustive; L=8: 8223 and L=9: 29135 feasible classes, eps = 0 in every one).
  CORRECTION: "s_min = 2 occurs only at L=6" and "s_min <= 2 for every feasible word" are specific to L <= 7: at L=8 the class 11111111 has s_min = 3 (q_LP = 47/8, q_DP = 6; exact certificates, all 2-subsets certified below q_LP).

## 6a. Full L = 8 census (supersedes the sample below; census_general.py with WL=8, results in general_L/census_L8.json)
8230 classes: 8223 LP-feasible, 5 locally infeasible, 2 LP-infeasible but locally coverable (40 / 9 / 65487 words); no LP-feasible class is integer-infeasible.
s_min over classes: 0: 7461, 1: 754, 2: 7, 3: 1. eps = q_DP - ceil(q_LP) = 0 in all 8223 classes, so q_DP is certified exactly in every class by (exact LP certificate) + (wheel verified from the definition); the MILP is not needed for any L=8 conclusion.
s_min >= 2 classes (minimum supports now EXACTLY audited by general_L/gen_pairs_general.py: for each class every support of size < s_min is certified strictly below q_LP, and exactly one support of size s_min attains q_LP; log: general_L/gen_pairs_L8_log.txt): 11111111 {11,73,101}; 11113333, 17179393, 33737737, 77979979, 99999999 {11,101}; 11777139 {11,73}; 17379197 {11,137}. All contain prime 11.
Sanity: s_min <= #non-dominated exceptional primes holds (0 violations); s_min = 0 => eps = 0 holds (7461 classes).

## 6b. Full L = 9 census (census_general.py, WL=9, run in two slices; general_L/census_L9.json)
29144 classes: 29135 LP-feasible, 6 locally infeasible, 3 LP-infeasible but locally coverable (262087 / 54 / 3 words = 262144). s_min over classes: 0: 28324, 1: 811; every s_min = 1 class has the single support {37} (exceptional primes 3 and 333667 are never needed). eps = 0 in all 29135 feasible classes, so q_DP is certified exactly in every class by exact LP bound + verified wheel. Sanity: s_min <= #non-dominated primes holds (0 violations); s_min = 0 => eps = 0 holds (28324 classes); 15 of the s_min = 0 classes have fractional q_LP (hence q_DP > q_LP by rounding only).

## 6. Out-of-sample test at L = 8 (earlier 320-class sample; now subsumed by 6a) (census_L8_test.py; all LP/s_min certificates exact, q_DP by MILP with every wheel verified)
Tested: all 70 half-periodic classes (abcdabcd, where 10^4+1 = 73*137 divides B) + 250 random other classes (a sample, NOT exhaustive).
* half-periodic: 69 LP-feasible, 1 LP-infeasible; s_min {0:61, 1:6, 2:1, 3:1}; eps = 0 in all 69.
* random sample: 250 LP-feasible; s_min {0:219, 1:30, 2:1}; eps = 0 in all 250.
Prediction tested: because L=6 beyond-ceiling classes were period-three words (1001 | B) with a large exceptional share of the mask universe and few ordinary masks, the analogous L=8 half-periodic words were expected to produce eps > 0. NOT CONFIRMED. The post-hoc L=6 rule (ordinary masks <= 11 and >= 4 exceptional masks of size >= 3), which caught 8/8 but had 4 false positives in-sample, also fails out of sample (11111111: 2 ordinary masks, 4 big exceptional masks, eps = 0; 99999999: 0 ordinary masks, eps = 0). The L=6 feature analysis (eps_features.py) is therefore descriptive only; no structural explanation of why eps > 0 arises only at L=6 is established.


## 7. Latest results and corrections (L = 10 sample, L = 12 sample)
Method as in section 3 (exact LP/s_min certificates; q_DP by MILP with every wheel verified from the definition; selected claims re-checked by exhaustive branching search, general_L/verify_L10.py, verify_L12*.py). These are SAMPLES: L=10: all 208 half-periodic classes (abcde abcde) + 6767 random classes of ~104,900; L=12: all 700 half-periodic classes + 3489 random classes of ~350,000.

| L | sample | feasible classes | eps > 0 | integer-infeasible (LP-feasible) | s_min distribution |
|---|---|---|---|---|---|
| 10 | half-periodic (208) | 204 | 49 (44 with eps=1, 5 with eps=2; all have s_min=1) | 1 (9999999999) | 0:89 1:112 2:2 3:1 |
| 10 | random (6767) | 6766 | 0 | 0 | 0:6104 1:655 2:7 |
| 12 | half-periodic (700) | 700 | 9 (7 with eps=1, 2 with eps=2) | 3 (1^12, 7^12, 9^12) | 0:496 1:180 2:22 3:2 |
| 12 | random (3489) | 3489 | 2 (173797971793: 26->27; 177777793193: 19->20) | 0 | 0:2759 1:657 2:68 3:5 |

Independently confirmed (exhaustive search, not MILP): 9999999999 has no ordinary masks and none of the 111,104 one-mask-or-none selections covers all 30 events; 1^12, 7^12, 9^12 admit no integer cover (exhaustive branching search; LP-feasible although their L=6 analogues were LP-infeasible); eps>0 for the four smallest L=10 classes (1777717777, 7779977799, 1117711177, 1133311333); at L=12 for 113113113113, 119119119119, 193193193193, 191919191919 (q_LP=7, q_DP=9, s_min=0) and 177777793193. NOT independently confirmed (MILP lower bound only; wheel upper bound exact): the remaining eps>0 classes, including 173797971793.

CORRECTIONS (these supersede earlier statements in this report and in earlier messages):
1. "eps > 0 occurs only at L=6" is FALSE: it occurs at L=10 and L=12. It remains true that no eps>0 class exists at L=4,5,7,8,9 (exhaustive).
2. "s_min = 0 implies eps = 0" is FALSE: L=12, 191919191919 has s_min = 0, q_LP = 7, q_DP = 9 (verified).
3. "All eps>0 classes are half-periodic" is FALSE: 177777793193 (L=12) is not (verified).
4. The prediction "gaps appear in half-periodic words exactly when L/2 is odd" is REFUTED: L=12 (L/2 = 6) half-periodic words have gaps while L=8 has none. L=12 shares the small exceptional primes 7, 11, 13, 37 with L=6; this is the most plausible common feature but is NOT established.
5. LP-feasible but integer-infeasible classes exist (L=10: 9999999999; L=12: 1^12, 7^12, 9^12). The earlier statement that no feasible class is integer-infeasible holds only for L=4..9.
6. Observation: the eight L=6 beyond-ceiling classes reappear at L=12 as their doubled words ww (113113113113, 119119119119, 173173173173, 177177177177, 179179179179, 193193193193, 379379379379, 799799799799) with identical q_LP and q_DP; L=12 adds 191919191919 and the non-half-periodic 177777793193 (and, MILP-only, 173797971793).
7. s_min = 3 is not unique to L=8: L=10 half-periodic (1 class: 9999999999 in the sample), L=12 (7 classes in the samples).


## 8. Full L = 10 census (supersedes the L=10 sample figures in section 7)
census_general.py, WL=10, ten slices; merged file general_L/census_L10.json. All 104,968 rotation classes / 1,048,576 words. Certificates exact (LP, s_min); q_DP by MILP with every wheel verified from the definition; every eps>0 class re-checked by independent exhaustive branching search (verify_L10_all.py, verify_L10b.py).
* Status: 104,950 LP-feasible classes (1,048,432 words), 13 locally infeasible (130 words), 5 LP-infeasible but locally coverable (14 words).
* s_min over feasible classes: 0: 94,097; 1: 10,644; 2: 207; 3: 2 (9999999999 and the non-half-periodic 1173199379, support {11,41,271}).
* Integer-infeasible although LP-feasible: exactly one class, 9999999999 (exhaustive enumeration, section 7).
* eps = q_DP - ceil(q_LP): 0 in 104,898 classes; 1 in 46; 2 in 5. All 51 eps>0 classes have s_min = 1 and were confirmed independently (no cover with q_DP - 1 masks found by exhaustive search; wheel gives q_DP). 49 are half-periodic (of 203 feasible half-periodic classes), 2 are not (1173333997: q_LP 21, q_DP 22; 1193119917: q_LP 23, q_DP 24). The earlier 6,767-class random sample found no non-half-periodic gap because the rate is about 2 in 105,000.
* q_LP denominators seen: 1 (104,647 classes), 2 (278), 3 (18), 4 (6).
* At L=10, s_min = 0 => eps = 0 holds in all 94,097 classes (it fails at L=12, section 7).
* Because eps>0 exists, q_DP is NOT certified by LP bound + wheel alone for these 51 classes; their lower bounds rest on the exhaustive search (no short certificate).


## 9. Attempt to characterise the L = 10 half-periodic gap classes (negative result, descriptive only)
Half-periodic classes (abcde abcde): 204 LP-feasible; 49 with eps>0, plus the integer-infeasible 9999999999.
* Divisibility of B by 3, 41, 271 (B = 100001*K, 100001 = 11*9091, so 11 and 9091 always divide B) does NOT predict gaps: gap rate 38/131 = 29% when none of 3, 41, 271 divides B; 11/67 = 16% when only 3 does.
* Gaps live inside s_min >= 1: of the 112 half-periodic classes with s_min = 1, 49 (44%) have eps>0; none of the 89 with s_min = 0 does.
* At L=10 EVERY class with s_min = 1 has a single-prime support from {11, 41, 271}, and all 51 gap classes (half-periodic or not) have support {11}: 51 of the 8,393 classes with support {11} (0.6%; 49 of the 110 half-periodic ones), 0 of the 2,231 with support {41} and 0 of the 20 with support {271}.
* This is NOT a general rule: at L=6 gap classes include support {13} (119119, and others), so "support contains 11" does not carry across lengths.
No clean characterisation (in terms of digit counts, divisibility flags, or LP fractionality) was found; the gap rate within the half-periodic family is high (about 25%) but unexplained.


## 10. Obstruction cores for the nine smallest L = 10 gap classes (general_L/cores_general.py, parity_general.py; exact duals, branching search)
Classes (q_LP -> q_DP): 1777717777 (19/2 -> 11), 7779977799 (10 -> 11), 1117711177 (19/2 -> 12, two failing levels), 1133311333 (11 -> 12), 1177311773 (21/2 -> 12), 1737917379 (11 -> 12), 1771917719 (11 -> 12), 1993319933 (11 -> 12).
* Every first failing level has a COUNTING obstruction (infeasible only because of the mask budget N; the core stays coverable with more masks), a core of 11-12 events, a single capacity (prime 11) and one or two overlap-forced events. No size-independent (odd-cycle / capacity+overlap) core appears, unlike five of the eight L=6 classes.
* The L=6 size/parity argument does NOT transfer: at L=10 large ordinary masks (size >= 3) exist besides the exceptional ones, and size counting alone leaves N-mask exact covers open (e.g. 7779977799: sizes 4+5+8 plus seven size-2 masks gives exactly 10 masks). The L=10 lower bounds therefore rest on the exhaustive search; no short human argument was found.
Only these nine were analysed (time limit); the other 42 L=10 gap classes were not.

### 10b. Second batch (22 of the 51 L = 10 gap classes now analysed)
Further classes: 1171711717, 1179911799, 1197711977, 1197911979, 1199911999, 1331713317, 1339313393, 1731917319, 1779317793, 3399733997, 7777977779, 1111911119, 1113711137, 1117311173 (and 1177311773 etc. from batch 1).
* Counting obstructions with capacity {11} only remain the rule. One exception: 1197911979 (q_LP 12 -> 13) has a SIZE-INDEPENDENT core of just 2 events (capacity of prime 11 plus forced-overlap events 2:3, 3:1, 6:3), a short conflict obstruction of the L=6 capacity+overlap type.
* In the counting cases the minimal core usually has exactly N+1 events (N = failing budget). Structure checked in 1179911799 and 1197711977 (core_structure.py): every allowed mask meets the core in exactly ONE event except a single prime-11 exceptional mask, which meets it in three; all 30 events are forced (exact-once). This is a near-packing structure, but the lower bound is NOT a pure counting/pigeonhole argument (using the 3-event mask would leave N-1 masks sufficient by count); it also needs the exact-once overlap constraints. No short proof was derived; the 29 remaining classes were not analysed.

### 10c. All 51 L = 10 gap classes analysed (cores_general.py, structure_all.py; results in general_L/cores_L10_*.json, structure_all.json)
* 56 failing levels (5 classes have two): 54 COUNTING obstructions and 2 size-independent capacity+overlap obstructions (1197911979: 2-event core; 1173333997: 3-event core; both use only the capacity of prime 11 plus forced-overlap events). In every one of the 56 levels the only capacity in the minimal core is that of prime 11.
* 49 of the counting levels have a minimal core of exactly N+1 events (N = failing budget). In ALL 49, the allowed masks that meet the core in two or more events are exceptional masks of prime 11 only (1 to 3 such masks, meeting the core in 2 to 5 events); every other allowed mask meets the core in at most one event. Since at most one prime-11 mask can be used, counting alone would permit N+2-t masks (t = largest intersection), so the bound is NOT a pigeonhole argument by itself; the exact-once overlap constraints are also needed.
* The remaining 5 counting levels (second failing levels of the five classes 1117711177, 1171711717, 1333313333, 1113311133, 1137711377) have much larger cores (N+5 or N+6 events) in which several ordinary masks also meet the core in two or more events.
* No short human proof was derived for any counting level. Interpretation (not proved): at L=10 the LP can split the single capacity of prime 11 fractionally between masks in a way no integer cover can mimic.


## 11. Short, independently verified proofs for two L = 10 gap classes (general_L/proof_certs_L10.json, verify_proof_certs.py)
verify_proof_certs.py uses no solver: (1) exact dual feasibility with objective N = q_LP; (2) recomputed slacks; (3) exhaustive case analysis of the core events; (4) explicit wheel verified from the definition. Output:
* 1197911979: q_LP = 12 (exact dual), no integer cover with <= 12 masks, 13-prime wheel  =>  q_DP = 13.
* 1173333997 (not half-periodic): q_LP = 21, no integer cover with <= 21 masks, 22-prime wheel  =>  q_DP = 22.

Hand proof for 1197911979 (all numbers checkable from the stored dual): an N=12 cover would give N - q_LP = 0 = sum(mask slack) + sum w_e(cover_e - 1) + sum lambda_p(1 - c_p), all terms >= 0, so every used mask has slack 0 and every event with w_e > 0 (all 30) is covered exactly once. Event 7:3 can only be covered by a tight mask: the prime-7 mask A = {0:3,1:3,2:3,5:3,6:3,7:3} or the prime-11 mask B = {3:1,5:3,6:9,7:3,9:1} (the masks of primes 619 and 9091 have positive slack). Event 8:1 can only be covered by the prime-47 mask C = {1:3,3:1,6:3,8:1} or the prime-11 mask D = {0:3,1:9,2:3,4:1,8:1} (primes 113 and 9091 have positive slack). A with C overlap on 1:3 and 6:3; A with D overlap on 0:3 and 2:3; B with C overlap on 3:1; B with D both use the single allowed mask of prime 11. Every branch violates exact-once or the prime-11 capacity, so no 12-mask cover exists; a 13-prime wheel exists, so q_DP = 13.

Status: these two are the only L = 10 gap classes with a size-independent core; the other 49 have counting obstructions with no short proof. Together with the five L = 6 size-independent classes, 7 of the 59 gap classes analysed at L = 6 and 10 have short certified proofs.


## 12. Audit of the proposed grouped-DP replacement and dominance pruning (grouped_dp.py, test_grouped.py, test_grouped2.py, test_dominance.py)
Repository check: the Wherls repository is this archive with general_L flattened into the top level; the only differences from the L=6 working files are the expected ones (audit_masks.py is the length-general version defaulting to L=6 via WL, ordinary_check.py is the fixed/vectorised version, AUDIT_REPORT.md is an earlier version).
* The grouped DP (one dictionary layer per prime, at most one mask per prime) is CORRECT: it reproduces all 63 stored problems (21 records x unrestricted / tight / relaxed): 63/63 match, 58 witnesses validated, 5 tight-family infeasibilities detected; and the unrestricted q_DP on all 689 L=6 classes (0 mismatches). The document's quoted figures reproduce exactly (5,946 exceptional-choice combinations, largest 1,680, largest state set 31,360).
* The tight and relaxed variants were verified on the 21 records only, not on all 689 classes.
* PERFORMANCE CLAIM, corrected: on the 63 records-problems the grouped DP takes 0.3 s against 6.9 s for the vectorised bitmask DP (about 23x faster), but over all 689 unrestricted problems it took 177 s against about 35 s (about 5x SLOWER), because most classes have few exceptional masks. The benefit is workload-dependent.
* MEMORY: the dictionary DP holds millions of states at L=8 and L=10 and was killed (out of memory) on several classes; any use at larger L needs a state cap or pruning. On the six smallest L=10 gap classes (1.2-2.8 million states, 1.5-3.4 s each) it reproduced the MILP q_DP exactly (1777717777: 11; 7779977799: 11; 1117711177: 12; 1133311333: 12; 1177311773: 12; 1737917379: 12), an additional independent exact confirmation of those L=10 optima.
* DOMINANCE PRUNING IS VACUOUS: it removed 0 of 1,059 masks in the 63 problems. Reason (checked on all 689 L=6 classes: 0 overlapping pairs among 5,249 same-prime pairs; and 400 random L=10 classes: 0 of 2,108): for an exceptional prime every event has a single residue T_{i,e} = A_i + e*10^i (mod p), and a mask is the set of events with a given residue, so distinct masks of the same prime are pairwise DISJOINT; ordinary primes have exactly one mask. Hence M1 contained in M2 never happens within a prime. The recommended optimisation would not help, and the extra forced-event condition for the exact-once variant is moot.
* Recommendation: keep the grouped DP only as an optional second, structurally different exact implementation for cross-validation (with a state cap); do not replace the vectorised DP for the L=6 census.


## 13. Short certified proofs for the L = 10 counting obstructions: zero-half Chvatal-Gomory cuts (general_L/cg_search.py, cg_certs.py, verify_cg_certs.py, cg_certs2.json)
Setting: q_LP exact; a cover with N = ceil(q_LP) masks would satisfy the gap identity N - q_LP = sum(mask slack) + sum w_e(cov_e - 1) + sum lambda_p(1 - c_p) for every optimal dual, so it uses only masks of slack <= N - q_LP in every stored dual, covers each event with w_e > N - q_LP (in some stored dual) exactly once, and uses <= 1 mask per prime. This gives a small 0/1 system. A MILP separation searched for zero-half cuts (half the sum of a few rows with an integrality/parity condition, rounded up); the LP bound after the cuts exceeds N.
* verify_cg_certs.py (no SciPy, exact arithmetic) re-checks for each class: every stored dual is exactly feasible with objective q_LP; the allowed-mask and forced-event sets; each cut's parity and rounding; the stored final dual (bound > N); and an explicit wheel from the definition. Result: 49 certificates VERIFIED.
* q_DP is determined EXACTLY (lower bound by cuts, upper bound by verified wheel) for 44 of the 51 L=10 gap classes (those with eps = 1); the cuts needed (CORRECTED; an earlier version of this line said 42 and 7 without having counted): 46 of the 49 certificates use ONE cut and 3 use two cuts (integral q_LP: 38 with one cut, 2 with two; fractional q_LP: 8 with one cut, 1 with two). (40 classes had integral q_LP, 9 fractional q_LP; the fractional ones need the stored subset of several optimal duals described above.)
* With the two size-independent classes of section 11, 46 of the 51 L=10 gap classes now have complete, short, independently verified proofs.
* NOT proved: the five eps = 2 classes (1113311133, 1117711177, 1137711377, 1171711717, 1333313333). Their first level (N = ceil q_LP) is proved by cuts, but the second level (budget >= 1, no forced events, 51-56 allowed masks, LP value below N) has NO violated zero-half cut at all, so q_DP >= ceil(q_LP) + 2 rests only on the exhaustive search.
* L=6 cross-check (same method, not stored as certificates): 193193 (N=7) and 177177 (N=8) are closed by one cut each; 379379 at N=7 is closed (LP bound 7.5 > 7); 379379 at N=8 is NOT closed by zero-half cuts (bound reaches 8.0, not above 8) - the same budget-1 obstacle. The five L=6 size-independent classes have an LP-infeasible exact-once system (no cut needed).
* Pattern: every first failing level (budget N - q_LP < 1) is either an LP-infeasible exact-once system or closed by one or two zero-half cuts; the levels that resist are the budget >= 1 second levels.
* Caveat: the verifier checks the certificate's internal consistency and the stated gap-identity reduction; it does not re-derive the gap identity itself (standard weak-duality algebra, section 11).


## 14. Negative result: no rank-one cut helps at the second level (general_L/cg_modk.py), and corrections to an external assessment
* For the five eps = 2 classes at their second failing level (N = ceil(q_LP) + 1; 51-56 allowed masks, no forced events), the separation problem for Chvatal-Gomory cuts with multipliers in {0, 1/k, ..., (k-1)/k} was solved TO OPTIMALITY for k = 2, 3, 4, 5, 6 (and 8 for 1113311133): the best violation is exactly 0 in every case, so the LP point survives all such rank-one cuts, although the true restricted integer optimum exceeds the LP value by 1 to 2. (Checked solver status = optimal in each separation, so this is not a time-out artefact; denominators above 8 and higher-rank cuts were not tried.) These five second levels therefore still rest on exhaustive search.
* Corrections to the external assessment of this work: (a) its table column 'classes with positive integrality gap' actually counts eps > 0 (beyond-ceiling); classes with plain q_DP > q_LP are far more numerous (L=7: 1, L=8: 17, L=9: 25, L=10: 344), all from rounding of fractional q_LP; (b) '42 certificates with one cut, seven with two' repeated my earlier uncounted figure: the verified counts are 46 and 3; (c) at L=8 exactly one class (11111111) has s_min = 3, not 'some'. Confirmed claims: all 56 minimal L=10 cores have capacity set exactly {11}; 46 of 51 L=10 gap classes have complete short certified proofs.
