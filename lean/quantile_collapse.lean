/-
Supporting formalization.
Discrete quantile scoring under left-censoring.

This file states the scoring rule the paper recommends, including the
bin-collapse condition. It is a mathematical claim about counts and
quantile cuts.

Checker: Lean 4, no Mathlib.
Default locked bin count: q = 4, so 1/q = 0.25.

Quantile convention used here: the inverse empirical CDF.
The order statistic for probability j/q is the ceiling of j*n/q.
Under that convention, k/n >= 1/q if and only if the first interior
cut equals the fill. The NHANES tabulations used R type-7 quantiles
as an operational bin count; those counts agreed with this share rule
on the files already checked.
-/

namespace QuantileCollapse

/-- Locked default number of quantile bins. -/
def qDefault : Nat := 4

/--
Collapse condition: the below-LOD count k is large enough that
k/n reaches or exceeds 1/q. Integer form of k * q >= n.
-/
def collapses (k n q : Nat) : Prop :=
  n > 0 ∧ q ≥ 2 ∧ k ≤ n ∧ k * q ≥ n

/--
Identification condition: the below-LOD share is strictly below 1/q.
Integer form of k * q < n.
-/
def identified (k n q : Nat) : Prop :=
  n > 0 ∧ q ≥ 2 ∧ k ≤ n ∧ k * q < n

/--
A filled sample: k observations sit at one fill value F, and the
remaining n - k observations are detected and strictly above F.
This matches CDC public files after LOD/sqrt(2) fill, when every
detected value is above that fill.
-/
structure FilledSample where
  n : Nat
  k : Nat
  fill : Nat
  detected : List Nat
  hn : n > 0
  hk : k + detected.length = n
  hdet : ∀ x, x ∈ detected → fill < x

/--
1-based inverse-CDF index for probability j/q.
j = 0 uses the minimum. Otherwise the index is ceil(j * n / q),
clipped to [1, n].
-/
def quantileIndex (n q j : Nat) : Nat :=
  if n = 0 then 0
  else if j = 0 then 1
  else
    let idx := (j * n + q - 1) / q
    if idx < 1 then 1 else if idx > n then n else idx

/-- Ceiling of n/q for q > 0. -/
def ceilDiv (n q : Nat) : Nat :=
  (n + q - 1) / q

/--
The first interior cut equals the fill when the tied floor covers
the 1/q order statistic.
-/
def firstCutEqualsFill (s : FilledSample) (q : Nat) : Prop :=
  s.k ≥ quantileIndex s.n q 1

/-- Detected values in nondecreasing order. -/
def sortedDetected (s : FilledSample) : List Nat :=
  s.detected.mergeSort (fun a b => decide (a ≤ b))

/-- Filled concentrations: k copies of the fill, then detected values. -/
def filledValues (s : FilledSample) : List Nat :=
  List.replicate s.k s.fill ++ sortedDetected s

/-- 1-based order statistic of the filled sample. -/
def orderStat (s : FilledSample) (idx : Nat) : Nat :=
  (filledValues s).getD (idx - 1) 0

/-- Inverse-CDF cut at probability j/q. -/
def cutValue (s : FilledSample) (q j : Nat) : Nat :=
  orderStat s (quantileIndex s.n q j)

/-- The 0 and 1/q cuts both equal the fill. -/
def zeroAndFirstCutsEqualFill (s : FilledSample) (q : Nat) : Prop :=
  cutValue s q 0 = s.fill ∧ cutValue s q 1 = s.fill

/-- Cuts at 0, 1/q, ..., q/q. -/
def cutList (s : FilledSample) (q : Nat) : List Nat :=
  (List.range (q + 1)).map (fun j => cutValue s q j)

/-- Number of distinct inverse-CDF cuts. -/
def nUniqueCuts (s : FilledSample) (q : Nat) : Nat :=
  (cutList s q).eraseDups.length

/-- Discrete score levels from unique cuts. -/
def nScoreLevels (s : FilledSample) (q : Nat) : Nat :=
  nUniqueCuts s q - 1

/--
A completed below-LOD value stays in the lowest bin when it remains
at or below the fill and the first interior cut lies above the fill.
-/
def inLowestBin (x : Nat) (s : FilledSample) (q : Nat) : Prop :=
  x < cutValue s q 1

/--
Recommended discrete score for one compound.
If the share is below 1/q, assign the q-level quantile score from
the filled concentrations. Below-LOD observations then share the
lowest bin, so the score is known even though the concentration is
not. If the share reaches or exceeds 1/q, the q-level score is not
identified: unique quantile cuts drop the duplicated fill, and the
resulting binning has fewer than q levels.
-/
inductive ScoreStatus where
  | identifiedQLevel
  | collapsedUnidentified
  deriving DecidableEq, Repr

def recommendedStatus (k n q : Nat) : ScoreStatus :=
  if k * q < n then
    ScoreStatus.identifiedQLevel
  else
    ScoreStatus.collapsedUnidentified

/--
Mixture rule: the locked mixture is the sum of compound quantile
scores. The mixture score is identified only when every component
score is identified.
-/
def mixtureIdentified (counts : List Nat) (n q : Nat) : Prop :=
  ∀ k, k ∈ counts → identified k n q

/-!
What a proof assistant is asked to verify

1. `identified_iff_not_collapses`:
   under n > 0, q >= 2, and k <= n, the identification condition
   holds if and only if the collapse condition fails.

2. `collapse_iff_first_cut_equals_fill`:
   for a filled sample and q >= 2, collapses k n q if and only if
   the 0 and 1/q inverse-CDF cuts both equal the fill.

3. `identified_lowest_bin`:
   if identified k n q, every below-LOD observation has the same
   known lowest-bin score. The unknown concentration below the LOD
   does not change that score, provided any completed value stays
   at or below the fill and every detected value stays above the
   fill.

4. `collapse_loses_levels`:
   if collapses k n q, unique inverse-CDF cuts have size at most q,
   so the discrete score has fewer than q levels. The intended
   q-level quantile score is then not identified.

5. `mixture_identified_iff_all_components`:
   the sum of quantile scores is identified if and only if every
   component satisfies identified k n q.

6. `q_eq_four_threshold`:
   with the locked default q = 4, collapse is k * 4 >= n, that is,
   the below-LOD share reaches or exceeds 0.25.

The checker is not asked to verify NHANES estimates, BMI models, or
any software implementation. Rank tie-break and multiple imputation
are supporting contrasts. They are not the locked primary mixture
definition.
-/

theorem identified_iff_not_collapses
    (k n q : Nat) (hn : n > 0) (hq : q ≥ 2) (hk : k ≤ n) :
    identified k n q ↔ ¬ collapses k n q := by
  constructor
  · intro h hc
    exact Nat.not_le_of_gt h.2.2.2 hc.2.2.2
  · intro h
    refine ⟨hn, hq, hk, ?_⟩
    exact Nat.lt_of_not_ge (fun hge => h ⟨hn, hq, hk, hge⟩)

theorem q_eq_four_threshold (k n : Nat) :
    collapses k n 4 ↔ (n > 0 ∧ k ≤ n ∧ k * 4 ≥ n) := by
  constructor
  · intro h
    exact ⟨h.1, h.2.2.1, h.2.2.2⟩
  · intro h
    exact ⟨h.1, by decide, h.2.1, h.2.2⟩

theorem recommendedStatus_identified
    (k n q : Nat) (h : k * q < n) :
    recommendedStatus k n q = ScoreStatus.identifiedQLevel := by
  simp [recommendedStatus, h]

theorem recommendedStatus_collapsed
    (k n q : Nat) (h : ¬ k * q < n) :
    recommendedStatus k n q = ScoreStatus.collapsedUnidentified := by
  simp [recommendedStatus, h]

theorem filledSample_k_le_n (s : FilledSample) : s.k ≤ s.n := by
  have := s.hk
  omega

theorem q_pos_of_ge_two (q : Nat) (hq : q ≥ 2) : 0 < q := by
  omega

theorem ceilDiv_pos (n q : Nat) (hn : n > 0) (hq : q > 0) :
    1 ≤ ceilDiv n q := by
  have hq1 : q ≤ n + q - 1 := by omega
  exact (Nat.le_div_iff_mul_le hq).2 (by simpa using hq1)

theorem ceilDiv_le_n (n q : Nat) (hn : n > 0) (hq : q > 0) :
    ceilDiv n q ≤ n := by
  have hmul : n + q - 1 ≤ n * q := by
    have hle : q - 1 ≤ n * (q - 1) := Nat.le_mul_of_pos_left (q - 1) hn
    have hnq : n * q = n * (q - 1) + n := by
      have : q = (q - 1) + 1 := by omega
      calc
        n * q = n * ((q - 1) + 1) := by rw [← this]
        _ = n * (q - 1) + n * 1 := Nat.mul_add n (q - 1) 1
        _ = n * (q - 1) + n := by simp
    omega
  have hdiv : (n + q - 1) / q ≤ (n * q) / q :=
    Nat.div_le_div_right hmul
  have hcancel : (n * q) / q = n := by
    simpa [Nat.mul_comm] using Nat.mul_div_cancel n hq
  simpa [ceilDiv, hcancel] using hdiv

theorem ceilDiv_mul_ge (n q : Nat) (hn : n > 0) (hq : q > 0) :
    n ≤ ceilDiv n q * q := by
  let m := n + q - 1
  have hdiv : q * (m / q) + m % q = m := Nat.div_add_mod m q
  have hmod : m % q < q := Nat.mod_lt m hq
  have hmodle : m % q ≤ q - 1 := Nat.le_pred_of_lt hmod
  have hm : m = n + (q - 1) := by omega
  have hprod : n ≤ q * (m / q) := by omega
  simpa [ceilDiv, Nat.mul_comm] using hprod

theorem le_ceilDiv_of_mul_ge
    (k n q : Nat) (hq : q > 0) (h : n ≤ k * q) :
    ceilDiv n q ≤ k := by
  have hle : n + q - 1 ≤ k * q + (q - 1) := by omega
  have hdiv : (k * q + (q - 1)) / q = k := by
    have hrew : k * q + (q - 1) = (q - 1) + q * k := by
      simp [Nat.mul_comm, Nat.add_comm]
    rw [hrew, Nat.add_mul_div_left _ _ hq]
    have : (q - 1) / q = 0 := Nat.div_eq_of_lt (Nat.sub_lt hq (by decide))
    simp [this]
  have := Nat.div_le_div_right (c := q) hle
  simpa [ceilDiv, hdiv] using this

theorem mul_ge_iff_le_ceilDiv
    (k n q : Nat) (hn : n > 0) (hq : q > 0) :
    n ≤ k * q ↔ ceilDiv n q ≤ k := by
  constructor
  · exact le_ceilDiv_of_mul_ge k n q hq
  · intro hk
    have hceil := ceilDiv_mul_ge n q hn hq
    have hmul : ceilDiv n q * q ≤ k * q := Nat.mul_le_mul_right q hk
    exact Nat.le_trans hceil hmul

theorem quantileIndex_one
    (n q : Nat) (hn : n > 0) (hq : q ≥ 2) :
    quantileIndex n q 1 = ceilDiv n q := by
  have hq0 : 0 < q := q_pos_of_ge_two q hq
  have hle := ceilDiv_le_n n q hn hq0
  have hn0 : n ≠ 0 := Nat.ne_of_gt hn
  have hqne : q ≠ 0 := Nat.ne_of_gt hq0
  have hnq : ¬ n + q - 1 < q := by omega
  have hnlt : ¬ n < (n + q - 1) / q := Nat.not_lt.mpr hle
  simp [quantileIndex, ceilDiv, hn0, hqne, hnq, hnlt]

theorem filledValues_length (s : FilledSample) :
    (filledValues s).length = s.n := by
  simp [filledValues, sortedDetected, List.length_append,
    List.length_replicate, List.length_mergeSort, s.hk]

theorem filledValues_getD_fill
    (s : FilledSample) (i : Nat) (hi : i < s.k) :
    (filledValues s).getD i 0 = s.fill := by
  have hrep : i < (List.replicate s.k s.fill).length := by
    simpa [List.length_replicate] using hi
  have happ :
      (filledValues s)[i]? = (List.replicate s.k s.fill)[i]? := by
    simpa [filledValues] using
      List.getElem?_append_left
        (l₁ := List.replicate s.k s.fill)
        (l₂ := sortedDetected s) hrep
  have hfill : (List.replicate s.k s.fill)[i]? = some s.fill := by
    simp [hi]
  simp [List.getD, happ, hfill]

theorem sortedDetected_length (s : FilledSample) :
    (sortedDetected s).length = s.detected.length :=
  List.length_mergeSort s.detected

theorem filledValues_getD_gt_fill
    (s : FilledSample) (i : Nat) (hk : s.k ≤ i) (hi : i < s.n) :
    s.fill < (filledValues s).getD i 0 := by
  have hidx : i - s.k < (sortedDetected s).length := by
    have := s.hk
    have := sortedDetected_length s
    omega
  have hrep : (List.replicate s.k s.fill).length ≤ i := by
    simpa [List.length_replicate] using hk
  have happ :
      (filledValues s)[i]? = (sortedDetected s)[i - s.k]? := by
    simpa [filledValues, List.length_replicate] using
      List.getElem?_append_right
        (l₁ := List.replicate s.k s.fill)
        (l₂ := sortedDetected s) hrep
  have hsome :
      (sortedDetected s)[i - s.k]? =
        some ((sortedDetected s)[i - s.k]'hidx) :=
    List.getElem?_eq_getElem hidx
  have hmemSorted :
      (sortedDetected s)[i - s.k]'hidx ∈ sortedDetected s :=
    List.getElem_mem hidx
  have hmem : (sortedDetected s)[i - s.k]'hidx ∈ s.detected :=
    (List.mem_mergeSort).1 hmemSorted
  have hgt := s.hdet _ hmem
  simp [List.getD, happ, hsome]
  exact hgt

theorem orderStat_eq_fill_of_le_k
    (s : FilledSample) (idx : Nat)
    (h1 : 1 ≤ idx) (hk : idx ≤ s.k) :
    orderStat s idx = s.fill := by
  have hi : idx - 1 < s.k := by omega
  simpa [orderStat] using filledValues_getD_fill s (idx - 1) hi

theorem orderStat_gt_fill_of_gt_k
    (s : FilledSample) (idx : Nat)
    (h1 : 1 ≤ idx) (hn : idx ≤ s.n) (hk : s.k < idx) :
    s.fill < orderStat s idx := by
  have hle : s.k ≤ idx - 1 := by omega
  have hi : idx - 1 < s.n := by omega
  simpa [orderStat] using filledValues_getD_gt_fill s (idx - 1) hle hi

theorem first_cut_eq_fill_iff
    (s : FilledSample) (q : Nat) (hq : q ≥ 2) :
    cutValue s q 1 = s.fill ↔ firstCutEqualsFill s q := by
  have hn := s.hn
  have hq0 : 0 < q := q_pos_of_ge_two q hq
  have hidx := quantileIndex_one s.n q hn hq
  have hpos : 1 ≤ quantileIndex s.n q 1 := by
    simpa [hidx] using ceilDiv_pos s.n q hn hq0
  have hle : quantileIndex s.n q 1 ≤ s.n := by
    simpa [hidx] using ceilDiv_le_n s.n q hn hq0
  constructor
  · intro hcut
    by_cases hk : quantileIndex s.n q 1 ≤ s.k
    · exact hk
    · have hgt : s.k < quantileIndex s.n q 1 := Nat.lt_of_not_ge hk
      have hgtfill :=
        orderStat_gt_fill_of_gt_k s (quantileIndex s.n q 1) hpos hle hgt
      have : cutValue s q 1 > s.fill := by
        simpa [cutValue] using hgtfill
      exact (Nat.ne_of_gt this hcut).elim
  · intro hk
    exact orderStat_eq_fill_of_le_k s (quantileIndex s.n q 1) hpos hk

theorem zero_cut_eq_fill_iff
    (s : FilledSample) (q : Nat) :
    cutValue s q 0 = s.fill ↔ 1 ≤ s.k := by
  have hn := s.hn
  have hn0 : s.n ≠ 0 := Nat.ne_of_gt hn
  have hidx : quantileIndex s.n q 0 = 1 := by
    simp [quantileIndex, hn0]
  constructor
  · intro hcut
    by_cases hk : 1 ≤ s.k
    · exact hk
    · have hgt : s.k < 1 := by omega
      have hgtfill := orderStat_gt_fill_of_gt_k s 1 (by decide) hn hgt
      have : cutValue s q 0 > s.fill := by
        simpa [cutValue, hidx] using hgtfill
      exact (Nat.ne_of_gt this hcut).elim
  · intro hk
    simpa [cutValue, hidx] using
      orderStat_eq_fill_of_le_k s 1 (by decide) hk

theorem collapse_iff_share
    (s : FilledSample) (q : Nat) (hq : q ≥ 2) :
    collapses s.k s.n q ↔ s.n ≤ s.k * q := by
  constructor
  · intro h
    exact h.2.2.2
  · intro h
    exact ⟨s.hn, hq, filledSample_k_le_n s, h⟩

theorem collapse_iff_first_cut_equals_fill
    (s : FilledSample) (q : Nat) (hq : q ≥ 2) :
    collapses s.k s.n q ↔ zeroAndFirstCutsEqualFill s q := by
  have hq0 : 0 < q := q_pos_of_ge_two q hq
  have hidx := quantileIndex_one s.n q s.hn hq
  constructor
  · intro hc
    have hshare : s.n ≤ s.k * q := hc.2.2.2
    have hceil : ceilDiv s.n q ≤ s.k :=
      (mul_ge_iff_le_ceilDiv s.k s.n q s.hn hq0).1 hshare
    have hfirst : firstCutEqualsFill s q := by
      simpa [firstCutEqualsFill, hidx] using hceil
    have hk1 : 1 ≤ s.k := by
      have : 1 ≤ ceilDiv s.n q := ceilDiv_pos s.n q s.hn hq0
      exact Nat.le_trans this hceil
    exact ⟨(zero_cut_eq_fill_iff s q).2 hk1,
      (first_cut_eq_fill_iff s q hq).2 hfirst⟩
  · intro hcuts
    have hfirst : firstCutEqualsFill s q :=
      (first_cut_eq_fill_iff s q hq).1 hcuts.2
    have hceil : ceilDiv s.n q ≤ s.k := by
      simpa [firstCutEqualsFill, hidx] using hfirst
    have hshare : s.n ≤ s.k * q :=
      (mul_ge_iff_le_ceilDiv s.k s.n q s.hn hq0).2 hceil
    exact (collapse_iff_share s q hq).2 hshare

theorem identified_lowest_bin
    (s : FilledSample) (q : Nat) (hq : q ≥ 2)
    (hid : identified s.k s.n q) :
    s.fill < cutValue s q 1 ∧
      ∀ x, x ≤ s.fill → inLowestBin x s q := by
  have hq0 : 0 < q := q_pos_of_ge_two q hq
  have hidx := quantileIndex_one s.n q s.hn hq
  have hnot : ¬ s.n ≤ s.k * q := Nat.not_le_of_gt hid.2.2.2
  have hceil : ¬ ceilDiv s.n q ≤ s.k := by
    intro hle
    exact hnot ((mul_ge_iff_le_ceilDiv s.k s.n q s.hn hq0).2 hle)
  have hgt : s.k < quantileIndex s.n q 1 := by
    have : s.k < ceilDiv s.n q := Nat.lt_of_not_ge hceil
    simpa [hidx] using this
  have hpos : 1 ≤ quantileIndex s.n q 1 := by
    simpa [hidx] using ceilDiv_pos s.n q s.hn hq0
  have hle : quantileIndex s.n q 1 ≤ s.n := by
    simpa [hidx] using ceilDiv_le_n s.n q s.hn hq0
  have hcut : s.fill < cutValue s q 1 := by
    simpa [cutValue] using
      orderStat_gt_fill_of_gt_k s (quantileIndex s.n q 1) hpos hle hgt
  refine ⟨hcut, ?_⟩
  intro x hx
  exact Nat.lt_of_le_of_lt hx hcut

theorem length_eraseDups_le : (l : List Nat) → l.eraseDups.length ≤ l.length
  | [] => by simp [List.eraseDups]
  | x :: xs => by
    rw [List.eraseDups_cons]
    simp
    have hfilter :
        (List.filter (fun b => !b == x) xs).length ≤ xs.length :=
      List.length_filter_le _ _
    have ih :=
      length_eraseDups_le (List.filter (fun b => !b == x) xs)
    omega
termination_by l => l.length
decreasing_by
  simp_wf
  exact Nat.lt_succ_of_le (List.length_filter_le _ _)

theorem cutList_length (s : FilledSample) (q : Nat) :
    (cutList s q).length = q + 1 := by
  simp [cutList, List.length_map, List.length_range]

theorem cutList_eq_cons
    (s : FilledSample) (q : Nat) (_hq : q ≥ 2) :
    cutList s q =
      cutValue s q 0 :: cutValue s q 1 ::
        ((List.range (q - 1)).map (fun j => cutValue s q (j + 2))) := by
  have hrange : List.range (q + 1) =
      0 :: 1 :: (List.range (q - 1)).map (fun j => j + 2) := by
    have hq1 : q + 1 = 2 + (q - 1) := by omega
    have h2 : List.range 2 = [0, 1] := by decide
    rw [hq1, List.range_add, h2]
    simp [Nat.add_comm]
  simp [cutList, hrange, List.map_map, Function.comp]

theorem collapse_loses_levels
    (s : FilledSample) (q : Nat) (hq : q ≥ 2)
    (hc : collapses s.k s.n q) :
    nUniqueCuts s q ≤ q ∧ nScoreLevels s q < q := by
  have hcuts := (collapse_iff_first_cut_equals_fill s q hq).1 hc
  have hdup : cutValue s q 0 = cutValue s q 1 := by
    simp [hcuts.1, hcuts.2]
  have hform := cutList_eq_cons s q hq
  let rest :=
    (List.range (q - 1)).map (fun j => cutValue s q (j + 2))
  have hlist :
      cutList s q = cutValue s q 0 :: cutValue s q 1 :: rest := by
    simpa [rest] using hform
  have herase :
      (cutList s q).eraseDups =
        cutValue s q 0 ::
          (List.filter (fun b => !(b == cutValue s q 0))
            (cutValue s q 1 :: rest)).eraseDups := by
    simp [hlist, List.eraseDups_cons]
  have hfilter :
      List.filter (fun b => !(b == cutValue s q 0))
        (cutValue s q 1 :: rest) =
      List.filter (fun b => !(b == cutValue s q 0)) rest := by
    simp [hdup]
  have hrest : rest.length = q - 1 := by
    simp [rest, List.length_map, List.length_range]
  have herase_len :
      ((List.filter (fun b => !(b == cutValue s q 0)) rest).eraseDups).length
        ≤ q - 1 := by
    have h1 :=
      length_eraseDups_le
        (List.filter (fun b => !(b == cutValue s q 0)) rest)
    have h2 :
        (List.filter (fun b => !(b == cutValue s q 0)) rest).length ≤
          rest.length :=
      List.length_filter_le _ _
    omega
  have huniq : nUniqueCuts s q ≤ q := by
    have hlenEq :
        (cutList s q).eraseDups.length =
          ((List.filter (fun b => !(b == cutValue s q 0)) rest).eraseDups).length
            + 1 := by
      simp [herase, hfilter]
    simp [nUniqueCuts, hlenEq]
    omega
  have hlevels : nScoreLevels s q < q := by
    simp [nScoreLevels]
    omega
  exact ⟨huniq, hlevels⟩

theorem mixture_identified_iff_all_components
    (counts : List Nat) (n q : Nat) :
    mixtureIdentified counts n q ↔
      ∀ k, k ∈ counts → identified k n q :=
  Iff.rfl

theorem mixture_identified_iff_no_component_collapses
    (counts : List Nat) (n q : Nat)
    (hn : n > 0) (hq : q ≥ 2)
    (hk : ∀ k, k ∈ counts → k ≤ n) :
    mixtureIdentified counts n q ↔
      ∀ k, k ∈ counts → ¬ collapses k n q := by
  constructor
  · intro h k hkmem
    have hid := h k hkmem
    exact (identified_iff_not_collapses k n q hn hq (hk k hkmem)).1 hid
  · intro h k hkmem
    exact (identified_iff_not_collapses k n q hn hq (hk k hkmem)).2
      (h k hkmem)

end QuantileCollapse

