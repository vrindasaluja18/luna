/-!
# Luna.Persistence — Morse persistence filtering, formalised

`src/topology/morse.cpp` computes, for each critical point, a persistence
`p = h_hi - hc` (height of the maximum minus the height of the saddle at which
its basin merges with a deeper one) and drops critical points whose persistence
is below a threshold — a 2 cm bump in the clearance field is noise, not a room.

We model a critical pair as `(birth, death) : Int × Int` and its persistence as
`death - birth`. The theorems are the ones the filter depends on:

* `persist_nonneg` — persistence is non-negative for an ordered pair;
* `filter_sound`   — every pair that survives a threshold `τ` really has
                     persistence at least `τ` (no noise leaks through);
* `filter_mono`    — lowering the threshold only *adds* pairs (filtering is
                     monotone in `τ`), so the reported topology is nested.
-/

namespace Luna.Persistence

/-- Persistence of a critical pair `(birth, death)`. -/
def persist (p : Int × Int) : Int := p.2 - p.1

theorem persist_nonneg {p : Int × Int} (h : p.1 ≤ p.2) : 0 ≤ persist p := by
  unfold persist; omega

/-- Soundness: anything that survives the threshold has persistence `≥ τ`. -/
theorem filter_sound (τ : Int) (ps : List (Int × Int)) :
    ∀ p, p ∈ ps.filter (fun q => decide (τ ≤ persist q)) → τ ≤ persist p := by
  intro p hp
  rw [List.mem_filter] at hp
  exact of_decide_eq_true hp.2

/-- Monotonicity: if `τ1 ≤ τ2`, every pair that survives `τ2` also survives
    `τ1`. Equivalently, lowering the threshold never removes a feature. -/
theorem filter_mono {τ1 τ2 : Int} (h : τ1 ≤ τ2) (ps : List (Int × Int)) :
    ∀ p, p ∈ ps.filter (fun q => decide (τ2 ≤ persist q)) →
         p ∈ ps.filter (fun q => decide (τ1 ≤ persist q)) := by
  intro p hp
  rw [List.mem_filter] at hp ⊢
  refine ⟨hp.1, ?_⟩
  have h2 : τ2 ≤ persist p := of_decide_eq_true hp.2
  have : τ1 ≤ persist p := by omega
  simpa using this

end Luna.Persistence
