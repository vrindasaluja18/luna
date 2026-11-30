/-!
# Luna.Graph — route selection and reachability

`CorridorGraph::route` in `src/topology/morse.cpp` runs A* over the corridor
graph with edge cost `length / max(0.05, bottleneck)` (a tight doorway is more
expensive than a wide one of the same length). Over a finite corridor graph the
set of candidate routes is finite, so "the planner picks a cheapest route" is a
statement about the minimum of a finite list of non-negative costs.

* `cheapest_exists` — any non-empty finite list of costs has an element that is
                     `≤` every element (a cheapest route exists);
* `Reach` / `PathTo` — reachability and path predicates used to state that a
                     corridor route lifts to the grid (see `Luna.Planner`).
-/

namespace Luna.Graph

/-- A cheapest element exists in any non-empty finite list of `Nat` costs. -/
theorem cheapest_exists (c : List Nat) (h : c ≠ []) :
    ∃ m ∈ c, ∀ x ∈ c, m ≤ x := by
  induction c with
  | nil => contradiction
  | cons a t ih =>
    cases t with
    | nil => exact ⟨a, by simp, by intro x hx; simp at hx; omega⟩
    | cons b t' =>
      obtain ⟨m, hm, hmin⟩ := ih (by simp)
      by_cases hle : a ≤ m
      · refine ⟨a, by simp, ?_⟩
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · omega
        · exact Nat.le_trans hle (hmin x hx)
      · have hlt : m < a := by omega
        refine ⟨m, List.mem_cons_of_mem a hm, ?_⟩
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · omega
        · exact hmin x hx

/-- Reflexive-transitive reachability. -/
inductive Reach {α : Type} (r : α → α → Prop) : α → α → Prop
  | refl (a) : Reach r a a
  | step {a b c} : r a b → Reach r b c → Reach r a c

theorem Reach.trans {α} {r : α → α → Prop} {a b c} :
    Reach r a b → Reach r b c → Reach r a c := by
  intro hab hbc
  induction hab with
  | refl => exact hbc
  | step e _ ih => exact Reach.step e (ih hbc)

/-- `PathTo r s mid t`: the list `mid` is a chain of `r`-edges from `s` to `t`
    (each element names the node *arrived at*). -/
def PathTo {α : Type} (r : α → α → Prop) : α → List α → α → Prop
  | s, [], t => s = t
  | s, x :: xs, t => r s x ∧ PathTo r x xs t

/-- A path implies reachability of its endpoints. -/
theorem PathTo.reach {α} {r : α → α → Prop} {s mid t}
    (hp : PathTo r s mid t) : Reach r s t := by
  induction mid generalizing s with
  | nil => cases hp; exact Reach.refl _
  | cons x xs ih => exact Reach.step hp.1 (ih hp.2)

end Luna.Graph
