import Luna.Graph

/-!
# Luna.Planner — the corridor graph is a sound abstraction

The planner routes over the Morse corridor graph instead of the grid because a
corridor route is stable: it only changes when a room or doorway genuinely
appears or disappears. That is only legitimate if every corridor edge is backed
by an actual traversable grid path — a Morse–Smale 1-cell through free space.

`corridor_sound` states exactly this: *given* that each corridor edge connects
grid-reachable nodes (the guarantee the topology extractor is supposed to
provide), every corridor route is a grid-reachable route. The hypothesis
`hsound` is the single trust boundary between the abstract graph and the map;
everything above it is proved.
-/

namespace Luna.Planner

open Luna.Graph

/-- If every corridor edge lifts to grid reachability, then every corridor path
    lifts to grid reachability. -/
theorem corridor_sound {α} {grid corridor : α → α → Prop}
    (hsound : ∀ u v, corridor u v → Reach grid u v)
    {s mid t} (hp : PathTo corridor s mid t) : Reach grid s t := by
  induction mid generalizing s with
  | nil => cases hp; exact Reach.refl _
  | cons x xs ih => exact Reach.trans (hsound s x hp.1) (ih hp.2)

end Luna.Planner
