# Luna — Lean 4 proofs

Machine-checked statements of the algebraic facts Luna's stack relies on. Core
Lean 4 only — **no Mathlib** — so the development builds in seconds and pulls no
large dependency.

## Build

```sh
cd lean
lake build          # builds the `Luna` library
```

Requires [`elan`](https://github.com/leanprover/elan); the toolchain is pinned in
`lean-toolchain` (`leanprover/lean4:v4.36.0`).

There are **no `sorry`s**. `#print axioms` reports only Lean's own `propext` and
`Quot.sound` (introduced by `omega`/`decide`), never `sorryAx` or
`Classical.choice`.

## What is proved

Each module corresponds to a real source file, and the docstring at the top of
the module says which.

### `Luna/Grid.lean` — occupancy log-odds (`mapping/occupancy.hpp`)

Worked in centi-log-odds: `+0.85 → +85`, `-0.40 → -40`, clamp `[-4,4] → [-400,400]`.

| Theorem | Statement |
|---|---|
| `clamp_bounds` | For `lo ≤ hi`, `clamp lo hi x ∈ [lo, hi]`. |
| `clamp_idem` | `clamp lo hi (clamp lo hi x) = clamp lo hi x`. |
| `clamp_mono` | `x ≤ y → clamp lo hi x ≤ clamp lo hi y`. |
| `occ_bounded` | For every `n`, `n` occupied updates from `0` stay in `[-400, 400]`. |
| `free_bounded` | For every `n`, `n` free updates from `0` stay in `[-400, 400]`. |
| `thresholds_within_clamp` | The `-0.4` / `+0.6` classification thresholds are inside the clamp band. |

This is the formal content of "the map is revisable": no amount of repeated
evidence can push a cell out of the representable range.

### `Luna/Persistence.lean` — Morse persistence filtering (`topology/morse.cpp`)

A critical pair is `(birth, death) : Int × Int`; persistence is `death - birth`.

| Theorem | Statement |
|---|---|
| `persist_nonneg` | `birth ≤ death → 0 ≤ persist (birth, death)`. |
| `filter_sound` | Every pair that survives threshold `τ` has persistence `≥ τ`. |
| `filter_mono` | `τ1 ≤ τ2` → anything surviving `τ2` also survives `τ1` (nested topology). |

### `Luna/Graph.lean` — route selection (`topology/morse.cpp`, `CorridorGraph::route`)

| Theorem | Statement |
|---|---|
| `cheapest_exists` | Any non-empty finite list of `Nat` costs has an element `≤` every element — a cheapest corridor route exists. |
| `PathTo.reach` | A chain of `r`-edges from `s` to `t` implies `Reach r s t`. |

### `Luna/Planner.lean` — corridor abstraction soundness

| Theorem | Statement |
|---|---|
| `corridor_sound` | If every corridor edge lifts to a grid path (`hsound`), then every corridor route lifts to grid reachability. |

`hsound` is the single explicit trust boundary between the abstract corridor
graph and the metric map; everything above it is proved. This is the formal
statement of "planning on the topology graph is planning on the map".

### `Luna/Control.lean` — margin and chance constraint (`planning/planner.hpp`, `control/mpc.hpp`)

Millimetres, `Int`.

| Theorem | Statement |
|---|---|
| `margin_eq` | `0.46 m − 0.353 m = 0.107 m` (the planner's clearance margin). |
| `margin_lt_min_error` | `0.107 < 0.13` — the margin is below the smallest observed tracking error. |
| `margin_lt_max_error` | `0.107 < 0.20`. |
| `acceptance_eq` | `0.353 + 0.02 = 0.373` m (the plan acceptance floor). |
| `graze_when_error_exceeds` | `margin < err → ¬ safe err margin`. |
| `chance_fits` | `0 < usable → bodyHalf + 2σ < halfWidth` (the inflated body fits). |
| `usable_mono_sigma` | More uncertainty only shrinks the usable width. |

The first two record, as arithmetic, why 7 of 48 runs graze a wall: the margin
the planner leaves for tracking error (0.107 m) is smaller than the error the
controller actually has (0.13–0.2 m). The proof does not "fix" it; it states it.
