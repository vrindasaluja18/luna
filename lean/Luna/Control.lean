/-!
# Luna.Control — the clearance margin and the MPC chance constraint

Two numbers decide whether Luna's "collision-free" claim is honest.

## Planner margin (`include/luna/app/navigation.hpp`)

The navigation defaults set `min_clearance = 0.46` m and the planner spends it
against the body's half-diagonal `0.353` m, leaving a margin of
`0.46 − 0.353 = 0.107` m for tracking error. The measured world-frame error is
`0.13–0.2` m — *larger* than the margin — which is exactly why 7 of 48 runs graze
a wall. `margin_lt_min_error` records that the margin is below the smallest
observed error.

The acceptance floor is `body_half_diagonal + body_margin = 0.353 + 0.02 = 0.373`
m: below that the controller safe-stops and the plan is not drivable.

## Chance constraint (`include/luna/control/mpc.hpp`)

The controller inflates the corridor by `k_sigma = 2` standard deviations of
lateral uncertainty and drives only if the remaining half-width is positive:

    usable = W/2 − (body_half_width + 2·σ)

`chance_fits` says a positive `usable` means the inflated body fits;
`usable_mono_sigma` says growing uncertainty only shrinks the usable width
(graceful degradation, never a jump).

All quantities are in millimetres (`Int`), which is exact for these figures.
-/

namespace Luna.Control

/-- Body half-diagonal, mm (`planner.hpp`, `mpc.hpp`: 0.353 m). -/
abbrev halfDiag : Int := 353

/-- Navigation `min_clearance`, mm (`navigation.hpp`: 0.46 m). -/
abbrev navMinClearance : Int := 460

/-- Controller stop slack, mm (`body_margin`: 0.02 m). -/
abbrev bodyMargin : Int := 20

/-- The planner's clearance margin: `min_clearance − half_diagonal = 107` mm. -/
theorem margin_eq : navMinClearance - halfDiag = 107 := by decide

/-- The margin is smaller than the smallest observed tracking error (0.13 m),
    so a graze is possible — the 7/48 result is consistent, not a bug. -/
theorem margin_lt_min_error : navMinClearance - halfDiag < 130 := by decide

/-- The margin is also below the largest observed error (0.2 m). -/
theorem margin_lt_max_error : navMinClearance - halfDiag < 200 := by decide

/-- The plan acceptance floor: `half_diagonal + body_margin = 373` mm. -/
theorem acceptance_eq : halfDiag + bodyMargin = 373 := by decide

/-- `safe err margin` holds when the tracking error is within the margin. -/
def safe (err margin : Int) : Prop := err ≤ margin

/-- If the error exceeds the margin, the plan is not safe — the body can reach
    the wall. (Contrapositive of the definition; the 7/48 graze case.) -/
theorem graze_when_error_exceeds (err margin : Int) (h : margin < err) :
    ¬ safe err margin := by
  unfold safe; omega

/-- Usable half-width after the body and `k_sigma = 2` σ of uncertainty. -/
def usable (halfWidth bodyHalf sigma : Int) : Int := halfWidth - (bodyHalf + 2 * sigma)

/-- A positive usable width means the inflated body fits the corridor. -/
theorem chance_fits {halfWidth bodyHalf sigma : Int}
    (h : 0 < usable halfWidth bodyHalf sigma) :
    bodyHalf + 2 * sigma < halfWidth := by
  unfold usable at h; omega

/-- More uncertainty only shrinks the usable width (graceful degradation). -/
theorem usable_mono_sigma {halfWidth bodyHalf s1 s2 : Int} (h : s1 ≤ s2) :
    usable halfWidth bodyHalf s2 ≤ usable halfWidth bodyHalf s1 := by
  unfold usable; omega

end Luna.Control
