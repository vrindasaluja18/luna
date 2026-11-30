/-!
# Luna.Grid — occupancy log-odds, formalised

Luna's map (`include/luna/mapping/occupancy.hpp`) stores each cell as
log-odds and clamps the accumulated value to `[clamp_min, clamp_max]`
(default `[-4.0, 4.0]`). Sensor updates add `occupied_delta = +0.85` or
`free_delta = -0.40`. The clamp is what makes the map *revisable*: without it a
wall observed a thousand times becomes infinitely certain and can never be
revised, so a dynamic obstacle would be baked in forever.

We work in centi-log-odds (`Int`), so `+0.85 → +85`, `-0.40 → -40`,
`[-4.0, 4.0] → [-400, 400]`.

These are the properties the C++ relies on implicitly:

* `clamp_bounds`   — an update can never leave the representable range;
* `clamp_idem`     — clamping twice is clamping once (updates are stable);
* `clamp_mono`     — more evidence never moves the value the wrong way;
* `occ_bounded` / `free_bounded` — *any* number of repeated updates stays in range.
-/

namespace Luna.Grid

/-- Clamp `x` into the closed interval `[lo, hi]`. -/
def clamp (lo hi x : Int) : Int := min hi (max lo x)

theorem clamp_bounds {lo hi x : Int} (h : lo ≤ hi) :
    lo ≤ clamp lo hi x ∧ clamp lo hi x ≤ hi := by
  unfold clamp; constructor <;> omega

theorem clamp_of_mem {lo hi x : Int} (hlo : lo ≤ x) (hhi : x ≤ hi) :
    clamp lo hi x = x := by
  unfold clamp; omega

/-- Clamping is idempotent: a value already in range is unchanged, and a
    second update cannot move it further. -/
theorem clamp_idem {lo hi x : Int} (h : lo ≤ hi) :
    clamp lo hi (clamp lo hi x) = clamp lo hi x := by
  rw [clamp_of_mem (clamp_bounds h).1 (clamp_bounds h).2]

/-- The clamp is monotone in the accumulated value: more evidence cannot move
    the belief the wrong way. -/
theorem clamp_mono {lo hi x y : Int} (h : lo ≤ hi) (hxy : x ≤ y) :
    clamp lo hi x ≤ clamp lo hi y := by
  unfold clamp; omega

/-- `n`-fold iteration of a state update. -/
def iter (f : Int → Int) : Nat → Int → Int
  | 0, x => x
  | n + 1, x => f (iter f n x)

theorem iter_bounds (f : Int → Int)
    (hf : ∀ x, -400 ≤ x → x ≤ 400 → -400 ≤ f x ∧ f x ≤ 400) :
    ∀ n, -400 ≤ iter f n 0 ∧ iter f n 0 ≤ 400 := by
  intro n; induction n with
  | zero => simp [iter]
  | succ k ih => exact hf _ ih.1 ih.2

/-- One occupied observation: `+0.85` log-odds, then clamp to `[-4, 4]`. -/
def occStep (l : Int) : Int := clamp (-400) 400 (l + 85)

/-- One free observation: `-0.40` log-odds, then clamp to `[-4, 4]`. -/
def freeStep (l : Int) : Int := clamp (-400) 400 (l - 40)

/-- Repeated *occupied* evidence stays inside the clamp band, for any count.
    This is why a wall observed a thousand times is still revisable. -/
theorem occ_bounded : ∀ n, -400 ≤ iter occStep n 0 ∧ iter occStep n 0 ≤ 400 :=
  iter_bounds occStep (fun x _ _ => clamp_bounds (by omega) (x := x + 85))

/-- Repeated *free* evidence stays inside the clamp band, for any count. -/
theorem free_bounded : ∀ n, -400 ≤ iter freeStep n 0 ∧ iter freeStep n 0 ≤ 400 :=
  iter_bounds freeStep (fun x _ _ => clamp_bounds (by omega) (x := x - 40))

/-- The classification thresholds (`free = -0.4`, `occupied = +0.6`) lie inside
    the clamp band, so a cell can always be driven across either threshold. -/
theorem thresholds_within_clamp : (-400 : Int) ≤ -40 ∧ (60 : Int) ≤ 400 := by omega

end Luna.Grid
