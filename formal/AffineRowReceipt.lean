/-
  Lean 4 core sketch. Not compiled: no Lean executable was available.
  This isolates acceptance soundness assuming the checker already derived
  premise sums with opposite Boolean values on the claimed domain.
  It does not formalize the Python parser, Gaussian producer or row encoding.
-/
namespace AffineReceipt

def bx : Bool → Bool → Bool
  | false, v => v
  | true, v => !v

def lhs {α : Type} (x : α) : List ((α → Bool) × Bool) → Bool
  | [] => false
  | p :: ps => bx (p.1 x) (lhs x ps)

def rhs {α : Type} : List ((α → Bool) × Bool) → Bool
  | [] => false
  | p :: ps => bx p.2 (rhs ps)

def holds {α : Type} (x : α) : List ((α → Bool) × Bool) → Prop
  | [] => True
  | p :: ps => p.1 x = p.2 ∧ holds x ps

theorem sum_sound {α : Type} (x : α) (ps : List ((α → Bool) × Bool))
    (h : holds x ps) : lhs x ps = rhs ps := by
  induction ps with
  | nil => rfl
  | cons p ps ih =>
    change p.1 x = p.2 ∧ holds x ps at h
    change bx (p.1 x) (lhs x ps) = bx p.2 (rhs ps)
    rw [h.1, ih h.2]

theorem contradiction {α : Type} (ps : List ((α → Bool) × Bool))
    (domain : α → Prop) (check : ∀ x, domain x → lhs x ps ≠ rhs ps) :
    ¬ ∃ x, domain x ∧ holds x ps := by
  intro h
  obtain ⟨x, hx, hs⟩ := h
  exact check x hx (sum_sound x ps hs)

end AffineReceipt
