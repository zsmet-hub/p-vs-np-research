/-- Sketch for Lean 4 core only. NOT compiled or formally verified in the initial run. -/
def bx : Bool → Bool → Bool
  | false, b => b
  | true, b => !b

theorem telescoping (a b c : Bool) : bx (bx a b) (bx b c) = bx a c := by
  cases a <;> cases b <;> cases c <;> rfl

