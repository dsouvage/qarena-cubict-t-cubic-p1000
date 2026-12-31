/- Algebra for QArena t-cubic-p1000.  No external modules are needed.
   The stabilizer census and the physics reduction remain
   external to this file. -/
namespace Cubic

-- Use this separately on the two rational coefficients in Q(sqrt(2)),
-- after multiplying by common denominators. c is choose(n,2).
theorem triangular (b0 b1 b2 n c : Int)
    (p0 : b0 = 0) (p1 : b1 - n*b0 = 0)
    (p2 : b2 - (n-1)*b1 + c*b0 = 0) :
    b0 = 0 ∧ b1 = 0 ∧ b2 = 0 := by
  subst b0
  simp only [Int.mul_zero, Int.sub_zero] at p1
  subst b1
  simp_all

-- Simplex labels 1 through 15 are all nonzero and distinct. The syndrome
-- of a pair vanishes exactly for repeated labels.
theorem xorZero (x y : Nat) : x ^^^ y = 0 ↔ x = y := by
  constructor
  · intro h
    have hh := congrArg (fun (a : Nat) => a ^^^ y) h
    simpa only [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero, Nat.zero_xor] using hh
  · intro h
    rw [h, Nat.xor_self]

theorem everyDistinctPairRejected (x y : Nat) (hne : x ≠ y) :
    x ^^^ y ≠ 0 := by
  intro h
  exact hne ((xorZero x y).mp h)

theorem tripleSyndrome (x y z : Nat) :
    (x ^^^ y) ^^^ z = 0 ↔ x ^^^ y = z := xorZero _ _

theorem thirdDistinct (x y : Nat) (hx : x ≠ 0) (hy : y ≠ 0) (hne : x ≠ y) :
    x ^^^ y ≠ 0 ∧ x ^^^ y ≠ x ∧ x ^^^ y ≠ y := by
  refine ⟨everyDistinctPairRejected x y hne, ?_, ?_⟩
  · intro h
    have hh := congrArg (fun a : Nat => x ^^^ a) h
    simp only [← Nat.xor_assoc, Nat.xor_self, Nat.zero_xor] at hh
    exact hy hh
  · intro h
    have hh := congrArg (fun a : Nat => a ^^^ y) h
    simp only [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero] at hh
    exact hx hh

theorem countTriples : (15*14/2 : Nat) / 3 = 35 := by decide +kernel

-- Signed gap 32768 B = 1 + 15 z^8 - z^15 - 15 z^7, z=1-2p.
theorem constantTerm : (1 + 15 : Int) - 1 - 15 = 0 := by decide +kernel
theorem linearTerm :
    (-2 : Int) * (15*8 - 15 - 15*7) = 0 := by decide +kernel
theorem quadraticTerm :
    (4 : Int) * (15*28 - 105 - 15*21) = 0 := by decide +kernel
theorem cubicTerm :
    (-8 : Int) * (15*56 - 455 - 15*35) = 32*35 := by decide +kernel
theorem cleanAcceptance : (1+15 : Nat) * 1024 = 16384 := by decide +kernel

-- The diagnostics at p=1/1000 have z=499/500.
def acceptNum := 500^8 + 15*499^8
theorem exactAcceptance :
    acceptNum * 0xa968163f0a57b40000000 =
    0x29b8867807234374063 * (16384*500^8) := by decide +kernel

def minusNum := 499^15 + 15*499^7*500^8
theorem exactError :
    (acceptNum*500^7 - minusNum) * 0xb0b1c8b32d9a28590ecc9b05bf705dd8000 =
    0x68115d614c5502ff4d0c567cc0605 * (2*acceptNum*500^7) := by decide +kernel

end Cubic
