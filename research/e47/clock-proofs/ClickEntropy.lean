/- Entropy per tick of the Quantum Clock's click channel.  Lean 4 core (4.22 or later), no Mathlib.
   The same identities as ClickEntropy.v, proved by `grind`.  Each is an identity of polynomials
   with integer coefficients, so it holds in every commutative ring, the real numbers included.
   e = exp(-sigma), x = 8c²/γ², A = (1+e)², b = 10e - 1 - e². -/

theorem optimum_certificate (e x : Int) :
    4*(1+e)^2*(x^2 + (10*e-1-e^2)*x + ((1+e)^2)^2) - (2*(1+e)^2 + (10*e-1-e^2))*((1+e)^2 + x)^2
      = 3*(1-e)^2*(x-(1+e)^2)^2 := by grind

theorem minimum_value (e : Int) : 2*(1+e)^2 + (10*e-1-e^2) = 1 + 14*e + e^2 := by grind

theorem resonant_quarter (x : Int) : 3*(x+8)^2 - 96*x = 3*(x-8)^2 := by grind

theorem detuned_upper (g c u : Int) :
    (g^2+8*c^2+u)^2 - 16*(g^2+2*c^2)*(u-3*g^2) = (u-7*g^2-8*c^2)^2 := by grind

theorem detuned_lower (g c u : Int) :
    3*(g^2+8*c^2+u)^2 - 32*c^2*(3*g^2-u) = 3*(g^2-8*c^2)^2 + u*(3*u + 6*(g^2+8*c^2) + 32*c^2) := by grind

#print axioms optimum_certificate
#print axioms detuned_lower
