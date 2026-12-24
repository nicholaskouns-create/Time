(* Entropy per tick of the Quantum Clock's click channel.  Coq standard library only.
   The algebra behind every bound on the Fano factor F.  Run: coqc ClickEntropy.v
   e = exp(-sigma) is the ratio of reverse to forward recovery rates; x = 8 c^2 / g^2.
   With A = (1+e)^2 and b = 10e - 1 - e^2:
     F(x) = coth(sigma/2) * (x^2 + b x + A^2) / (A + x)^2.                               *)
Require Import Reals Lra Psatz.
Open Scope R_scope.

Definition AA (e : R) := (1 + e) ^ 2.
Definition BB (e : R) := 10 * e - 1 - e ^ 2.

(* The best coupling is x = A, that is 8 c^2 = g^2 (1+e)^2, and there
   F = coth(sigma/2) (1 + 14 e + e^2) / (4 (1+e)^2).                                       *)
Theorem optimum_certificate : forall e x : R,
  4 * AA e * (x ^ 2 + BB e * x + AA e ^ 2) - (2 * AA e + BB e) * (AA e + x) ^ 2
  = 3 * (1 - e) ^ 2 * (x - AA e) ^ 2.
Proof. intros; unfold AA, BB; ring. Qed.

Theorem optimum_is_minimum : forall e x : R,
  0 <= 4 * AA e * (x ^ 2 + BB e * x + AA e ^ 2) - (2 * AA e + BB e) * (AA e + x) ^ 2.
Proof. intros; rewrite optimum_certificate. apply Rmult_le_pos; [apply Rmult_le_pos; [lra | apply pow2_ge_0] | apply pow2_ge_0]. Qed.

Theorem minimum_value : forall e : R, 2 * AA e + BB e = 1 + 14 * e + e ^ 2.
Proof. intros; unfold AA, BB; ring. Qed.

(* No reverse jumps (e = 0): the earlier result, F >= 1/4 at g^2 = 8 c^2.                *)
Theorem resonant_quarter : forall x : R, 3 * (x + 8) ^ 2 - 96 * x = 3 * (x - 8) ^ 2.
Proof. intros; ring. Qed.

(* Detuning Delta, u = 4 Delta^2, F(u) = 1 - 8 c^2 (3 g^2 - u) / (g^2 + 8 c^2 + u)^2.       *)
Theorem detuned_upper : forall g c u : R,
  (g^2 + 8*c^2 + u)^2 - 16 * (g^2 + 2*c^2) * (u - 3*g^2) = (u - 7*g^2 - 8*c^2)^2.
Proof. intros; ring. Qed.

Theorem detuned_lower : forall g c u : R,
  3 * (g^2 + 8*c^2 + u)^2 - 32 * c^2 * (3*g^2 - u)
  = 3 * (g^2 - 8*c^2)^2 + u * (3*u + 6*(g^2 + 8*c^2) + 32*c^2).
Proof. intros; ring. Qed.

Theorem detuned_lower_nonneg : forall g c u : R, 0 <= u ->
  0 <= 3 * (g^2 + 8*c^2 + u)^2 - 32 * c^2 * (3*g^2 - u).
Proof. intros g c u H; rewrite detuned_lower. pose proof (pow2_ge_0 g); pose proof (pow2_ge_0 c). apply Rplus_le_le_0_compat; [apply Rmult_le_pos; [lra | apply pow2_ge_0] | apply Rmult_le_pos; lra]. Qed.

Print Assumptions optimum_is_minimum.
