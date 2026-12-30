import Std

namespace Shortcut
def T (n : Nat) := if n%2=0 then n/2 else (3*n+1)/2
def gain (n : Nat) := if n%2=0 then 1 else 3
def state : Nat → Nat → Nat
  | 0,n => n
  | k+1,n => state k (T n)
def factor : Nat → Nat → Nat
  | 0,_ => 1
  | k+1,n => factor k (T n) * gain n

theorem triple (n : Nat) :
    n % 8 = 7 ↔ n % 2 = 1 ∧ T n % 2 = 1 ∧ T (T n) % 2 = 1 := by
  simp only [T]
  split <;> split <;> omega

theorem step (n z : Nat) : T (n+2*z)=T n + gain n*z := by
  simp only [T,gain]
  split <;> split <;> omega

theorem lift (k n z : Nat) :
    state k (n+2^k*z) = state k n + factor k n*z := by
  induction k generalizing n z with
  | zero => simp [state,factor]
  | succ k ih =>
    have hm : 2^(k+1)*z = 2*(2^k*z) := by
      rw [Nat.pow_succ,Nat.mul_comm (2^k) 2,Nat.mul_assoc]
    rw [hm,state,step]
    rw [←Nat.mul_assoc (gain n), Nat.mul_comm (gain n) (2^k), Nat.mul_assoc, ih]
    simp [state,factor,Nat.mul_assoc]

theorem odd (k n : Nat) : factor k n % 2 = 1 := by
  induction k generalizing n with
  | zero => rfl
  | succ k ih =>
    rw [factor,Nat.mul_mod,ih]
    unfold gain
    split <;> decide

theorem flip (k n : Nat) :
    state k (n+2^k) % 2 ≠ state k n % 2 := by
  have h := lift k n 1
  simp only [Nat.mul_one] at h
  have h2 := odd k n
  omega

def safe (base : Nat) : Nat → Nat → Bool
  | 0,_ => true
  | k+1,n => (decide (base ≤ n) && decide (n%8 ≠ 7)) && safe base k (T n)
def witness := 18036704979179144096564266446334569840667262971
set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem hit :
    (2 ≤ witness ∧ witness < 2^154) ∧
    safe witness 227 witness = true ∧
    state 227 witness = 14147757621639963985471596756285867968416817537 ∧
    state 227 witness < witness := by decide +kernel

#print axioms triple
#print axioms lift
#print axioms flip
#print axioms hit
end Shortcut
