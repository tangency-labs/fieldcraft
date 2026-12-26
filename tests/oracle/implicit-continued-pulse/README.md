# A pulse that ends between two implicit dynamic steps, and a release from a displaced start

One node with a point mass m = 4 on a spring k = 400, free along X, so ω₀ = √(k/m) = 10 rad/s.

- **Pulse:** step `Pulse` applies F₀ = 1 from rest for t₁ = 0.2 s. Step `After` continues from its end
  displacement and velocity without the force, so its acceleration jumps to −ω₀² u at its start. The
  closed form (Chopra, *Dynamics of Structures*, §4.7) for t ≥ t₁ is
  u(t) = (F₀/k) [cos ω₀(t − t₁) − cos ω₀t].
- **Release:** step `Release` starts at rest from u₀ = 0.01 (`initial_displacements`):
  u(t) = u₀ cos ω₀t (§2.1).

Every step takes Newmark's average acceleration in increments of h = 0.0001 s. The tolerance of 10⁻⁶
follows from the method's second-order error. Its recurrence for this one oscillator, worked out
apart from the solver, differs from the closed form by

| Quantity | Closed form | h = 0.001 s | h = 0.0001 s |
|---|---|---|---|
| displacement u_x at t = 0.3 s, 0.1 s into the continued step | 0.0038257370062 | 2.3 × 10⁻⁶ | 2.3 × 10⁻⁸ |
| velocity v_x at t = 0.3 s, 0.1 s into the continued step | -0.0175087744187 | 4.2 × 10⁻⁵ | 4.2 × 10⁻⁷ |
| displacement u_x at t = 0.5 s, 0.3 s into the continued step | -0.0031841367052 | 3.4 × 10⁻⁵ | 3.4 × 10⁻⁷ |
| velocity v_x at t = 0.5 s, 0.3 s into the continued step | -0.0275011070681 | 3.3 × 10⁻⁵ | 3.3 × 10⁻⁷ |
| displacement u_x 0.3 s after a release from u₀ = 0.01 | -0.0098999249660 | 3.6 × 10⁻⁶ | 3.6 × 10⁻⁸ |

relative: a tenth of the increment gives a hundredth of the error. A continued step that lost the
end velocity, or kept the pulse's acceleration, would miss by far more.
