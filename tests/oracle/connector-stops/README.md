# Asymmetric bilateral travel-clearance stops on a slider connector

Issue #1645. A `slider` connector joins a fixed reference point `Base` to `Carriage` along
global X with linear spring stiffness `k₀ = 100` N/mm, asymmetric clearance `[a, b] = [-1.0, 2.0]`
mm, and stop stiffness `k_s = 9900` N/mm (`k₀ + k_s = 10000` N/mm). Three chained
`nonlinear_static` steps (`continues_from`) drive the carriage inside the open clearance, past
the upper stop, and in reversal across the open gap past the lower stop:

1. `BeforeStop` (`F₁ = 150` N `< k₀ b = 200` N): inside clearance,
   `u₁ = F₁ / k₀ = 1.5` mm, ground reaction `R₁ = -150` N.
2. `UpperStop` (`continues_from: "BeforeStop"`, `F₂ = 1200` N `> 200` N): upper stop engaged,
   `u₂ = (F₂ + k_s b) / (k₀ + k_s) = (1200 + 9900 · 2.0) / 10000 = 2.1` mm,
   ground reaction `R₂ = -1200` N.
3. `LowerStop` (`continues_from: "UpperStop"`, `F₃ = -1100` N `< k₀ a = -100` N): reversed past
   lower stop, `u₃ = (F₃ + k_s a) / (k₀ + k_s) = (-1100 + 9900 · (-1.0)) / 10000 = -1.1` mm,
   ground reaction `R₃ = 1100` N.
