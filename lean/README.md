# Second-order dissociation closure in Lean

For a repulsive coupling $U>0$ and hopping scale $J>0$, the coefficient of $W^2$ vanishes precisely when the spectral density vanishes almost everywhere on the allowed transfers. The proof starts with the closed-form kernel in §3 and establishes the closure criterion in §4. [Kernel formula](../paper/source/main.tex#L103-L113) · [Closure criterion](../paper/source/main.tex#L126-L136)

For transfer momenta in the half-open zone $[-\pi,\pi)$, write $t_q=2J\cos((K+q)/2)$, $E=\sqrt{U^2+16J^2\cos^2(K/2)}$ and $\Omega=\{q:4t_q^2>E^2\}$. The integral uses Lebesgue measure and the normalization $1/(2\pi)$. For any real $S\in L^1$ on the zone with $S\ge 0$ almost everywhere,

$$
c=\frac{1}{2\pi}\int_{-\pi}^{\pi} S(q)\,\mathcal K_d(q)\,dq=0
\quad\Longleftrightarrow\quad
S(q)=0\ \text{for almost every }q\in\Omega.
$$

| Lean result | Statement |
| --- | --- |
| [`bandFactor_lower`, `kernel_pos_iff`, `kernel_eq_zero_iff`, `kernel_upper`](HubbardPair/Kernel.lean) | $B(q)\ge U^2/E^2>0$. The kernel is strictly positive when $4t_q^2>E^2$ and zero when $4t_q^2\le E^2$. It is continuous and bounded above by $4E/U^2$. |
| [`weighted_integrable`, `coefficient_eq_zero_iff`, `coefficient_pos_iff`](HubbardPair/Closure.lean) | The product $S\mathcal K_d$ is integrable. The coefficient is positive exactly when $\{q\in\Omega:S(q)>0\}$ has positive Lebesgue measure. If $E\ge 4J$, the coefficient vanishes for every density. |
| [`closure_without_pointwise_vanishing`](HubbardPair/Example.lean) | With $J=U=1$ and $K=-\pi/2$, the transfer $q=\pi/2$ is allowed. The even density equal to one at $\pm\pi/2$ and zero elsewhere gives $c=0$. |

The statements cover the paper's even densities and also hold without evenness. They use an ordinary Lebesgue density. A point mass defines a different spectral measure. The scope begins with the explicit formula and ends with the $W^2$ coefficient. The derivation from scattering states, higher-order rates and finite-disorder lifetimes are outside this proof.

## Reproduce the check

From this directory, with the Lean toolchain manager installed, run

```sh
lake exe cache get Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic Mathlib.MeasureTheory.Integral.Bochner.Basic Mathlib.MeasureTheory.Measure.Lebesgue.Basic Mathlib.Tactic.GCongr Mathlib.Tactic.Linarith Mathlib.Tactic.Positivity Mathlib.Tactic.Ring Mathlib.Tactic.FieldSimp Mathlib.Tactic.FunProp
lake build
lake env lean -DwarningAsError=true Audit.lean
```

[Audit.lean](Audit.lean) checks the transitive axiom dependencies of the project declarations against `propext`, `Classical.choice` and `Quot.sound`. The [GitHub workflow](../.github/workflows/lean.yml) also builds the pinned official checker and runs `lean4checker --fresh -v HubbardPair.Example` on the proofs and their imports. Lean 4.24.0 and the mathlib revision are recorded in [lean-toolchain](lean-toolchain) and [lake-manifest.json](lake-manifest.json).
