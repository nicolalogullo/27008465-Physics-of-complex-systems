# Part 3 - The quantum kicked top and the Loschmidt echo

## 0. What this section adds

The kicked rotor showed one quantum signature of chaos: **dynamical localization**.
The kicked top adds the second and most direct one: **sensitivity to the past**.
The Loschmidt echo (fidelity) measures how fast a quantum system *forgets*
a tiny change in its own dynamics, and in the chaotic regime that rate of
forgetting is governed by the *classical* Lyapunov exponent. The top is also
finite-dimensional by construction, so every numerical worry of the rotor
(basis truncation, wrap-around, "is N big enough?") disappears.

## 1. The model

A spin $j$ with angular momentum operators $J_x, J_y, J_z$ ($\hbar = 1$),
kicked once per period with the *twist-rotate* Floquet operator

$$U = e^{-i\kappa J_z^2/2j}   e^{-i\beta J_x}.$$

The rotation $e^{-i\beta J_x}$ is exact and harmless; all the interest lives in
the quadratic twist $e^{-i\kappa J_z^2/2j}$, which rotates the spin about $z$
by an angle proportional to its own $z$-component. The Hilbert space is
$2j+1$ dimensional: the top is a *finite* quantum system.

### 1.1 The Hamiltonian, term by term

$U$ is the one-period propagator of an explicitly *time-periodic* Hamiltonian
(a Floquet problem, exactly like the rotor). Splitting the period into a
kick phase and a free phase, the Hamiltonian is

$$H(t) = H_{\rm kick}(t) + H_{\rm rot} = \frac{\kappa}{2j} J_z^2
\sum_n \delta(t - nT) + \beta J_x ,$$

and the exact one-period evolution is the product of the two exponentials
above (this is why the code can be exact: each factor is diagonal in *some*
basis). Now read each term.

**The twist $H_{\rm kick} = (\kappa/2j) J_z^2$ - the only nonlinear piece.**
$J_z^2$ is quadratic in the angular momentum: the spin interacts with
*itself*. Its role is clearest in the classical limit, where $J_z \to j z$
and $H_{\rm kick} \to \kappa j z^2/2$. Hamilton's equation for the azimuth is
$\dot\phi = \partial H/\partial J_z = \kappa z$: components at different
heights rotate about $z$ at *different* rates, a shear of the sphere. This
shear is what stretches neighboring trajectories; it is the
chaos-generating term, the analogue of the rotor's kick $K \cos x$ and of
the pendulum's nonlinearity. The normalization by $2j$ keeps the kick
strength finite as $j \to \infty$: without it the model would have no
classical limit.

**The rotation $H_{\rm rot} = \beta J_x$ - the mixer.** A perfectly linear
term: uniform precession about the $x$ axis with angular velocity $\beta$.
Alone it is trivially integrable (every state just precesses). Its job is to
move the sheared bands out of alignment between kicks: it rotates the
stored $z$-profile relative to the twist axis, so that the next kick shears
along a *different* slicing of the sphere.

**Why the combination is chaotic.** Each term alone is integrable: with
$\kappa = 0$ the operator is a single rotation and $J_x$ is conserved; with
$\beta = 0$ the operator is a function of $J_z$ and $J_z$ is conserved.
Chaos requires *both*, because they do not commute,

$$[J_x, J_z^2] = J_x J_z^2 - J_z^2 J_x \ne 0 ,$$

so the two exponentials cannot be merged, and over many periods the spin is
sheared along a direction that is itself rotating - the stretch-and-fold
mechanism of the standard map, replayed on a sphere. This non-commutativity
is also why the split-step algorithm of section 3 is not an approximation
but an *exact factorization*: each factor is applied in the basis where it
is diagonal, and the only error left is floating-point round-off.

**Effective Planck constant.** The commutator $[J_x, J_z]/j$ is $O(1/j)$, so

$$\hbar_{\rm eff} = 1/j \to 0    \text{as}    j \to \infty,$$

and this is the sense in which the classical limit is taken. Large spin =
small quantum of action, exactly like large $N$ or small $\hbar$ in the rotor.

## 2. The classical limit: a map on the sphere

For $j \to \infty$ the spin behaves as a classical angular momentum vector of
length $j$; scaled to a unit vector $v = (x, y, z)$ on the Bloch sphere, one
period of $U$ is the map

1. **twist**: rotation about $z$ by the angle $\kappa z$ (a *shear* in the
   azimuth $\phi$: $\phi \to \phi + \kappa z$, $z$ unchanged);
2. **rotate**: rotation about $x$ by the fixed angle $\beta$.

This is a two-degree-of-freedom-like map compressed onto the sphere, and it
shows the full KAM phenomenology you know from the standard map: for small
$\kappa$ the sphere is covered by invariant curves and island chains; as
$\kappa$ grows the chaotic layers merge into a connected sea. The phase
portrait is drawn with `sphere.dat` (many trajectories, one point per kick,
plotted on the sphere), and the Lyapunov exponent of a single trajectory with
`lyap.dat`. Measured with this code ($\beta = \pi/2$):

| $\kappa$ | $\lambda$ at $(\theta_0,\phi_0) = (1.1, 0.7)$ | regime |
|---|---|---|
| 0.2 - 1.0 | $\approx 0.001$ | regular (invariant curves block) |
| 3.0 | $\approx 0.3$ | chaotic |
| 6.0 | 0.988 | fully chaotic |

(The $\kappa = 3$ value drifts from 0.29 to 0.33 as the run lengthens from
$6 000$ to $20 000$ kicks: the trajectory visits sticky regions, and
finite-time Lyapunov exponents converge slowly - a good thing to discuss
when students complain their value "does not match the book".)

Same lesson as the rotor's $K_c$: chaos does not switch on suddenly; the
*transport* does.

## 3. The quantum side: coherent states and exact evolution

The natural initial states are **spin coherent states** $|\theta, \phi\rangle$:
minimum-uncertainty wave packets pointing in the direction $(\theta, \phi)$,
the closest quantum object to a classical point on the sphere. Their $|m\rangle$
coefficients are binomial,

$$|c_m|^2 \propto {2j \choose j+m} \cos^{2(j+m)}\frac{\theta}{2} 
\sin^{2(j-m)}\frac{\theta}{2},$$

with $\langle J_z \rangle = j\cos\theta$ (the code checks this at startup)
and quantum noise $\Delta J_\perp \sim \sqrt{j/2}$: a coherent state is a
classical point *smeared over an angular scale $1/\sqrt{j}$*.

The evolution is again a split-step product of exact unitary factors:

- the twist is diagonal in $|m\rangle$ (phases $e^{-i\kappa m^2/2j}$);
- the rotation $e^{-i\beta J_x}$ is applied through the eigendecomposition of
  $J_x$. In the $|m\rangle$ basis $J_x$ is a real symmetric tridiagonal matrix
  ($\langle m|J_x|m-1 \rangle = \frac{1}{2}\sqrt{(j+m)(j-m+1)}$), so one
  Jacobi diagonalization at startup gives $J_x = V \Lambda V^T$ and

$$e^{-i\beta J_x} = V  e^{-i\beta\Lambda}  V^T,$$

  which is unitary to machine precision. Each kick is two $O(N^2)$ matrix
  vector products, and the norm is conserved exactly (printed self-check).

Everything the students learned with the rotor's DFT transfers: split the
operator where each factor is diagonal, never form the full exponential as a
Taylor series, trust nothing without a unitarity check.

## 4. The Loschmidt echo (fidelity)

The centerpiece of this section. Perturb the dynamics slightly, say
$\beta \to \beta + \delta\beta$ (a rotation slightly off target), and ask:
how fast does the *same initial state* evolve into an orthogonal fate under
the two dynamics? Define

$$F(n) = | \langle \psi_0 |   \tilde U^{\dagger n} U^n   | \psi_0 \rangle |^2 .$$

$U$ is the true evolution, $\tilde U$ the perturbed one. $F(0) = 1$ always;
$F(n)$ measures how much of the amplitude survives the round trip "forward
with $U$, backward with $\tilde U$". This is precisely what a spin-echo or
gradient-field experiment measures: Peres proposed it in 1984 as *the*
quantum signature of chaos, and trapped-ion experiments have measured it
directly. In the code it costs just two state evolutions per kick: evolve
$|\psi_0\rangle$ with $U$ and with $\tilde U$ and take the overlap.

### 4.1 What F(n) does - the three regimes

All statements below were verified with this code at $j = 200$,
$\beta = \pi/2$, coherent state at $(\theta_0, \phi_0) = (1.1, 0.7)$.

**(a) Regular dynamics: steep, accelerating collapse.**
For $\kappa = 0.2$ ($\lambda \approx 0$) the coherent state keeps its shape
and the perturbation dephases it coherently. The textbook expectation
(Peres) is a *Gaussian* $F(n) \sim e^{-\sigma^2 n^2}$: an accelerating
collapse, initially slower than any exponential, then faster. Measured at
$j=200$, $\delta\beta = 0.005$: $F$ crosses 0.5 at $n = 25$, 0.1 at $n = 45$,
and $10/(2j+1)$ at $n = 57$ - with revivals visible in long runs.

**(b) Chaotic dynamics: slower, roughly exponential descent.**
For $\kappa = 3$ the decay is slower but steadier: $F$ crosses 0.5 at
$n = 29$, 0.1 at $n = 91$, and $10/(2j+1)$ at $n = 110$ (same $\delta\beta$).
Fitting $\ln F$ over the window $0.3 > F > 10/(2j+1)$ gives rates that grow
with the perturbation strength: $0.011, 0.021, 0.056$ per kick at
$\delta\beta = 0.0025, 0.005, 0.01$ (Fermi-golden-rule scaling). Be honest
with students here: the local rate is *not* perfectly constant over the
whole descent - the early transient is slower and the tail accelerates
toward the floor - so "exponential vs Gaussian" is a statement about *local
rates in well-chosen windows*, and the window-dependence is itself part of
the exercise (the same lesson as the localization-length fit in Part 2).
What is robust: the chaotic rate grows smoothly with $\delta\beta$ and
never shows the coherent revivals of the regular case.

**(c) Any dynamics, strong perturbation: the floor.**
Once $\delta\beta$ is large enough that $j \delta\beta \gg 1$ (the angular
error exceeds the quantum resolution $1/j$), the two evolutions decorrelate
completely and the overlap of two *random* vectors remains:

$$F_{\rm floor} \approx \frac{C}{2j+1},    C \sim 5-10 .$$

Measured: mean echo $0.061$ at $j = 50$ and $0.020$ at $j = 200$
(compare $1/101 = 0.0099$ and $1/401 = 0.0025$; the prefactor fluctuates but
the $1/(2j+1)$ scaling is unmistakable). The floor is a purely quantum
statement: *the echo cannot fall below the inverse dimension of Hilbert
space*. It is the fidelity analogue of the rotor's saturation value
$\langle p^2 \rangle_{\rm sat} \sim \ell^2$, and it is what limits how long
any decay can be observed.

### 4.2 The Lyapunov regime (theory, and a project)

The deep result (Peres; Jalabert and Pastawski): for perturbations at the
"classical" scale ($\delta\beta  j \gg 1$) and *before* the floor is reached,
the chaotic echo decays at the *classical* rate

$$F(n) \sim e^{-2\lambda n}    \text{(Lyapunov regime)},$$

with the factor 2 because the error grows along both the forward and the
backward branch. Honest warning, verified by direct experiment with this
code: at accessible $j$ the window between "perturbation strong enough" and
"floor reached" is short - only $\ln(2j+1)/(2\lambda)$ kicks wide (about
$12$ kicks for $j = 1000$, $\lambda = 0.29$) - and coherent perturbations
(like our pure rotation) produce collapses and *revivals* inside it. Seeing
the clean $e^{-2\lambda n}$ plateau is a genuine research-grade exercise;
it is posed as project 4.1.

### 4.3 Why the echo matters more than the spectrum

Localization (rotor) and level repulsion (below) are *static* signatures:
they ask "what does this system's invariant structure look like?". The echo
is a *dynamical* signature: it asks "how does the system process its own
past?", and the answer it gives - "forgets it at a classical rate" - is the
sharpest known statement of how classical chaos survives, refracted, inside
a unitary quantum evolution. This is why experimental platforms (NMR,
trapped ions, microwave cavities) measure fidelities, not spectra.

## 5. Level statistics of the quasienergies

The eigenphases of $U$ ("quasienergies") carry the other classic signature.
Unfold the spectrum (divide spacings by their mean) and compare with:

- **Poisson** $P(s) = e^{-s}$: uncorrelated levels, generic of *regular*
  classical dynamics;
- **Wigner surmise (COE)** $P(s) = \frac{\pi}{2} s  e^{-\pi s^2/4}$: level
  repulsion, generic of *chaotic* dynamics with time-reversal symmetry.

Measured with this code ($j = 200$, $\beta = 1.7$): the chaotic top
($\kappa = 6$) gives $P(s < 0.3) = 0.045$, strong repulsion, Wigner-like.
Two beautiful subtleties, both verified:

1. **Symmetry classes.** At exactly $\beta = \pi/2$ the operator commutes
   with a $\pi$ rotation about $x$; the spectrum splits into two independent
   symmetry sectors whose superposition *halves* the apparent repulsion
   (measured: $P(s<0.3) = 0.203$ instead of $0.045$). Random-matrix theory
   is only "generic" - discrete symmetries must be broken (generic $\beta$)
   or resolved (diagonalize per sector).
2. **Regular is not always Poisson.** For small $\kappa$ the quasienergies
   are a *smooth function of $m$* (the twist phases $e^{-i\kappa m^2/2j}$),
   so the spectrum is rigid, more like a picket fence than like Poisson
   randomness. The honest statement: chaos is signaled by Wigner statistics;
   *absence* of chaos needs more care than "Poisson".

## 6. Algorithm summary and diagnostics

| step | method | cost | built-in check |
|---|---|---|---|
| diagonalize $J_x$ | cyclic Jacobi (real symmetric) | $O(N^3)$ once | residual and orthogonality printed |
| twist phase | diagonal in $|m\rangle$ | $O(N)$ | - |
| rotation | $V e^{-i\beta\Lambda} V^T$ | $O(N^2)$ per kick | norm drift printed |
| coherent state | log-space binomials | $O(N)$ | $\langle J_z \rangle = j\cos\theta_0$ printed |
| classical map | twist + rotation on the sphere | $O(1)$ | two-particle Lyapunov |
| echo | two states + overlap | $O(N^2)$ per kick | norm drift of both branches |

Reference values measured with this code ($j = 200$, $\beta = \pi/2$ unless
stated): $\lambda(3) \approx 0.3$, $\lambda(6) = 0.988$, $\lambda(\kappa \le 1) \approx 0$; echo rates as in section 4; floor $\approx C/(2j+1)$ with
$C \approx 6-8$; spacings as in section 5. If your run disagrees with
these by more than the stated fluctuations, suspect the input file first
and the self-checks printed at startup second.

## 7. Further reading

- A. Peres, "Stability of quantum motion in chaotic and regular systems",
  Phys. Rev. A 30, 1610 (1984) - the echo proposal.
- R. Haake, *Quantum Signatures of Chaos* (Springer) - the kicked top as
  the canonical model; symmetry classes.
- Ph. Jacquod and C. Adami, RMT fidelity reviews; P. Jacquod, P. G.
  Silvestrov, and G. Casati, "The Loschmidt echo" - decay regimes.
- T. Monz et al., PRL 106, 025504 (2011) - trapped-ion kicked top, echo
  measured in the laboratory.
