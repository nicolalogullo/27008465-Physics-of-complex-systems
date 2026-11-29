# The Kicked Rotor: Quantum Chaos and Dynamical Localization

**References:**
- G. Casati, B. V. Chirikov, F. M. Izrailev, J. Ford, in *Stochastic Behavior in Classical and Quantum Systems* (Lecture Notes in Physics 93, Springer, 1979) — the discovery of dynamical localization.
- S. Fishman, D. R. Grempel, R. E. Prange, *Phys. Rev. A* 29, 1639 (1984) — mapping to the Anderson model.
- B. V. Chirikov, F. M. Izrailev, D. L. Shepelyansky, *Sov. Sci. Rev. C* 2, 209 (1981).
- F. L. Moore, J. C. Robinson, C. F. Bharucha, B. Sundaram, M. G. Raizen, *Phys. Rev. Lett.* 75, 4594 (1995) — realization with cold atoms.

---

## Part I — Theory

### 1. Motivation: what does "quantum chaos" mean?

The double pendulum and the Chua oscillator showed that classical systems can be unpredictable in principle: nearby trajectories separate exponentially. Quantum mechanics, however, poses an immediate problem:

- the Schrödinger equation is **linear**, so two initially close wavefunctions stay close;
- the evolution is **unitary**: norms (probabilities) are exactly conserved;
- Heisenberg's principle forbids the arbitrarily sharp initial conditions needed to trigger classical sensitivity.

"Quantum chaos" is therefore not exponential divergence of wavefunctions, but the study of **signatures**: how does quantization of a classically chaotic system differ from quantization of a regular one? The kicked rotor is the cleanest laboratory for this question — as central to quantum chaos as the double pendulum is to classical chaos:

- its classical limit is a textbook chaotic map;
- the quantum evolution is a **one-line exact algorithm** (one Floquet operator);
- it displays the paradigmatic phenomenon of **dynamical localization**: the quantum suppression of classical diffusion, the temporal analogue of Anderson localization in disordered solids;
- it has been realized experimentally with laser-cooled atoms (Moore et al. 1995).

---

### 2. The classical kicked rotor and the standard map

#### 2.1 From the Hamiltonian to the map

Consider a free rotor (angle $x \in [0,2\pi)$, momentum $p$) kicked periodically with period $T=1$ by a potential $K\cos x$:

$$
H(x,p,t) = \frac{p^2}{2} + K\cos(x)\sum_{n=-\infty}^{\infty}\delta(t-n).
$$

The Hamilton equations read

$$
\dot x = p, \qquad \dot p = -\frac{\partial H}{\partial x} = K\sin(x)\sum_{n}\delta(t-n).
$$

Because the right-hand side alternates between "nothing" (between kicks) and "impulsive" (at kicks), the evolution over one period can be written **exactly** as a discrete map — no integration error, no step size. We integrate the two pieces separately:

- **Between two kicks** ($n < t < n+1$): $\dot p = 0$, so $p$ is constant and the angle rotates uniformly,
$$x \to x + p \cdot (t-n) \;\;\Rightarrow\;\; \Delta x = p \quad \text{over one full period.}$$

- **Across a kick** at $t = n$: the momentum changes impulsively while the angle does not move (the kick lasts zero time). Integrating $\dot p$ over a vanishing window around $t=n$,
$$
p^{+} - p^{-} = \int_{n-\epsilon}^{n+\epsilon} \dot p\, dt = K\sin(x_n)\int_{n-\epsilon}^{n+\epsilon}\delta(t-n)\,dt = K\sin x_n,
\qquad
x^{+} = x^{-} \equiv x_n .
$$

Composing the kick and the free rotation gives the **standard map** (Chirikov–Taylor map), one of the most studied objects in nonlinear dynamics:

$$
\begin{aligned}
p_{n+1} &= p_n + K\sin x_n,\\
x_{n+1} &= x_n + p_{n+1} \pmod{2\pi}.
\end{aligned}
$$

Two remarks worth care:

- **Ordering.** The free rotation is written with the *updated* momentum $p_{n+1}$ ("kick, then rotate with the new $p$"). Using $p_n$ instead ("rotate, then kick") is an equally valid convention — the two maps are related by a shift of the origin of $x$ and have identical dynamics. What matters, in the code as in the theory, is to use one convention consistently.
- **Dimensionless $K$.** $K$ is the *stochasticity parameter*: it is the classical kick strength in units where the period and the moment of inertia are one. $K$ plays exactly the role that energy played for the double pendulum and $\alpha$ for Chua: the single knob that tunes the system from integrable to fully chaotic.

#### 2.2 Symplectic structure

For any one-step map, phase-space areas are preserved iff the Jacobian determinant is $\pm1$. Here

$$
J = \frac{\partial(p_{n+1},\,x_{n+1})}{\partial(p_n,\,x_n)} =
\begin{pmatrix}
1 & K\cos x_n\\
1 & 1 + K\cos x_n
\end{pmatrix},
\qquad
\det J = 1\cdot(1+K\cos x_n) - 1\cdot K\cos x_n = 1 .
$$

The map is therefore **symplectic**: the discrete-time analogue of the Hamiltonian flows of the double pendulum (there, Liouville's theorem preserved areas in $(\theta,p)$; here $\det J = 1$ does the same, per kick). Exercise 1.3 verifies this numerically.

#### 2.3 Phase-space structure and the transition to global chaos

The standard map interpolates between two limits:

- $K=0$: $p$ never changes — every trajectory sits on an invariant circle $p=\text{const}$. The system is integrable.
- $K\to\infty$: the kick dominates and phases decorrelate after each kick.

In between, the phase portrait is built from **primary resonances**. Momentum values $p = 2\pi m$ (integer $m$) are special: there the free rotation brings a trajectory back to the same $x$ after one period, so kicks accumulate coherently — these are the resonant momenta. Near a resonance, expanding $x$ around the resonant value and averaging over the fast rotation reduces the map to the **pendulum**: each resonance is surrounded by an island of half-width (in momentum)

$$
\Delta p_\mathrm{res} \approx 2\sqrt{K},
$$

separated by chaotic layers. This is the same pendulum you studied in the first section — reappearing here *inside* a map, as the local structure of every nonlinear resonance (a good moment to remind students: the pendulum is not just an example, it is the universal building block of resonance dynamics).

Two consequences:

1. For small $K$ the resonances are narrow and the gaps between them are filled with **KAM invariant circles** wrapping around the cylinder (in $x$, at fixed $p$). Since a trajectory cannot cross an invariant circle, momentum transport across the circle is *blocked* — no unbounded diffusion, whatever the initial condition.
2. Increasing $K$ widens the islands. A naive **Chirikov resonance-overlap** estimate: adjacent primary resonances are $2\pi$ apart in $p$, and islands overlap when $2\cdot 2\sqrt{K} \gtrsim 2\pi$, i.e. $K \gtrsim \pi^2/4 \approx 2.5$. Refined analyses (Green's criterion for the last invariant circle) place the true threshold at

$$
K_c \approx 0.9716 :
$$

above it, the last blocking curve breaks and a **connected chaotic sea** opens, through which momentum diffuses without bound. The naive estimate is off by a factor $\sim2.5$ — order-of-magnitude, as resonance-overlap estimates are meant to be — but it correctly predicts the mechanism and the existence of a sharp threshold.

#### 2.4 Classical diffusion

For $K \gg 1$ the angle $x_n$ decorrelates from one kick to the next (a kick of size $K$ reshuffles the phase completely), so the momentum performs a random walk with steps $\Delta p = K\sin x_n$, $x_n$ effectively uniform on $[0,2\pi)$:

$$
\langle (\Delta p)^2 \rangle = K^2\,\langle \sin^2 x \rangle = \frac{K^2}{2},
\qquad
\langle \sin x_n \sin x_m \rangle \approx \frac{\delta_{nm}}{2}.
$$

An ensemble started at rest therefore obeys

$$
\langle p^2\rangle_n = D\,n, \qquad D = \frac{K^2}{2} \qquad (K\gg1).
$$

At moderate $K$ the kicks are *not* uncorrelated and the effective diffusion coefficient deviates from $K^2/2$ (Exercise 2.2 measures this) — the same decorrelation assumption, with the same caveats, that underlies the Lyapunov estimates of the earlier sections.

#### 2.5 Lyapunov exponent

The tangent-vector map is governed by the Jacobian above; for $K\gg1$ the typical stretch per kick is $\sim K|\cos x|/2$, and since $\ln(K|\cos x|/2)$ is averaged over effectively random phases,

$$
\lambda \approx \ln(K/2) \quad \text{provided } K > 2
\qquad (\text{e.g. } \lambda \approx 0.92 \text{ for } K=5).
$$

For $K \lesssim 1$ no positive Lyapunov exponent exists on most invariant circles: the chaotic layers are present but confined between KAM tori. Exercise 2.3 verifies the large-$K$ prediction numerically — and sets up the central question of the section: the *classical* system has a positive Lyapunov exponent, so what remains of that sensitivity in the quantum evolution of §3–4?

All five points above are verified numerically in the exercises: area preservation (Ex. 1.3), the portrait transition and $K_c$ (Ex. 2.1), the diffusion coefficient and its correlations (Ex. 2.2), the Lyapunov exponent (Ex. 2.3).

---

### 3. Quantization: the Floquet operator

On the rotor, wavefunctions are periodic in $x$, so momentum is quantized:

$$\hat p |m\rangle = m\hbar\, |m\rangle, \qquad m \in \mathbb{Z},$$

where $\hbar$ here is the *effective, dimensionless* Planck constant set by the physical kick period and strengths (in the code it is simply a parameter). Because the Hamiltonian is periodic in time, the evolution over one period is a single **Floquet operator**:

$$
\hat U = e^{-i\hat p^2/(2\hbar)}\; e^{-iK\cos\hat x/\hbar},
\qquad \psi_{n+1} = \hat U \psi_n .
$$

Crucially, for a delta-kicked Hamiltonian this factorized form is **exact**, not a Trotter approximation: the kick acts instantaneously, the free rotation acts between kicks. This is the quantum analogue of the "exact discrete map" property of the classical limit.

Each factor is diagonal in one basis:

- $e^{-i\hat p^2/2\hbar}$ is diagonal in the **momentum basis** $|m\rangle$: it multiplies each amplitude by $e^{-i m^2\hbar/2}$;
- $e^{-iK\cos\hat x/\hbar}$ is diagonal in the **position basis**: it multiplies each $x_j = 2\pi j/N$ component by $e^{-iK\cos x_j/\hbar}$.

The two bases are connected by a discrete Fourier transform, which on a finite basis of $N$ momentum states is an $N\times N$ **unitary matrix** $F$. One Floquet step is therefore three matrix operations,

$$\psi \;\longmapsto\; e^{-iK\cos\hat x/\hbar}\, F\,\psi \;\longmapsto\; F^\dagger\!\left(\cdot\right) \;\longmapsto\; e^{-i\hat p^2/2\hbar}\left(\cdot\right),$$

with cost $O(N^2)$ per kick (an FFT would give $O(N\log N)$ — see the projects). No RK4, no step-size error, no external libraries: the only numerical parameter is the basis size $N$, which must be large enough that the localized state never touches its edges.

---

### 4. Dynamical localization

The central result. Run the classical map and the quantum evolution with the same $K$:

- **classical**: $\langle p^2\rangle = D\,n$ grows forever (diffusion);
- **quantum**: $\langle p^2\rangle$ follows the classical line only up to a **break time** $t^\ast$, then **saturates**: the probability distribution in momentum stops spreading and settles into an exponentially localized profile

$$|\psi_m|^2 \sim e^{-2|m|/\ell}, \qquad \ell \approx \frac{D}{\hbar^2}$$

(up to a fluctuating order-unity prefactor — see the exercises: single-exponential fits are window-dependent, and the localization length fluctuates from run to run).

Why does this happen? Interference between the many kick-to-kick paths to the same momentum state, which is invisible in the classical random-walk picture, progressively dephases the diffusion. Fishman, Grempel and Prange showed the mechanism precisely maps onto **Anderson localization** in a 1D disordered lattice: momentum states play the role of lattice sites, the quasi-energy disorder comes from the kick phases. Quantum mechanics does not "remove" chaos here — it removes *transport*.

Two quantitative consequences used as checks in the exercises:

- break time: $t^\ast \sim \dfrac{\langle p^2\rangle_\mathrm{sat}}{D} \sim \dfrac{D}{2\hbar^2}$ (order of magnitude), i.e. quantum mechanics follows classical mechanics for a time diverging as $\hbar\to0$ — this **is** the correspondence principle in a chaotic system;
- saturation: $\langle p^2\rangle_\mathrm{sat} \sim \dfrac{D^2}{2\hbar^2}$.

A final contrast worth meditating on, completing the course's arc: in the double pendulum (conservative, classical) chaos *spreads* trajectories over the energy shell; in Chua (dissipative, classical) chaos concentrates them onto a fractal attractor; in the kicked rotor (unitary, quantum) chaos is *muffled* into a localized, non-transporting state.

---

### 5. Numerical implementation and diagnostics

The reference Fortran code `kicked_rotor.f90` reads three namelists (`&rotor`, `&initial`, `&simulation`) and produces:

- `quantum.txt` — $\langle p^2\rangle$ and the norm per kick: the norm column is the built-in check (exact unitarity demands it stays 1 to machine precision, ~$10^{-15}$, unlike the RK4 energy drift of the pendulum);
- `momentum.txt` — the final $|\psi_m|^2$, for the localization-length fit;
- `classical.txt` — ensemble $\langle p^2\rangle$: the classical diffusion line $Dn$;
- `map.txt` — one classical trajectory, i.e. the standard-map phase portrait.

Defaults $K=5$, $\hbar=1$, $N=128$, 2000 kicks reproduce the theory figure: classical diffusion with $D=12.5$, quantum break at $t^\ast \approx 10$ kicks, saturation $\langle p^2\rangle_\mathrm{sat}\approx 100$–$140$ (fluctuating), exponentially localized momentum distribution with $\ell \approx 10$–$17$.
