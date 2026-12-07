# Part 3 - Exercises: the quantum kicked top and the Loschmidt echo

Difficulty: (*) routine, (**) the real thing, (***) requires thinking,
(P) miniproject.

Setup:

    gfortran -O2 -o kicked_top kicked_top.f90
    ./kicked_top input.nml
    python plot_kicked_top.py fidelity

The input file has three namelists:

    &top        kappa = 3.0, beta = 1.5708, j = 200 /
    &initial    theta0 = 1.1, phi0 = 0.7, dbeta = 0.005, seed = 12345 /
    &simulation nkicks = 2000, stride = 10, ntraj = 20,
                classical = .false., echo = .true., spectrum = .false. /

## 0. Warm-up: do not trust any code, including this one (*)

1.1 Run with the defaults. The program prints four self-checks before doing
any physics: the Jacobi residual, the eigenvector orthogonality, the coherent
state's $\langle J_z \rangle$ versus $j\cos\theta_0$, and (after the echo run)
the norm drift. Record all four. Accept: residual and orthogonality below
$10^{-12}$, norm drift below $10^{-12}$. Anything worse means a broken build
(no `-O2` is fine, but no `-ffast-math`).

1.2 Sanity of the rotation: set `kappa = 0` and `dbeta = 0`. The operator is
then a pure rotation, every $F(n)$ must equal 1 to machine precision for any
`nkicks`. Why is this an exact statement, not an approximate one?

1.3 The classical map preserves the length of $(x,y,z)$ to machine
precision (it is a product of rotations). Verify numerically over $10^6$
kicks: any drift would make the Lyapunov measurement meaningless.

## 1. The classical sphere: where is the chaos? (**)

2.1 Portraits. With `classical = .true.`, run $\kappa = 0.5, 1.5, 3, 6$
(`beta = 1.5708`, `ntraj = 40`, `nkicks = 2000`, `stride = 5`) and plot
`sphere.dat`. Identify: invariant curves, island chains, chaotic layers,
and the mixed-phase-space regime. Compare with the standard-map portraits
of Part 2: same phenomenology, now on a sphere instead of a cylinder.

2.2 Lyapunov versus $\kappa$. For the coherent-state direction
(`theta0 = 1.1, phi0 = 0.7`) measure $\lambda(\kappa)$ for $\kappa$ from 0.2
to 6 (`lyap.dat`, `nkicks = 20000`). Plot $\lambda$ vs $\kappa$. You should
reproduce: $\lambda \approx 0$ up to $\kappa \approx 1$,
$\lambda(3) \approx 0.3$, $\lambda(6) \approx 1.0$. Expect the $\kappa = 3$
value to drift by 10 percent or so with run length (sticky regions:
finite-time Lyapunov exponents converge slowly) - discuss.

2.3 Why is the fixed point at the north pole ($\theta_0 = 0$) always regular?
Check with `theta0 = 0.001` and explain from the map (hint: what does the
twist do to a vector on the $z$ axis?).

## 2. The Loschmidt echo: the heart of this section (**)

3.1 Regular vs chaotic, same perturbation. Run `j = 200`, `dbeta = 0.0025`,
`nkicks = 60`, once with `kappa = 0.2` and once with `kappa = 3`
(everything else the same). Plot both echoes on one semilog figure.
Reference values: chaotic $F(20, 40, 60) = 0.865, 0.707, 0.554$; regular
$F(20, 40, 60) = 0.890, 0.627, 0.347$. Now compute *local* decay rates in
windows (fit $\ln F$ over $n = 10$-$30$ and over $n = 30$-$60$ separately):
the regular rates accelerate, the chaotic ones are closer to constant.
Then discuss: why is the textbook statement "Gaussian for regular,
exponential for chaotic" harder to see here than in the idealized pictures?
(Answer to develop: short windows, transients, and the floor approaching
from below - the window-dependence *is* the lesson, as with the
localization-length fit in Part 2.)

3.2 Perturbation scaling. For `kappa = 3` (chaotic), measure the decay rate
for `dbeta = 0.0025, 0.005, 0.01` (fit $\ln F$ over the window where
$0.5 > F > 10/(2j+1)$; the plot script does this automatically). Reference:
rates $0.011, 0.021, 0.056$. Is the growth linear, quadratic, or saturating
in $\delta\beta$? Discuss in terms of the Fermi-golden-rule picture: in the
perturbative regime the rate is set by the perturbation, not by
$\lambda$.

3.3 The floor. With `kappa = 3, dbeta = 0.3, nkicks = 60`, average $F$ over
the last third of the run for `j = 50` and `j = 200`. Reference: $0.061$
and $0.020$, i.e. a factor $\approx 3$ smaller when the dimension grows by
a factor 4. Show that the data are consistent with $F_{\rm floor} = C/(2j+1)$ and estimate $C$. Then explain, in one sentence each:
(a) why the floor scales as the inverse Hilbert dimension (what is the
overlap of two *random* vectors?); (b) why this is the echo analogue of the
rotor's localization saturation.

3.4 Correspondence. Repeat 3.1 (chaotic case) with `j = 50` and `j = 400`.
Does the *rate* change? Should it? (The rate is a classical quantity; what
changes with $j$ is only how long the decay can be followed before the
floor.) State the honest version of "$\hbar_{\rm eff} = 1/j$": the quantum
correction is not that quantum mechanics goes away, but that the
*observability window* grows like $\ln(2j+1)$.

## 3. Level statistics: chaos in the spectrum (***)

4.1 Build the Floquet spectrum: `spectrum = .true., j = 200` (keep
`j <= 250` here: the dump is $O(N^2)$), with a *generic* rotation angle
`beta = 1.7`. Then run `plot_kicked_top.py spacings`. For `kappa = 6`
expect strong level repulsion: $P(s < 0.3) \approx 0.05$ (Wigner surmise:
0.066). Print the histogram with both the Wigner and Poisson curves.

4.2 Symmetry breaking: repeat 4.1 with exactly `beta = 1.5708` ($\pi/2$).
The repulsion visibly weakens ($P(s<0.3)$ rises to about 0.2). Explain:
at $\beta = \pi/2$ the Floquet operator commutes with a $\pi$ rotation
about $x$, so the spectrum is a superposition of two independent symmetry
sectors. This is a compact lesson in why random-matrix statistics require
either generic parameters or sector-resolved analysis.

4.3 The regular limit: repeat with `kappa = 0.5`. You will find neither
Poisson nor Wigner: the quasienergies are a smooth function of $m$, so the
spectrum is nearly *rigid* (picket-fence-like). Discuss why "integrable
implies Poisson" is a statement about generic systems, not about this one.

## 4. Projects (P)

5.1 **The Lyapunov regime hunt.** Theory predicts $F(n) \sim e^{-2\lambda n}$
for classical-scale perturbations, before the floor cuts the window.
The window is only $\ln(2j+1)/(2\lambda)$ kicks wide. Strategy: moderate
chaos (`kappa = 3`), large `j` (500-1000; the Jacobi step at startup becomes
the bottleneck, not the kicks), `dbeta` in the range $0.01$-$0.1$, and
average the echo over several $\phi_0$ to tame the revivals. Success
criterion: a stretch of $\ln F$ with slope consistent with $2\lambda = 0.57$ within 20 percent. Report failures too: the revivals for coherent
perturbations are themselves instructive (see Peres 1984).

5.2 **Fast diagonalization.** The Jacobi solver is $O(N^3)$ with a large
prefactor, and it runs at every startup. $J_x$ is symmetric *tridiagonal*:
implement the implicit QL algorithm (or householder+QL, Numerical Recipes
style) and cut the startup time by orders of magnitude. Validate against
the Jacobi eigenvalues to machine precision before trusting it.

5.3 **Husimi movie.** Compute the Husimi distribution (coherent-state
projection on a grid of directions) each kick and visualize the coherent
state stretching along the chaotic layers. One figure per 5 kicks, and you
have the quantum version of the sphere portrait from exercise 2.1.

## Grading suggestions

- (*) 1.1-1.3, (**) 2.1-2.3, 3.1-3.4, (***) 4.1-4.3: each item 1-2 points,
  projects 4-6 points.
- The central learning goal is 3.1 + 3.3: the echo's *shape* distinguishes
  chaos from regularity, and its *floor* quantifies the Hilbert dimension.
  A student who can explain those two facts has understood the section.
