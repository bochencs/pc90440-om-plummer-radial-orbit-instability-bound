- **Problem**: `PC-090440` — *Rigorous two-sided bounds on the radial-orbit-instability threshold of the Osipkov–Merritt Plummer sphere*
- **Candidate Archive (Round 2 Frozen)**: `PC90440-verification.zip` (`SHA-256`: `781823fe58412e51abea6f3ece2853f2d740aac5a449961987f9011311a0e5c3`; Round-1 `SHA-256`: `6588175976d8290ef148ad7544da172745cd64654c7c4edf43adfa381e8e9ea4`)
- **Independent Verification Script**: `independent_audit_check.py` (standalone `numpy`/`scipy`/`decimal`, zero candidate code imported)
- **Defect Counts (Round 2 Final)**: **`P0 = 0`**, **`P1 = 0`** (all 3 Round-1 `P1` items verified resolved)
- **Unambiguous Verdict**: **`APPROVED`**

---

## Executive Summary

The candidate manuscript (`PC90440.tex`, 20 pages) and zero-dependency 80-bit integer interval verifier (`check.py`, 1,316 lines) establish the **first rigorous proof of exponentially growing linear eigenmodes for a 3D self-gravitating collisionless Vlasov–Poisson steady state**, specifically certifying quadrupole ($\ell = 2$) radial-orbit-instability (ROI) modes of the Osipkov–Merritt (OM) Plummer sphere in its strictly energy-monotone admissible regime $r_a > r_* = \sqrt{13}/4 \approx 0.9013878$ at four anisotropy radii:

| $r_a$ | $\lambda_0$ | Certified $\mathrm{RQ}(\lambda_0)$ LB (`check.py`) | Independent Direct-ODE $\mathrm{RQ}(\lambda_0)$ | Conservative Margin | Certified $\lambda_*$ ($\ell = 2$, $\operatorname{Re}\lambda_* > 0$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| $19/20 = 0.95$ | $0.005000$ | `1.0543659` | `1.0793242` | `+0.0249583` | `(0.005000, 0.140120)` |
| $1 = 1.00$ | $0.002000$ | `1.0155027` | `1.0344525` | `+0.0189498` | `(0.002000, 0.130883)` |
| $51/50 = 1.02$ | $0.001000$ | `1.0026326` | `1.0146762` | `+0.0120436` | `(0.001000, 0.129690)` |
| $103/100 = 1.03$ | $0.000100$ | `1.0014940` | `1.0085083` | `+0.0070143` | `(0.000100, 0.129059)` |

This proves $R_{\mathrm{inst}} = 103/100 = 1.03$, surpassing Milestones 1 and 2 ($R_{\mathrm{inst}} \ge 0.95$), resolving the finite-$N$ vs linear-response discrepancy at $r_a = 1.00$, and reaching within $0.6\%$ of the numerical linear-response threshold $r_{a,\mathrm{crit}} \approx 1.035$ (Petersen et al. 2024).

Every functional-analytic step, normalization constant, boundary-strip bound, Parseval tail bound, and 80-bit directed-rounding interval operation supporting **Theorem 1.1**, **Theorem 1.2**, **Theorem 2.4**, and **Theorem 1.3(a)** passed adversarial attack with **zero `P0` defects**. Our audit caught **3 repairable `P1` items** in the companion Section 5 exposition and bibliography metadata (`P1-1`, `P1-2`, `P1-3`), none of which falsify any physical or spectral theorem.

---


Checked verbatim against `./problem.json` and public issue `OpenRSI-Foundation/physics-commons#3499`:

1. **Equilibrium & Units**:
   - $G = M = b = 1$, $U_0(r) = -(1+r^2)^{-1/2} = -\Psi(r)$, $\rho_0(r) = \frac{3}{4\pi}(1+r^2)^{-5/2}$.
   - $\mathcal{Q} = -E - L^2/(2r_a^2) = \Psi(r) - \frac{1}{2}|v|^2 - \frac{a}{2}|x \times v|^2$ with $a = r_a^{-2}$.
   - $F(\mathcal{Q}) = \frac{3}{8\sqrt{2}\pi^3}\big[\frac{128}{7}(1-a)\mathcal{Q}^{7/2} + 8a\mathcal{Q}^{3/2}\big]$ on $0 < \mathcal{Q} \le 1$, $F(\mathcal{Q}) = 0$ for $\mathcal{Q} \le 0$. Note $\mathcal{Q}(x,v) \le 1$ on all of $\mathbb{R}^6$ (attaining $1$ only at $(0,0)$), and $F'(\mathcal{Q}) = \frac{3}{2\sqrt{2}\pi^3}\mathcal{Q}^{1/2}\big(3a + 16(1-a)\mathcal{Q}^2\big) > 0$ on $(0,1]$ iff $r_a > r_* = \sqrt{13}/4$. Independent 2D velocity quadrature in `independent_audit_check.py` `[1/6]` confirmed $\int_{\mathbb{R}^3} F(\mathcal{Q})\,\mathrm{d}v = \rho_0(r)$ and $\int_{\mathbb{R}^3} F'(\mathcal{Q})\,\mathrm{d}v = w_a(r)$ to relative error $9.11 \times 10^{-12}$.
2. **Linearized PDE & Phase Space $X$**:
   - Matches `problem.json` verbatim: $\partial_t g + \mathcal{T}g = \nabla U_g \cdot \nabla_v f_0$ on $\Omega = \{\mathcal{Q} > 0\}$, $\nabla_v f_0 = -F'(\mathcal{Q})\big(v + r_a^{-2}(|x|^2 v - (x\cdot v)x)\big)$, $\Delta U_g = 4\pi \int g\,\mathrm{d}v$, $U_g(x) \to 0$ as $|x| \to \infty$, and $X = \{g : \iint_\Omega |g|^2 / F'(\mathcal{Q})\,\mathrm{d}x\,\mathrm{d}v < \infty\}$.
   - `problem.json` states: *"Either or both sides count. 1. Instability side (higher is better). Give an explicit $r_a = R_{\mathrm{inst}} > r_*$ and a rigorous proof that the OM Plummer model with this $r_a$ has an exponentially growing mode. Report the certified mode's $\ell$, an enclosure of $\lambda$, and the proof that $\operatorname{Re}\lambda > 0$... Milestones: 1. any certified growing mode for some $r_a > r_* \approx 0.9014$; 2. $R_{\mathrm{inst}} \ge 0.95$."*

---

## 2. Line-by-Line Mathematical & 80-Bit Interval-Code Attack

### Attack Point A: Normalization Constants, $4\pi$ Factors, Inclination Weights, and $\|\Phi_{\mathrm{test}}\|_{\dot{H}^1}^2$
- **Poisson & Birman–Schwinger Sign/Factor Chain**: For $\langle \Psi, \Phi\rangle_{\dot{H}^1} = \frac{1}{4\pi}\int_{\mathbb{R}^3}\overline{\nabla\Psi}\cdot\nabla\Phi\,\mathrm{d}x$ and $\Delta U_{\hat g} = +4\pi \rho_{\hat g}$, integration by parts gives $\langle \Psi, U_{\hat g}\rangle_{\dot{H}^1} = -\int \overline{\Psi}\rho_{\hat g}\,\mathrm{d}x$. Combining with $\hat g = -F'(\mathcal{Q})(\lambda + \mathcal{T})^{-1}(\mathcal{T} + a\mathcal{A})U_{\hat g}$ cancels the two minus signs, giving $\mathcal{M}(\lambda) = J^*(\lambda + \mathcal{T})^{-1}(\mathcal{T} + a\mathcal{A})J$. As an exact analytical cross-check, for $\ell = 1$ at $a = 0$ and $\lambda \to 0^+$, the translational Goldstone mode $\Phi_1 = \partial_z U_0 = c\,u_1(r)Y_{1,0}$ saturates Lemma 2.1 ($w_0(r) = \frac{15}{4\pi(1+r^2)^2}$) and Lemma 2.2 ($\frac{4\pi}{(2\cdot 1+1)(2\cdot 1+3)} = \frac{4\pi}{15}$) with exact factor $\frac{15}{15} = 1$.
- **Spherical Harmonic & Inclination Reduction ($\ell = 2$)**: With $\int_{\mathbb{S}^2} Y_{2,0}^2\,\mathrm{d}\omega = 1$, $Y_{2,0}(\theta,\phi) = \sqrt{\frac{5}{4\pi}}\frac{3\cos^2\theta - 1}{2}$ and $\ell(\ell+1) = 6$. Substituting $\cos\theta = \sin i \sin\psi$ gives $Y_{2,0} = -\frac{1}{2}\sqrt{\frac{5}{4\pi}}P_2(\cos i) - \frac{3}{8}\sqrt{\frac{5}{4\pi}}\sin^2 i\,(e^{2\mathrm{i}\psi} + e^{-2\mathrm{i}\psi})$. Integrating modulus squared over $\Omega \in [0,2\pi)$ and $\cos i \in [-1,1]$ yields $2\pi\cdot\frac{5}{4\pi}\cdot\frac{1}{4}\cdot\frac{2}{5} = \frac{1}{4}$ for $k = 0$ and $2\pi\cdot\frac{5}{4\pi}\cdot\frac{9}{64}\cdot\frac{16}{15} = \frac{3}{8}$ each for $k = \pm 2$ (combining to $\frac{3}{4}$ by $(n,2) \leftrightarrow (-n,-2)$ symmetry, with $\frac{1}{4} + \frac{3}{4} = 1$).
- **Raw 3D Cartesian Trajectory Check**: `independent_audit_check.py` `[3/6]` integrated $\dot{x} = v$, $\dot{v} = -x(1+|x|^2)^{-3/2}$ backwards in 3D Cartesian coordinates and computed the Laplace transform $\int_0^\infty e^{-\lambda s}[(A_a x, v)\cdot\nabla\Phi_{\mathrm{test}}]\,\mathrm{d}s$ averaged over $(\Omega, \cos i, \omega, t)$ at $(E, L, r_a, \lambda) = (-0.45, 0.25, 0.95, 0.35)$. It matched Eq. (24) to **`3.61e-13` relative error** (`34.8816755734` vs `34.8816755734`).
- **40-Digit Dirichlet Norm Check**: Both exact symbolic Wallis-integral reduction and 65-digit `Decimal` 44-panel 14-point Gauss–Legendre radial quadrature (`independent_audit_check.py` `[2/6]`) matched $\|\Phi_{\mathrm{test}}\|_{\dot{H}^1}^2 = \frac{45509203}{65536} - \frac{47530840}{21879\pi} = 2.905832630483320442356493856497962469767731\dots$ to **`2.06e-55`**.

### Attack Point B: Non-Compact Support, Operator Algebra, $\lambda_{\mathrm{hi}}(a)$, Boundary $\{\mathcal{Q}=0\}$, and Reconstruction
- **Flows, Essential Skew-Adjointness, and Strong Commutativity**: Because $U_0 \in C^\infty(\mathbb{R}^3)$, $\Omega = \{\mathcal{Q} > 0\}$ is open in $\mathbb{R}^6$, $F'(\mathcal{Q}) \in C^\infty(\Omega)$ is strictly positive on $\Omega$ (including at $(0,0)$ where $\mathcal{Q}=1$), every orbit of $\mathcal{T}$ in $\Omega$ stays in a compact subset $\{|x| \le \sqrt{\mathcal{Q}_0^{-2}-1}, |v| < \sqrt{2}\} \subset \Omega$, and the flow of $\mathcal{A} = \{\cdot, \frac{1}{2}L^2\}$ is given globally by the real-analytic matrix exponential $(x(s), v(s)) = (\exp(s M(x_0 \times v_0))x_0, \exp(s M(x_0 \times v_0))v_0)$ (smooth across $L = 0$!). The two measure-preserving unitary groups commute on $L^2_{F'}$, so $\mathcal{T}$ and $\mathcal{A}$ are essentially skew-adjoint on $C_c^\infty(\Omega)$ and commute strongly.
- **Compactness & Self-Adjointness of $\mathcal{M}_2(\lambda)$**: Verified. $w_a(r) \le C_a (1+r^2)^{-2}$ combines Rellich–Kondrachov on $B_R$ with Hardy's inequality $r^{-2}$ on $|x| \ge R$ to make $J : \dot{H}^1 \to L^2_{F'}$ compact. Velocity-reversal parity $R(x,v)=(x,-v)$ kills the skew part $\lambda(\mathcal{T}+a\mathcal{A})(\lambda^2-\mathcal{T}^2)^{-1}$ between $R$-even potentials, leaving Eq. (15) symmetric for real $\lambda > 0$.
- **Boundary $\{\mathcal{Q} = 0\}$ & Pointwise Decay $U_{\hat g_*} \to 0$**:
  - Weight cancellation: $\hat g_* = F'(\mathcal{Q}) h_*$ with $h_* \in L^2_{F'}$ satisfies $\iint_\Omega |\hat g_*|^2 / F'(\mathcal{Q})\,\mathrm{d}x\,\mathrm{d}v = \iint_\Omega |h_*|^2 F'(\mathcal{Q})\,\mathrm{d}x\,\mathrm{d}v = \|h_*\|_{F'}^2 < \infty$, avoiding any $1/F'(\mathcal{Q}) \sim \mathcal{Q}^{-1/2}$ blow-up as $\mathcal{Q} \downarrow 0$.
  - Zero boundary jump across $\partial\Omega = \{\mathcal{Q} = 0\}$: Because $\mathcal{T}\mathcal{Q} = \{\mathcal{Q}, E\} \equiv 0$, characteristics of $\mathcal{T}$ never cross $\partial\Omega$, and $F(\mathcal{Q}) = O(\mathcal{Q}^{3/2})$ has $F(0)=F'(0^+)=0$. Extending $\hat g_*$ by $0$ outside $\Omega$ satisfies $(\lambda_* + \mathcal{T})\hat g_* = \nabla U_{\hat g_*}\cdot\nabla_v f_0$ both strongly in $X$ and distributionally in $\mathcal{D}'(\mathbb{R}^6)$ across $\partial\Omega$.
  - Pointwise decay at $\infty$: Since $w_a \in L^1 \cap L^\infty$, $\rho_{\hat g_*} \in L^1 \cap L^{6/5} \cap L^2(\mathbb{R}^3)$, so $U_{\hat g_*} = \Phi_* \in \dot{H}^1_2$ has $D^2 U_{\hat g_*} \in L^2$, $\nabla U_{\hat g_*} \in H^1 \hookrightarrow L^6$, hence $U_{\hat g_*} \in C^{0,1/2}(\mathbb{R}^3) \cap L^6(\mathbb{R}^3)$, forcing $\lim_{|x|\to\infty} U_{\hat g_*}(x) = 0$ pointwise and uniformly.
- **Theorem 1.2 ($\lambda_{\mathrm{hi}}(a)$)**: Verified Lane–Emden identity $-\Delta_\ell u_\ell = (2\ell+1)(2\ell+3)(1+r^2)^{-2}u_\ell$ ($35$ at $\ell=2$), maximizer $s_*(a) = (1+\sqrt{1+8a})/(2a)$ of $g_a(s)$, and quadratic upper bound $c(\mu) = \frac{1}{2}(1 + \sqrt{1 + a^2\mu^2/\lambda^2})$. Note that proving the two-sided operator norm bound in Eq. (10) also uses $-\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2} \le c(\mu)-1 < c(\mu)$, which holds identically and should be stated in one line in the proof of Theorem 2.4(iii) (see `P1-1`).

### Attack Point C: Turning-Point Cancellations, Harmonic Signs, Boundary Strips, & 80-Bit `check.py`
- **Signs of Harmonic Contributions**:
  - $k = 0$: $\frac{\omega_{n,0}^2}{\lambda_0^2 + \omega_{n,0}^2} \ge 0$ for all $n \in \mathbb{Z}$; replacing $\omega_{n,0}^2 = n^2\Omega_r^2$ ($n \ne 0$) by $\Omega_r^2$ and closing via Parseval is strictly conservative from below.
  - $k = 2, n \ge -1$: Since $\pi < \Delta\varphi < 2\pi$ (Lemma 3.1(i)–(ii)), $\omega_{n,2} \ge \omega_{-1,2} = \frac{2(\Delta\varphi-\pi)}{T_r} > 0$, so $\omega_{n,2}(\omega_{n,2} + 2aL) > 0$. Dropping $n > N_+$ strictly lowers $\mathrm{RQ}(\lambda_0)$.
  - $k = 2, n \le -2$: $\omega_{n,2} < 0$; terms are negative iff $0 < |\omega_{n,2}| < 2aL$. In `eval_jet`, a mode $n \in [-N_-, -2]$ is omitted on a box only when `two_aL_Tr_hi <= abs_gam_lo`, which rigorously certifies $|\omega_{n,2}| \ge 2aL$ (hence $W_{n,2} \ge 0$) everywhere on that box, and `act_k2` is held fixed across `w_j2`, `w_j1`, and `w_pt` on that box. All tail modes $n \le -(N_-+1)$ are bounded above in magnitude by `tail_hi` via $\min(m_1, m_2)$ and Parseval and subtracted from `loA`.
- **Domain Partition & Boundary Strips**: Verified that $D_{\mathrm{core},A} \cup D_{\mathrm{core},B} \cup S_1 \cup S_2 \cup S_* \cup S_{3,A} \cup S_{3,B}$ covers $D$ with zero gap ($w = 0$ hits $\mathcal{Q}=0$ smoothly via $\mathcal{Q}=w^2\widetilde{\mathcal{Q}}$, $v = 1$ hits $\Psi_2 = \Psi_1$, and $y_{\max,\mathcal{Q}}(\Psi_1)$ is strictly increasing on $(0, p_A]$ since $\partial_{\Psi_1}\mathcal{Q}_{\mathrm{num}} > 0$ and $\partial_{\Psi_2}\mathcal{Q}_{\mathrm{num}} > 0$). Verified every factor in `analytic_Wneg_box_ub` and `analytic_S1_strip_ub`.
- **80-Bit Arithmetic & `Jet2` Quadrature**: Verified floor/ceiling shifts in `iv_mul`, `iv_sqr`, `iv_div`, `iv_sqrt`, Machin $\pi$ remainder $1/(81\cdot m^{81})$, 256-entry trig table remainder $(1/75)^{10}/10! \approx 4.89\times 10^{-26} < 2^{-80} \approx 8.27\times 10^{-25}$, `Jet2` normalization $f_2 = \frac{1}{2}f''$ matching midpoint remainder $\frac{h^3}{12}f_2$ and half-panel remainder $\frac{h^3}{96}f_2$, swapped-Fubini 2D midpoint remainder (requiring zero mixed derivative $\partial_{p_1}\partial_u W$), and bit-exact integer grid construction. Zero boxes hit `max_depth` (`0 cap` across all runs).

### Attack Point D: Companion Claims (Theorem 1.3(a)–(c)) — Two `P1` Proof Items Caught
- **Theorem 1.3(a) ($\ell = 0$ radial linear stability for all $r_a > r_*$)**: Verified completely, including complex conjugation for general $\lambda \in \mathbb{C}$ with $\operatorname{Re}\lambda > 0$, radial shell relation $\lambda U_{\hat g}'(r) = -4\pi j_r(r)$, $a$-independence of $\int F'(\mathcal{Q})v_r^2\,\mathrm{d}v = \rho_0(r)$, Hadamard division of $SO(3)$-invariant velocity-odd functions by $\phi_0 = x\cdot v$ across $\{v_r = 0, r > 0\}$, and codimension-3 cutoff density across $\{r = 0\}$ in the graph norm of $\mathcal{T}$.
- **`P1-1` — Theorem 1.3(b) & Theorem 2.4(iii) (One-sided quadratic-form upper bound vs two-sided operator norm $\|\mathcal{M}_2(\lambda)\|_{\dot{H}^1_2 \to \dot{H}^1_2}$)**:
  - In Section 5.2 (`PC90440.tex` lines 748–834), every algebraic step of the upper bound $\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} \le \big[\frac{15-6a}{35} + \frac{4}{25}C(a)\big]\|\Phi\|_{\dot{H}^1}^2$ and $C(1/100) \in [3.3733068, 3.3733069] < 25/7$ is exact. This proves $\sup_{\|\Phi\|_{\dot{H}^1}=1}\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} \le 0.9665862 < 1$, which **completely proves** $1 \notin \sigma(\mathcal{M}_2(\lambda))$ and hence **absence of any purely real $\ell = 2$ growing mode ($\lambda > 0$) for $r_a \ge 10$**.
  - However, line 833 (and Theorem 1.3(b) line 170, `README.md` line 18, and `check.py` line 1111 docstring) writes $\|\mathcal{M}_2(\lambda)\|_{\dot{H}^1_2 \to \dot{H}^1_2} < 1$. Because $\mathcal{M}_2(\lambda)$ is **not** positive semi-definite (`independent_audit_check.py` `[6/6]` finds $\lambda_{\min}(\mathcal{M}_2(10^{-8})) \approx -0.0021513 < 0$ at $r_a = 10$ from negative outer-halo $k=2, n \le -2$ multipliers), an upper bound on $\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1}$ alone bounds $\lambda_{\max}(\mathcal{M}_2(\lambda)) < 1$, not $\|\mathcal{M}_2(\lambda)\| = \max(|\lambda_{\max}|, |\lambda_{\min}|)$, without a companion lower bound $\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} > -\|\Phi\|_{\dot{H}^1}^2$.
  - Likewise, in Theorem 2.4(iii) (`PC90440.tex` lines 377–387), add one sentence noting $-\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2} \le c(\mu)-1 < c(\mu)$ via $(c(\mu)-1)(\lambda^2+\omega^2) + (\omega^2+a\omega\mu) = (\sqrt{c(\mu)}\,\omega + \sqrt{c(\mu)-1}\,\lambda\operatorname{sgn}(a\mu))^2 \ge 0$ so Eq. (10)'s two-sided operator norm bound is proved explicitly in both directions.
- **`P1-2` — Theorem 1.3(c) Step 2 (Justification that $\Delta\varphi$ crosses $4\pi/3$ inside $D = \{\mathcal{Q} > 0\}$ for all $r_a > r_*$)**:
  - Conservation of $\mathcal{H}_{\mathrm{symp}}$ (Eq. 36) and Step 1 (outer-halo $k=2, n=-2$ negative-energy subspace for every $r_a \in (r_*, \infty)$) are 100% exact.
  - In Step 2 (`PC90440.tex` lines 869–875), the manuscript argues that $\Delta\varphi$ varies from $\pi$ to $2\pi$ (Keplerian halo $r \to \infty$), passing through $4\pi/3$ on a smooth curve inside $D$. While $\Delta\varphi \to 2\pi$ holds for circular halo orbits in the *unrestricted* Plummer potential, those circular halo orbits lie **outside** $D = \{\mathcal{Q} > 0\}$ for every finite $r_a < \infty$ (inside $D$, $\Psi_1 \to 0$ forces $L \to 0$ and $\Delta\varphi \to \pi$ by Lemma 3.1(i); near $r_a = r_*$, $\sup_D \Delta\varphi \approx 1.3824\pi < 2\pi$). Smoothness of $\{\Delta\varphi = 4\pi/3\}$ (requiring $\nabla\Delta\varphi \ne 0$) is also unneeded.
  - The theorem statement itself is **100% true** and proved in 3 elementary lines (`independent_audit_check.py` `[6/6]`): at $p = \sqrt{2/5}$, $\mathcal{Q}_{\mathrm{num}}(p,p) = \frac{14-9a}{25} \ge \frac{38}{325} > 0$ for all $a \in (0, 16/13)$, and as $\Psi_2 \downarrow \Psi_1 = p$ inside $D$, $\Delta\varphi(p,\Psi_2) \to \frac{2\pi}{\sqrt{1+3p^2}} = 2\pi\sqrt{\frac{5}{11}} > \frac{4\pi}{3}$ (since $\frac{20}{11} > \frac{16}{9}$), whereas $\Delta\varphi \to \pi < \frac{4\pi}{3}$ as $(\Psi_1,\Psi_2) \to (1,1)$ in $D$; by continuity along a path in $D$, a nonempty open ball in $D$ satisfies $0 < -\omega_{-2,3} < 3aL$.

---

## 3. Clean-Room Archive Reproduction

Unpacked `PC90440-verification.zip` into an isolated clean-room directory `/tmp/audit_pc90440_clean`:

1. **`shasum -a 256 -c SHA256SUMS`**: **5/5 files `OK`**
   - `PC90440.pdf`: `3f7ef442fb6109b2c7c4e816084ad275bd50daf839d44f245db9d5a23f50d169`
   - `PC90440.tex`: `436a8b71e5812d3aa7a4af23c9dcb7055d897553d8e91f5bc3b27d8daa3923a4`
   - `README.md`: `8b1447f76945c3d2e6cdd2fcb0242ab4fdadcabdebfa744989e5c584361edc4c`
   - `check.py`: `286ac85535a88888d7fd2219ca220af65a94ca25768e3804a08ffe12e488a666`
   - `checks.txt`: `3d7a6c0bd161145ad24134103c695d78d8813c58b98bdf61ab758926b0e82003`
2. **`/usr/bin/python3 -B -W error check.py | diff -u checks.txt -`**: **Exit code `0`, empty diff (`EXACT_MATCH_OK`)**, runtime 11m43s on 14 cores under system Python 3.9 with `-W error`.

---

## 4. Independent Direct Trajectory / Phase-Space Verification (`independent_audit_check.py`)

Executed `/usr/bin/python3 -B -W error independent_audit_check.py` (48s, exit code `0`, zero candidate code imported). Summary of observed results:

1. **Equilibrium Eddington Inversion & $w_a(r)$ (`[1/6]`)**: Direct 2D cylindrical velocity quadrature matches $\rho_0(r)$ and $w_a(r)$ across $r_a \in \{0.95, 1.03, 2.50\}$, $r \in \{0.25, 1.10, 4.00\}$ with max relative error `9.11e-12`.
2. **40-Digit Dirichlet Norm (`[2/6]`)**: Direct radial quadrature matches $\frac{45509203}{65536} - \frac{47530840}{21879\pi}$ to `2.06e-55`.
3. **Raw 3D Cartesian Newton-Trajectory Laplace Integral (`[3/6]`)**: Direct backward 3D Cartesian orbit integration matches the $(1/4, 3/4)$ orbital harmonic response to `3.61e-13`.
4. **Direct Physical $(E, L)$ Radial ODE Integration of $\mathrm{RQ}(\lambda_0)$ (`[4/6]`)**: Integrating $\ddot r = -r(1+r^2)^{-3/2} + L^2/r^3$, $\dot\varphi = L/r^2$ in physical time $t$ via `DOP853` over $(E, L)$ (without turning-point $(\Psi_1,\Psi_2)$ substitutions) confirms `RQ_direct > RQ_cert_LB > 1.0` at all four $(r_a, \lambda_0)$ benchmarks with grid convergence drift $\le 1.5 \times 10^{-4}$.
5. **Threshold Crossing & Growth-Rate Check (`[5/6]`)**: Scanning $\mathrm{RQ}(10^{-5})$ across $r_a \in [0.95, 1.05]$ locates the $\Phi_{\mathrm{test}}$ threshold crossing at **$r_a = 1.0361$**, matching Petersen et al. (2024)'s numerical linear-response threshold $r_{a,\mathrm{crit}} \approx 1.035$. Solving $\mathrm{RQ}(\lambda) = 1$ for $\Phi_{\mathrm{test}}$ yields rigorous lower bounds $\lambda_* \ge 0.011278$ ($0.95$), $0.004885$ ($1.00$), $0.002297$ ($1.02$), and $0.000962$ ($1.03$), all strictly inside the certified intervals $(\lambda_0, \lambda_{\mathrm{hi}})$.
6. **Companion Checks at $r_a = 10$ and $r_a \to r_*$ (`[6/6]`)**: Confirms $C(1/100) = 3.3733069 < 25/7$, $\lambda_{\max}(\mathcal{M}_2(10^{-8})) = +0.3374440 < 1$, $\lambda_{\min}(\mathcal{M}_2(10^{-8})) = -0.0021513 < 0$ (illustrating `P1-1`), and $\Delta\varphi_{\mathrm{circ}}(\sqrt{2/5})/\pi = 1.348400 > 4/3$ with $\mathcal{Q}_{\mathrm{num}} = 0.116923 > 0$ at $r_a = r_*$ (illustrating `P1-2`).

---

## 5. 2020–2026 Prior-Art & Citation Audit

### 5.1 Prior-Art & Novelty Check (Clean — `P0 = 0`)
Checked arXiv, CrossRef, and mathematical-physics literature through 2026:
- **Lemou–Méhats–Raphaël (2011, 2012)** (`arXiv:0904.2443`, `arXiv:1007.4095`) and **Rein (2002)** (`arXiv:math-ph/9910003`): prove stability for isotropic $f_0(E)$ against general perturbations and radial stability for compactly supported $E$-decreasing anisotropic states; non-radial stability/instability of anisotropic models was explicitly left open.
- **Guo–Lin (2008)** (`arXiv:0704.1012`) and **Wang–Guo–Lin–Zhang (2013)** (`arXiv:1303.2988`): Guo–Lin derived a conditional radial instability criterion ($A_0$ having a negative direction) for non-monotone isotropic states, and Wang et al. evaluated examples numerically without interval certification.
- **Kunze (2022)** (`arXiv:2202.04555`), **Hadžić–Rein–Straub (2022)**, and **Hadžić–Rein–Schrecker–Straub (2025)**: develop Birman–Schwinger tools for pure imaginary oscillations and damping vs oscillations of stable models, without proving growing modes ($\operatorname{Re}\lambda > 0$) or anisotropic ROI.
- **Rein (2023)** (`arXiv:2305.02098`, Section 8), **Polyachenko–Shukhman (2017)** (`arXiv:1705.09150`), and **Petersen et al. (2024)** (`arXiv:2311.10630`): confirm that no rigorous proof of an exponentially growing mode or finite-$r_a$ ROI threshold existed prior to this work (Petersen et al. 2024 obtained $r_{a,\mathrm{crit}} \approx 1.035$ via truncated floating-point matrix numerics in `LinearResponse.jl`).

The main theorem is **100% novel**.

### 5.2 Primary-Source Citation Audit (`P1-3` — 5 Metadata Typos in 16 References)
Every one of the 16 cited works in `PC90440.tex` is a genuine, relevant primary source, and 11 of 16 match CrossRef/arXiv metadata verbatim (`BreenVarriHeggie2017`, `Kalnajs1977`, `KandrupSygnet1985`, `LMR2011`, `LMR2012`, `Merritt1985`, `MezaZamorano1997`, `PerezAly1996`, `Plummer1911`, `Rein2002`, `Rein2023`). CrossRef/CUP/ADS verification identified **5 bibliographic metadata typos** (`P1-3`):
1. `\bibitem{DejongheMerritt1988}` (`PC90440.tex` lines 891–894, DOI `10.1086/166271`): Title is given as *Stability of anisotropic spherical galaxies*, whereas the actual published title in *Astrophys. J.* **328** (1988), 93–102 is **`Radial and nonradial stability of spherical stellar systems`**.
2. `\bibitem{Antonov1973}` (`PC90440.tex` lines 883–887, DOI `10.1017/S0074180900186097`): English translation in *IAU Symp. 127* (1987) is cited as pages `531--534` (pp. 531–548 is Antonov's 1962 isotropic Emden stability paper `10.1017/S0074180900186085`); the 1973 radial-instability translation (*On the instability of stationary spherical models with purely radial motion*) appears on pages **`549--552`**.
3. `\bibitem{Osipkov1979}` (`PC90440.tex` lines 915–918): Page range in *Pis'ma Astron. Zh.* **5** (1979) is **`77--80`** (English transl.: *Sov. Astron. Lett.* **5** (1979), 42–44), not `77--79`.
4. `\bibitem{Petersen2024}` (`PC90440.tex` lines 923–927, DOI `10.1093/mnras/stae732`): Page range in *Mon. Not. R. Astron. Soc.* **530** (2024) is **`4378--4394`**, not `4378--4395`.
5. `\bibitem{PolyachenkoShukhman2017}` (`PC90440.tex` lines 932–936, DOI `10.1093/mnras/stx1317`): Page range in *Mon. Not. R. Astron. Soc.* **470** (2017) is **`2190--2203`**, not `2190--2209`.

---

## 6. PDF & Package Hygiene

1. **LaTeX Compilation**: Recompiled `PC90440.tex` from scratch (3 passes of `pdflatex` in an isolated temp folder): **0 errors, 0 warnings, 0 overfull boxes, 0 underfull boxes, 0 undefined/multiply-defined references**.
2. **PDF Inspection**: 20 pages, letter size, clean typography, **zero `??`** anywhere in `pdftotext`, blank PDF `Author`/`Title` metadata.

---

## Required Fixes to Achieve `APPROVED`

- **`P1-1` (Operator norm vs one-sided upper quadratic-form bound in Theorem 1.3(b) & Theorem 2.4(iii))**:
  1. In Theorem 1.3(b) (`PC90440.tex` line 170), Section 5.2 (`PC90440.tex` line 833), `README.md` line 18, and `check.py` line 1111 docstring, replace $\|\mathcal{M}_2(\lambda)\|_{\dot{H}^1_2 \to \dot{H}^1_2} < 1$ with $\sup_{\|\Phi\|_{\dot{H}^1}=1}\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} < 1$ (or $\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} \le c(a)\|\Phi\|_{\dot{H}^1}^2 < \|\Phi\|_{\dot{H}^1}^2$ for all $0 \ne \Phi \in \dot{H}^1_2$).
  2. In the proof of Theorem 2.4(iii) (`PC90440.tex` around line 381), add the one-line companion bound $-\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2} \le c(\mu)-1 < c(\mu)$ via $(c(\mu)-1)(\lambda^2+\omega^2)+(\omega^2+a\omega\mu) = (\sqrt{c(\mu)}\,\omega + \sqrt{c(\mu)-1}\,\lambda\operatorname{sgn}(a\mu))^2 \ge 0$, justifying $\big|\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2}\big| \le c(\mu)$ and Eq. (10)'s two-sided operator norm bound.
- **`P1-2` (Interior $\Delta\varphi > 4\pi/3$ justification in Section 5.3 Step 2)**:
  - In Section 5.3 Step 2 (`PC90440.tex` lines 869–875), replace the unrestricted Keplerian-halo $\Delta\varphi \to 2\pi$ / smooth-curve sentence with the interior circular-limit proof at $p = \sqrt{2/5}$: $\mathcal{Q}_{\mathrm{num}}(p,p) = \frac{14-9a}{25} > \frac{38}{325} > 0$ for all $a \in (0, 16/13)$, $\lim_{\Psi_2 \downarrow p}\Delta\varphi(p,\Psi_2) = \frac{2\pi}{\sqrt{1+3p^2}} = 2\pi\sqrt{\frac{5}{11}} > \frac{4\pi}{3}$, while $\Delta\varphi \to \pi < \frac{4\pi}{3}$ as $(\Psi_1,\Psi_2) \to (1,1)$ in $D$; by continuity along a path in $D$, there exists an open ball in $D$ where $0 < -\omega_{-2,3} < 3aL$, hence $\omega_{-2,3}(\omega_{-2,3}+3aL) < 0$.
- **`P1-3` (5 Bibliography Metadata Corrections in `PC90440.tex` lines 883–936)**:
  - Update `\bibitem{DejongheMerritt1988}` title to *Radial and nonradial stability of spherical stellar systems*; `\bibitem{Antonov1973}` IAU Symp. 127 pages to `549--552`; `\bibitem{Osipkov1979}` pages to `77--80`; `\bibitem{Petersen2024}` pages to `4378--4394`; and `\bibitem{PolyachenkoShukhman2017}` pages to `2190--2203`. Recompile `PC90440.pdf` and regenerate `SHA256SUMS` and `PC90440-verification.zip`.

---

## 7. Round-2 Final Verification (`781823fe...e5c3`)

Unpacked the rebuilt `PC90440-verification.zip` (`SHA-256`: `781823fe58412e51abea6f3ece2853f2d740aac5a449961987f9011311a0e5c3`) into an isolated clean-room `/tmp` directory and verified every Round-1 `P1` item, checksum, executable AST, LaTeX pass, and hygiene constraint:

1. **Checksums & Executable Code Identity (`5/5 OK`)**:
   - `shasum -a 256 -c SHA256SUMS` passed `5/5 OK`:
     - `PC90440.pdf`: `bfb7dc05528f621c3ac6f4bf08057f4a08c65055d89702839243411a1f28353c`
     - `PC90440.tex`: `5920b7cde5103752fb9619453fe48ca859295eda8e6e9d53dbd570cbe6530980`
     - `README.md`: `f2655ec309cae60658cb14fd144a18f12514eb56142fdadc7a9dbcf5995c6435`
     - `check.py`: `61a7ff1b6bc898b3599d9554bd2b933e2cf42cf853f9e3fa82a78ceac5501edf`
     - `checks.txt`: `3d7a6c0bd161145ad24134103c695d78d8813c58b98bdf61ab758926b0e82003` (unchanged from Round 1)
   - Verified via docstring-stripped `ast.dump` and exact UTF-8 byte comparison that **only** the docstring phrase in `certify_companion_real_l2_stability` changed in `check.py` (reverting that single docstring phrase reproduces Round-1 `check.py` SHA-256 `286ac85535a88888d7fd2219ca220af65a94ca25768e3804a08ffe12e488a666` bit-for-bit). Every executable line of `check.py` is identical to Round 1, where `/usr/bin/python3 -B -W error check.py | diff -u checks.txt -` passed with zero diff.
2. **`P1-1` Resolution Verified**:
   - **Theorem 1.3(b), Section 5.2, `README.md`, and `check.py` docstring**: All four locations now state the exact one-sided quadratic-form upper bound $\sup_{\|\Phi\|_{\dot{H}^1}=1}\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} \le 0.968301 < 1$ for every $r_a \ge 10$ and real $\lambda > 0$ (hence $1 \notin \sigma(\mathcal{M}_2(\lambda))$ and no purely real $\ell = 2$ growing mode exists). Verified in 80-bit exact interval arithmetic via `check.py` that $1 + \frac{4}{25}(C(1/100) - \frac{25}{7}) \in [0.96830052, 0.96830053] \le 0.968301 < 1$ uniformly for all $r_a \ge 10$ ($0 < a \le 1/100$) and $\frac{15 - 6/100}{35} + \frac{4}{25}C(1/100) \in [0.96658624, 0.96658625] \le 0.966587 < 1$ at $r_a = 10$.
   - **Theorem 2.4(iii)** (`PC90440.tex` lines 373–385): Now includes the explicit square completion $(c(\mu)-1)(\lambda^2+\omega^2)+(\omega^2+a\omega\mu) = (\sqrt{c(\mu)}\,\omega + \sqrt{c(\mu)-1}\,\lambda\,\operatorname{sgn}(a\mu))^2 \ge 0$, proving $-\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2} \le c(\mu)-1 < c(\mu)$, hence $\big|\frac{\omega^2+a\omega\mu}{\lambda^2+\omega^2}\big| \le c(\mu)$ pointwise on $\mathbb{R}^2$, justifying the two-sided operator norm bound Eq. (10) in Theorem 1.2.
3. **`P1-2` Resolution Verified**:
   - **Section 5.3 Step 2** (`PC90440.tex` lines 877–899): Replaced the unrestricted outer-halo argument with the exact interior circular-orbit limit at $p = \sqrt{2/5} \in (0,1)$: $\mathcal{Q}_{\mathrm{num}}(p,p) = \frac{14-9a}{25} > \frac{38}{325} > 0$ for all $a \in (0, 16/13)$, uniform convergence $P''(u) \to -2(1+3p^2)$ on $[u_1,u_2]$ as $\Psi_2 \downarrow p$ giving $\lim_{\Psi_2\downarrow p}\Delta\varphi(p,\Psi_2) = 2\pi\sqrt{5/11} > 4\pi/3$ ($180 > 176$), and the connected segment $\{(s, s+\varepsilon) : s \in [p, 1-2\varepsilon]\}$ for sufficiently small $\varepsilon \in (0, \frac{1-p}{2})$. Because $\mathcal{Q}_{\mathrm{num}}(s,s)$ is strictly increasing on $[0,1]$ and $\partial_{\Psi_2}\mathcal{Q}_{\mathrm{num}} > 0$, every point on this segment satisfies $0 < p \le s < s+\varepsilon \le 1-\varepsilon < 1$ and $\mathcal{Q} > 0$, lying strictly inside $D$ and connecting $\Delta\varphi > 4\pi/3$ to $\Delta\varphi < 4\pi/3$ as $\varepsilon \downarrow 0$. Continuity gives a nonempty open ball in $D$ where $0 < -\omega_{-2,3} < 3aL$ and $\omega_{-2,3}(\omega_{-2,3}+3aL) < 0$.
4. **`P1-3` Resolution Verified**:
   - Verified all 5 bibliography updates in `PC90440.tex` (lines 906–961): `\bibitem{Antonov1973}` (`IAU Symp. 127, 1987, 549--552`), `\bibitem{DejongheMerritt1988}` (*Radial and nonradial stability of spherical stellar systems*, `93--102`), `\bibitem{Osipkov1979}` (`77--80`), `\bibitem{Petersen2024}` (`4378--4394`), and `\bibitem{PolyachenkoShukhman2017}` (`2190--2203`). All 16 references now match primary CrossRef/arXiv records 100%.
5. **Recompilation & Hygiene**:
   - 3 passes of `pdflatex -interaction=nonstopmode -halt-on-error`: **0 errors, 0 warnings, 0 overfull/underfull boxes, 0 undefined references**.

---

## Final Calibration & Verdict (Round 2)

- **`P0` Count**: `0` (Round 1: `0` -> Round 2: `0`)
- **`P1` Count**: `0` (Round 1: `3` -> Round 2: `0`)
- **Verdict**: **`APPROVED`**