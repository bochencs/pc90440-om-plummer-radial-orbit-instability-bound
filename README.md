# PC-090440: Rigorous Radial-Orbit-Instability Bound for the Osipkov-Merritt Plummer Sphere

## Problem Addressed
This package addresses Physics Commons problem `PC-090440` (*Rigorous two-sided bounds on the radial-orbit-instability threshold of the Osipkov-Merritt Plummer sphere*) in units $G = M = b = 1$ within the strictly energy-monotone admissible range $r_a > r_* := \sqrt{13}/4 \approx 0.9013878$.

## Main Results
1. **Instability side ($R_{\mathrm{inst}} = 103/100 = 1.03$, Theorem 1.1):**
   Using the self-adjoint compact Birman-Schwinger potential-response operator $\mathcal{M}_2(\lambda)$ on $\dot{H}^1_2(\mathbb{R}^3)$ for real $\lambda > 0$, an explicit closed-form growth-rate upper bound $\lambda_{\mathrm{hi}}(a)$ (Theorem 1.2), and zero-gap 80-bit exact integer interval verification of $\langle \Phi_{\mathrm{test}}, \mathcal{M}_2(\lambda_0)\Phi_{\mathrm{test}}\rangle_{\dot{H}^1} > \|\Phi_{\mathrm{test}}\|_{\dot{H}^1}^2$ for the degree-4 polynomial test potential $\phi(\Psi) = (1-\Psi^2)\Psi^2\big(1 + 15(1-\Psi) - 8(1-\Psi)^2 - 6(1-\Psi)^3 + 24(1-\Psi)^4\big)$, we prove existence of nontrivial real exponentially growing quadrupole ($\ell = 2$) eigenmodes $\hat g_* \in D(\mathcal{T}) \subset X$ solving $(\lambda_* + \mathcal{T})\hat g_* = \nabla U_{\hat g_*}\cdot\nabla_v f_0$ strongly in $X$ at four benchmark anisotropy radii:
   - $r_a = 19/20 = 0.95$: $\mathrm{RQ}(0.005) \ge 1.0543659 > 1$, certified $\lambda_* \in (0.005000,\ 0.140120)$ ($\ell = 2$, $\operatorname{Re}\lambda_* = \lambda_* > 0$).
   - $r_a = 1 = 1.00$: $\mathrm{RQ}(0.002) \ge 1.0155027 > 1$, certified $\lambda_* \in (0.002000,\ 0.130883)$ ($\ell = 2$, $\operatorname{Re}\lambda_* = \lambda_* > 0$).
   - $r_a = 51/50 = 1.02$: $\mathrm{RQ}(0.001) \ge 1.0026326 > 1$, certified $\lambda_* \in (0.001000,\ 0.129690)$ ($\ell = 2$, $\operatorname{Re}\lambda_* = \lambda_* > 0$).
   - $r_a = 103/100 = 1.03$: $\mathrm{RQ}(0.0001) \ge 1.0014940 > 1$, certified $\lambda_* \in (0.000100,\ 0.129059)$ ($\ell = 2$, $\operatorname{Re}\lambda_* = \lambda_* > 0$).

2. **Companion Results and Scope of the Stability Side (Theorem 1.3):**
   - **(a) Radial linear stability:** For every $r_a > r_*$, no exponentially growing spherically symmetric ($\ell = 0$) mode exists with $\operatorname{Re}\lambda > 0$ in $X$.
   - **(b) Absence of purely real $\ell = 2$ growing modes for $r_a \ge 10$:** Purely analytic proof that $\sup_{\|\Phi\|_{\dot{H}^1}=1}\langle \Phi, \mathcal{M}_2(\lambda)\Phi\rangle_{\dot{H}^1} \le 0.968301 < 1$ for every $r_a \ge 10$ and every real $\lambda > 0$, so $1 \notin \sigma(\mathcal{M}_2(\lambda))$ and no purely real $\ell = 2$ growing mode exists.
   - **(c) Structural obstruction:** For every finite $r_a \in (r_*, \infty)$, the conserved symplectic energy functional $\mathcal{H}_{\mathrm{symp}}$ is indefinite on infinite-dimensional subspaces (both in the outer halo and across $\ell \ge 3$ interior rational resonances $\Delta\varphi = 4\pi/3$). Full linear stability against all $\ell \ge 1$ and all complex $\operatorname{Re}\lambda > 0$ ($R_{\mathrm{stab}} < \infty$) is not claimed and remains open.

## Files Included
- `PC90440.tex`: Complete LaTeX proof manuscript.
- `PC90440.pdf`: Compiled PDF manuscript.
- `check.py`: Self-contained pure Python 3 (standard library only) 80-bit exact integer directed-rounding interval verifier.
- `checks.txt`: Deterministic stdout captured from `python3 -B check.py`.
- `SHA256SUMS`: SHA-256 checksums for all deliverable files.

## Offline Reproduction
From inside the extracted `PC90440/` directory:
```sh
shasum -a 256 -c SHA256SUMS
python3 -B check.py > reproduced_checks.txt
diff -u checks.txt reproduced_checks.txt
```
`check.py` requires only Python 3 (zero external libraries) and produces byte-identical output to `checks.txt`.
