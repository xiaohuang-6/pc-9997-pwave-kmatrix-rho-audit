# Mathematical Proofs, Certified Results, and Primary-Source Audits for PC-009997

## Scope and Honest Boundary

This document establishes rigorously certified partial results toward **PC-009997** (*Physical-mass $B\to\rho$ semileptonic form factors*). It does **not** perform a physical-mass, continuum-extrapolated $N_f = 2+1$ (or $2+1+1$) lattice QCD computation of the $B\to\pi\pi\ell\bar\nu$ weak-current transition amplitudes, and it does **not** extract $|V_{ub}|$ at the physical point; the full open problem remains unresolved (`arXiv:2605.26213`, Sec. 5.2).

Specifically, we deliver:
1. A complete forensic audit and portable ISO C++17 exact-uniformization repair (`solve_fixed.cpp.gz`) of the 48,000-row, 4-shard two-channel $P$-wave $K$-matrix archive (`archive/solve.cpp`, `archive/results_0..3.json.gz`), accounting for all `576,000` complex poles to the exact integer (`data/archive_audit.json`).
2. **Theorem 1** (exact degree-12 algebraic uniformization, Schwarz-sheet involution, asymptotic Sheet-I ghost-pole law, and guaranteed Sheet-I tachyonic ghost in the pure $k_1^3$ single-channel limit), certified at 100 dps via `python-flint` Arb/ACB (`data/theorem1_uniformization.json`).
3. **Theorem 2** (**$\rho$-specific instantiation of the known $s=0$ phase-space singularity problem**, citing `arXiv:1507.02599` and `arXiv:1810.00016` rather than claiming a new universal theorem): explicit 100-dps-certified subthreshold Sheet-I ghost-pole brackets for `BW I`, `BW II`, and unsubtracted $K$-matrix $\rho$ amplitudes across `C13` (`arXiv:2501.00903`, `arXiv:1807.08357`), PDG $\rho(770)$, and all 84 models of `arXiv:2611.21112`; plus exact `CM == GS` matching showing that once-subtracted Chew–Mandelstam and twice-subtracted Gounaris–Sakurai forms clear $[0, 4m_\pi^2)$ (local keyhole winding $= 0$ at $R = 20 m_\rho^2$) **but move the physical-sheet pole deep into the Euclidean region rather than removing it**, producing a unique real Sheet-I Landau ghost pole at $s_{\mathrm{L}} < 0$ (global keyhole winding $= +1$ at $R = 2|s_{\mathrm{L}}|$ and $100|s_{\mathrm{L}}|$) (`data/theorem2_rho_ghost_and_cm.json`).
4. **Theorem 3** (kinematic-endpoint and $s$-independent $z$-expansion obstructions in `arXiv:2501.00903`, independently confirming `#8037`'s $q^2=0$ violation at `2.4243 sigma` and identifying a new `4.4957 sigma` violation of the zero-recoil $A_1$–$A_{12}$ endpoint relation, together with an 84-model audit of `arXiv:2611.21112` including both subthreshold and CM Landau ghost poles, and 7 verbatim upstream typos) (`data/theorem3_2501_2611_audit.json`).

All derived JSON files are regenerated deterministically by `scripts/reproduce_all.py --sources-dir <dir>`. See `README.md` for the exact offline vs. `--sources-dir` verification matrix.

---

## 1. Forensic Audit and Portable Repair of the 48,000-Row Archive

The archived program `archive/solve.cpp` simulates a dimensionless synthetic two-channel $P$-wave ($\ell = 1$) $K$-matrix model without QCD input, weak-current matrix elements, or physical mass calibration:
$$K_{11}(z) = c_1 + \frac{g_1^2}{m - z}, \qquad K_{22}(z) = c_2 + \frac{g_2^2}{m - z}, \qquad K_{12}(z) = x + \frac{g_1 g_2}{m - z},$$
with $m = 2/5$, $d = 2$, $\ell = 1$, $g_1 = 0.05 + 0.8a$ ($a = (i \bmod 40)/39$, 40 steps per path across 1,200 paths and 4 shards = `48,000` rows), $g_2 \in [0.2, 0.5]$, $c_1, c_2 \in [-0.5, 0.5]$, and $x \in [0, 0.3]$.

Line-by-line inspection and exact `mt19937_64` replay (`max_model_diff = 5.000e-11`, matching `setprecision(10)` truncation) identify eight defects:
1. **Non-portable headers and unguarded CLI:** Uses `<bits/stdc++.h>`, unguarded `argv[1..3]` indexing, an undocumented `argc > 4 ? 10 : 12000` toggle, and 11 dead `switch` branches.
2. **Branch-cut corruption of Riemann-sheet labels:** Defines `momentum(z) = std::sqrt(z)` with the principal branch cut on $(-\infty, 0]$ and multiplies by discrete signs `s, t in {-1, +1}`. Whenever $\operatorname{Im} z < 0$, $\operatorname{Im}\sqrt{z} < 0$ and $\operatorname{Im}\sqrt{z-d} < 0$, flipping the sign of `s` and `t` relative to the physical sheet ($\operatorname{Im} k_1 > 0, \operatorname{Im} k_2 > 0$). Across `208,982` archived roots, `branch_flip_s1_imk1_neg = 102,757`, `branch_flip_t1_imk2_neg = 59,453`, and **`108,669 / 208,982` (`52.00%`)** carry the wrong Riemann-sheet label (confusion matrix: `I->III: 53,720`, `IV->II: 49,037`, `II->IV: 5,733`, `III->I: 179`, vs. correct `III->III: 49,951`, `II->II: 46,308`, `IV->IV: 4,014`, `I->I: 40`).
3. **Branch-cut duplication:** Because negative-real-axis poles straddle the branch cut of `std::sqrt(z)`, `solve.cpp` emits **`4,270`** duplicate roots representing the same physical pole under opposite `(s, t)` labels (e.g., shard 0 row 40 emits `z = -0.4953444636` and `z = -0.4838986048` on multiple labels).
4. **Severe root incompleteness (missed inside and outside $|z| < 4$):** Using only 21 damped finite-difference Newton seeds (`(det(z+1e-6)-det(z-1e-6))/2e-6`), a hard radius cutoff `|z| < 4`, and deduplication tolerance `1e-5`, `solve.cpp` recovers only `204,712` unique exact poles out of `576,000` (`35.54%`). Exact 1-to-1 accounting closes with zero remainder:
   $$204{,}712 + 230{,}611 + 140{,}677 = 576{,}000, \qquad 204{,}712 + 4{,}270 = 208{,}982, \qquad 0\text{ unmatched.}$$
   Specifically, `45,896 / 48,000` (`95.62%`) rows miss at least one pole strictly inside $|z| < 4$, and `48,000 / 48,000` (`100%`) miss at least one pole overall (`41,324 / 48,000` rows have poles at $|z| \ge 4$, up to `|z| = 1,793,856.317726`).
5. **No canceled-pole check:** Accepting `|det(z)| < 1e-8` fails to reject canceled bare poles when $g_1 = g_2 = 0$ (verified via `canceled_bare_pole_witness`). In the actual 48,000-row archive, $g_1 \ge 0.05$ and $g_2 > 0.2$, so `total_canceled = 0`.
6. **Subthreshold dilution of `conversion`:** Averages $|S_{12}(z)|^2$ over $[0, 2.5]$ with $d = 2$, so `2.0 / 2.5 = 80%` of the averaging interval lies below the second threshold where $S_{12} \equiv 0$, distorting the above-threshold conversion average by up to `max_conv_abs_diff = 0.323894`.
7. **Missing quadrature weight in `source_sums`:** Sums squared amplitudes without multiplying by $\Delta z = 2.5/512$ (`max_arch_source_sums_dz_rel_diff = 4.965e-10`, exact up to `setprecision(10)`).
8. **Precision truncation and bare-pole division hazard:** Outputs `setprecision(10)` (`max_arch_z_err = 5.259e-08` vs. exact uniformized poles) and evaluates $1/(m-z)$ directly on a midpoint grid that avoids $m = 0.4$ only accidentally.

The repaired ISO C++17 solver (`solve_fixed.cpp.gz`) compiles cleanly under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, eliminates the branch cut via exact degree-12 uniformization and simultaneous `long double` Aberth–Ehrlich root finding followed by 2D analytic Newton polishing on $(D(u,v)=0,\,v^2-u^2+d=0)$, validates CLI inputs, detects canceled bare poles, and repairs quadrature weights and above-threshold conversion averaging. Over all `48,000` rows (`576,000` poles) — replayed in full inside `verify.py` — it achieves `max_rel_det_res = 3.890e-20`, `max_rel_branch_res = 4.858e-19`, `max_unit_err_elastic = 6.661e-16`, and `max_unit_err_coupled = 1.221e-15`. Four borderline poles flagged as `AXIS` at `long double` tolerance `1e-11` (`task=1, row=3961` and `task=2, row=4441`) are resolved at 100 dps via `python-flint` as ultra-narrow Sheet-II resonances ($\operatorname{Im} z = \pm 4.749\times 10^{-12}$ and $\pm 1.434\times 10^{-11}$, `det_res_ub <= 7.57e-75`), yielding exact 100-dps totals across all 576,000 poles:

| Sheet | `I_bound` | `I_complex` | `II` | `III` | `IV` | `AXIS` | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Count | `31,456` | `64,584` | `188,978` | `186,080` | `104,902` | `0` | `576,000` |

In particular, `32,292 / 48,000` (`67.28%`) rows contain complex physical-sheet (Sheet-I) acausal ghost poles (worst case `task=0, row=7760`: $z = -12.053393 \pm 27.122014\,i$), and `23,748 / 48,000` (`49.48%`) rows contain real Sheet-I bound-state ghost poles.

---

## 2. Theorem 1: Exact Degree-12 Uniformization, Involution Symmetry, and Unregularized $k_1^3$ Ghost Poles

**Theorem 1.** Consider the two-channel $\ell = 1$ $K$-matrix determinant with $k_1^3$ and $k_2$ phase spaces and real parameters $(m, d, g_1, g_2, c_1, c_2, x)$. Define the global uniformizing variable $u = s k_1 \in \mathbb{C}$ (so $z = u^2$ and $a = i u^3$ without any branch cut) and companion momentum $v = t k_2$ satisfying $v^2 = u^2 - d$ ($b = i v$). Set $\Delta_c = c_1 c_2 - x^2$ and $\gamma_c = c_1 g_2^2 + c_2 g_1^2 - 2 x g_1 g_2$. Then:

1. **Exact polynomial elimination.** The cleared determinant factors linearly in $v$ as
   $$D(u, v) = A(u) - i v\, B(u) = 0,$$
   where
   $$A(u) = m - u^2 - i(m c_1 + g_1^2) u^3 + i c_1 u^5, \qquad B(u) = (m c_2 + g_2^2) - c_2 u^2 - i(m \Delta_c + \gamma_c) u^3 + i \Delta_c u^5.$$
   Eliminating $v$ via $v^2 = u^2 - d$ yields the univariate polynomial
   $$\mathcal{P}(u) := A(u)^2 + (u^2 - d)\, B(u)^2 = 0,$$
   which has **exact degree 12** whenever $\Delta_c \neq 0$ (leading term $-\Delta_c^2 u^{12}$). Every root $u$ with $B(u) \neq 0$ determines a **unique** companion momentum $v = A(u) / (i B(u))$ and Riemann sheet $(\operatorname{sgn}\operatorname{Im} u, \operatorname{sgn}\operatorname{Im} v) \in \{(+,+)=\mathrm{I}, (-,+)=\mathrm{II}, (-,-)=\mathrm{III}, (+,-)=\mathrm{IV}\}$. Simultaneous zeros $A(u) = B(u) = 0$ occur on both $v$ branches (in particular, when $g_1 = g_2 = 0$, the common factor $m - u^2$ produces a canceled bare pole at $z = m$ on all four sheets).

2. **Exact Schwarz-sheet involution.** Under $u \mapsto -\bar u$, we have $A(-\bar u) = \overline{A(u)}$ and $B(-\bar u) = \overline{B(u)}$, hence $\mathcal{P}(-\bar u) = \overline{\mathcal{P}(u)}$ and $v(-\bar u) = -\overline{v(u)}$. Because $\operatorname{Im}(-\bar u) = \operatorname{Im} u$ and $\operatorname{Im}(-\bar v) = \operatorname{Im} v$, every complex-conjugate pole pair $(z, \bar z)$ resides on the **same** Riemann sheet.

3. **Asymptotic $\Delta_c \to 0$ ghost-pole law.** As $\Delta_c \to 0$ with $c_1 \neq 0$, balancing the leading terms $i c_1 u^5 - i v(i \Delta_c u^5) = 0$ yields two escaping roots with
   $$v = -\frac{i c_1}{\Delta_c} + O(1), \qquad u = \pm v + O(1/v), \qquad z = -\left(\frac{c_1}{\Delta_c}\right)^2\bigl(1 + o(1)\bigr).$$
   For $u \sim +v$, both $\operatorname{Im} u$ and $\operatorname{Im} v$ share sign $-\operatorname{sgn}(c_1/\Delta_c)$: whenever $c_1 / \Delta_c < 0$, this produces a deep tachyonic **Sheet-I acausal ghost pole**, while $u \sim -v$ yields a Sheet-II (if $c_1/\Delta_c < 0$) or Sheet-IV (if $c_1/\Delta_c > 0$) pole.

4. **Single-channel pure $k_1^3$ Sheet-I ghost theorem.** In the decoupled zero-background limit $g_2 = c_1 = c_2 = x = 0$ with $m > 0$ and $g_1 > 0$, we have $B \equiv 0$ and $D = A(u) = m - u^2 - i g_1^2 u^3 = 0$. Setting $u = i\kappa$ ($\kappa \in \mathbb{R}$) yields the real cubic
   $$h(\kappa) := m + \kappa^2 - g_1^2 \kappa^3 = 0.$$
   Since $h(1/g_1^2) = m > 0$, $h'(\kappa) = \kappa(2 - 3 g_1^2 \kappa) < 0$ for all $\kappa > 2/(3 g_1^2)$, and $\lim_{\kappa\to+\infty} h(\kappa) = -\infty$, there exists a **unique** positive root $\kappa_0 > 1/g_1^2 > 0$. Thus $u_0 = +i\kappa_0$ lies strictly on the **physical sheet** ($\operatorname{Im} u_0 > 0$), creating a guaranteed tachyonic Sheet-I ghost pole at $z_0 = -\kappa_0^2 < -1/g_1^4$ even in the complete absence of background polynomial terms.

**Proof.** Parts 1–2 follow immediately from substitution of $u = s k_1$, $v = t k_2$, and conjugation using $\overline{i (-\bar u)^{2\ell+1}} = (-i)(-(u^{2\ell+1})) = i u^{2\ell+1}$. For Part 3, divide $D(u,v) = 0$ by $u^5$ and take $|u| \to \infty$ with $v = \pm u + O(u^{-1})$: $i c_1 + \Delta_c v = O(u^{-1})$ yields $v = -i c_1/\Delta_c + O(1)$, and $z = u^2 = v^2 + d = -(c_1/\Delta_c)^2(1 + o(1))$. For Part 4, note $(i\kappa)^2 = -\kappa^2$ and $-i g_1^2 (i\kappa)^3 = -i g_1^2 (-i\kappa^3) = -g_1^2 \kappa^3$; the sign change of $h$ on $[1/g_1^2, \infty)$ together with strict monotonicity on $(2/(3g_1^2), \infty)$ guarantees uniqueness, and since $h(\kappa) = m + \kappa^2(1 - g_1^2 \kappa) > 0$ for all $\kappa \in [0, 1/g_1^2]$ while for $\kappa < 0$ the cubic has no positive-imaginary-part root, the remaining two roots are complex conjugates with $\operatorname{Im} u < 0$, forming the Sheet-II resonance pair. $\square$

**100-dps Arb/ACB verification (`data/theorem1_uniformization.json`, recomputed inside `verify.py`):**
- `archive_worst_abs_z_t2_r3051`: `12` poles (`max_det_res_ub = 1.56e-58`, `max_br_res_ub = 3.37e-68`), deepest Sheet-IV pole at $z = -1{,}793{,}856.317726$ vs. asymptotic $-(c_1/\Delta_c)^2 = -1{,}793{,}856.316069$ (`rel_err = 9.237e-10`).
- `archive_worst_sheetI_complex_t0_r7760`: `12` poles (`max_det_res_ub = 3.46e-72`), two complex Sheet-I ghosts at $z = -12.053393 \pm 27.122014\,i$.
- `sheet1_tachyonic_ghost_witness` $(2/5, 2, 1/2, 1/4, 1/5, 1/5, 1/4, 1)$: two real Sheet-I ghosts at $z = -76.29715908$ and $z = -3.79165825$ (`max_det_res_ub = 7.29e-70`).
- `sheet1_complex_ghost_witness` $(2/5, 2, 1/20, 3/10, 1/100, -3/100, 1/25, 1)$: complex Sheet-I ghost pair at $z = -18.28567853 \pm 25.99025274\,i$ (`max_det_res_ub = 5.03e-72`).
- `single_channel_cubic_witness` $(2/5, 2, 1/2, 0, 0, 0, 0, 1)$: unique Sheet-I ghost at $\kappa_0 = +4.095395583221186 > +4$, $z_0 = -16.772264983067593$ (`det_res_ub = 1.87e-90`, `br_res_ub = 1.41e-99`), plus the Sheet-II resonance pair $z = 0.38613249 \pm 0.05945277\,i$.
- `canceled_bare_pole_witness` $(2/5, 2, 0, 0, 1/5, -1/4, 1/10, 1)$: `12` poles including `4` simultaneous $A = B = 0$ canceled bare poles at $z = 2/5$ across all four sheets (`max_det_res_ub = 4.69e-73`).

---

## 3. Theorem 2: $\rho$-Specific Instantiation of the Known $s=0$ Phase-Space Singularity Problem and Landau Ghost Pole in Matched Chew–Mandelstam / Gounaris–Sakurai Forms

**Prior-literature context (not a new universal theorem).** The existence of spurious poles and kinematic singularities from simple non-dispersive phase space at $s = 0$ is well established in the hadron-spectroscopy literature. In particular:
- Wilson, Briceño, Dudek, Edwards, and Thomas (`arXiv:1507.02599`, Phys. Rev. D **92**, 094502 (2015), Sec. III and Sec. III.B) adopt the Chew–Mandelstam function $I_{ij}(s)$ explicitly so that $t(s)$ has no pseudothreshold branch point at $s = 0$, noting that the simple phase space $I_i(s) = -i\rho_i(s)$ develops a kinematic singularity at $s = 0$ when extrapolated below threshold.
- Mikhasenko et al. / JPAC Collaboration (`arXiv:1810.00016`, Phys. Rev. D **98**, 096021 (2018), Appendix A, *"Studies of the spurious pole"*) note that a spurious pole arises from the $1/s$ singularity of the phase space in Breit–Wigner-like models and examine twice-subtracted dispersive amplitudes to avoid that $1/s$ singularity.

**Theorem 2** below is strictly a **$\rho$-specific quantitative instantiation** of this known $s = 0$ phase-space singularity problem for the equal-mass $P$-wave $\rho\to\pi\pi$ parameterizations used in `arXiv:1704.05439` Eq. (254), `arXiv:1807.08357`, `arXiv:2501.00903`, and `arXiv:2611.21112` Eqs. (319)–(321), where
$$\rho(s) T_{11}(s) = \frac{\sqrt{s}\,\Gamma_I(s)}{m_\rho^2 - s - i\sqrt{s}\,\Gamma_I(s)}, \qquad \Gamma_I(s) = \frac{g_{\rho\pi\pi}^2}{6\pi}\frac{k^3}{s} = \frac{g_K^2}{16\pi}\frac{k^3}{s}, \qquad g_K = \sqrt{\frac{8}{3}}\,g_{\rho\pi\pi},$$
with $k(s) = \sqrt{s/4 - m_\pi^2}$ and $\rho(s) = k/(16\pi\sqrt{s})$.

**Theorem 2 ($\rho$-specific instantiation; corrected Part 2).** Let $m_\rho > 2 m_\pi > 0$ and $g_{\rho\pi\pi} > 0$.

1. **Subthreshold Sheet-I ghost pole in `BW I`, `BW II`, and unsubtracted $K$-matrix $\rho$ amplitudes.** On the physical sheet ($\operatorname{Im} k > 0$, holomorphically represented on $\mathbb{C}\setminus((-\infty,0]\cup[4m_\pi^2,\infty))$ by $k(s) = i\sqrt{m_\pi^2 - s/4}$) along the real interval $s \in (0, 4m_\pi^2)$, we have $\sqrt{s} > 0$ and $k(s) = +i\kappa(s)$ with $\kappa(s) = \sqrt{m_\pi^2 - s/4} > 0$, so $k^3 = -i\kappa^3$. Therefore the inverse amplitude is purely real:
   $$D_{\mathrm{BW\,I}}(s) = m_\rho^2 - s - \frac{g_{\rho\pi\pi}^2}{6\pi}\frac{\kappa(s)^3}{\sqrt{s}}.$$
   Because $\lim_{s\to 0^+} D_{\mathrm{BW\,I}}(s) = -\infty$ (from the kinematic $1/\sqrt{s}$ singularity) and $D_{\mathrm{BW\,I}}(4m_\pi^2) = m_\rho^2 - 4m_\pi^2 > 0$, the Intermediate Value Theorem guarantees at least one spurious physical-sheet bound-state pole $s_{\mathrm{gh}} \in (0, 4m_\pi^2)$, with leading asymptotic behavior
   $$\sqrt{s_{\mathrm{gh}}} = \frac{g_{\rho\pi\pi}^2 m_\pi^3}{6\pi m_\rho^2}\bigl(1 + O(m_\pi^2/m_\rho^2)\bigr).$$
   The same argument applies to `BW II` (which multiplies $\Gamma_I$ by the Blatt–Weisskopf factor $\frac{1 + (k_R r_0)^2}{1 - \kappa^2 r_0^2} > 0$ on $(\max(0, s_{\mathrm{bar}}), 4m_\pi^2)$, where $s_{\mathrm{bar}} = 4(m_\pi^2 - r_0^{-2})$), pushing the ghost pole to higher mass whenever $r_0 > 0$.

2. **Exact `CM = GS` equivalence and deep-Euclidean Landau ghost pole (moves rather than removes the physical-sheet pole).** Define the scalar Chew–Mandelstam function analytic on $\mathbb{C}\setminus[4m_\pi^2, \infty)$ with $I_S(0) = 0$:
   $$I_S(s) = \frac{1}{32\pi^2}\left[2 + \sigma(s)\ln\frac{\sigma(s) - 1}{\sigma(s) + 1}\right] = \frac{s}{\pi}\int_{4m_\pi^2}^{\infty}\frac{\rho_0(s')}{s'(s'-s)}\,ds', \qquad \sigma(s) = \sqrt{1 - \frac{4m_\pi^2}{s}}, \quad \rho_0(s') = \frac{k(s')}{16\pi\sqrt{s'}},$$
   and the once-subtracted $P$-wave Chew–Mandelstam loop $I_{\mathrm{CM}}(s) = k^2(s) I_S(s)$ (with Sheet-II continuation $I_{\mathrm{CM}}^{\mathrm{II}}(s) = I_{\mathrm{CM}}(s) + 2i \frac{k_{\mathrm{II}}^3}{16\pi\sqrt{s}}$ across $[4m_\pi^2, \infty)$). Then:
   - (a) $I_{\mathrm{CM}}(s)$ is analytic at $s = 0$ (no $1/\sqrt{s}$ singularity) and satisfies $\operatorname{Im} I_{\mathrm{CM}}(s + i0^+) = k^3/(16\pi\sqrt{s})$ for $s > 4m_\pi^2$. Matching $D_{\mathrm{CM}}(s) = \alpha - \beta s - I_{\mathrm{CM}}(s)$ and the twice-subtracted Gounaris–Sakurai inverse amplitude $D_{\mathrm{GS}}(s) = \alpha' - \beta' s - I_{\mathrm{GS}}(s)$ (where $I_{\mathrm{GS}}$ subtracts the real part and first derivative of $I_{\mathrm{CM}}$ at $s = m_\rho^2$) to the **same** complex Sheet-II pole $s_\rho$ uniquely fixes
     $$\beta = -\frac{\operatorname{Im} I_{\mathrm{CM}}^{\mathrm{II}}(s_\rho)}{\operatorname{Im} s_\rho}, \qquad \alpha = \beta \operatorname{Re} s_\rho + \operatorname{Re} I_{\mathrm{CM}}^{\mathrm{II}}(s_\rho),$$
     absorbing the linear subtraction difference identically so that $D_{\mathrm{GS}}(s) \equiv D_{\mathrm{CM}}(s)$ for all $s \in \mathbb{C}$ (and $|c_\rho/k_\rho|$ agrees identically).
   - (b) **However, `CM`/`GS` do NOT remove the physical-sheet pole from $\mathbb{C}$; they move it far into the spacelike Euclidean region $s < 0$.** Differentiating the dispersive integral twice for $s \in (-\infty, 4m_\pi^2)$ gives
     $$I_{\mathrm{CM}}''(s) = \frac{1}{2} I_S'(s) + \left(\frac{s}{4} - m_\pi^2\right) I_S''(s) = \frac{1}{2\pi}\int_{4m_\pi^2}^{\infty} \frac{\rho_0(s')\,(s' - 4m_\pi^2)}{(s' - s)^3}\,ds' > 0,$$
     so $D_{\mathrm{CM}}''(s) = -I_{\mathrm{CM}}''(s) < 0$ is **strictly concave** on $(-\infty, 4m_\pi^2)$. For $s < 0$, $\sigma(s) = \sqrt{1 + 4m_\pi^2/|s|} > 1$, so $I_S(s) \in (-\infty, 0)$ is real and grows as $-\frac{1}{32\pi^2}\bigl(\ln(|s|/m_\pi^2) - 2\bigr)$ as $s \to -\infty$, while $k^2(s) = -|s|/4 - m_\pi^2 < 0$. Hence $-I_{\mathrm{CM}}(s) \sim -\frac{|s|}{128\pi^2}\bigl(\ln(|s|/m_\pi^2) - 2\bigr)$ dominates $\alpha + \beta |s|$ for every real $(\alpha, \beta)$, giving $\lim_{s\to -\infty} D_{\mathrm{CM}}(s) = -\infty$. Therefore, whenever $D_{\mathrm{CM}}(0) = \alpha > 0$ and $D_{\mathrm{CM}}(4m_\pi^2) > 0$, strict concavity implies:
     1. $D_{\mathrm{CM}}(s) \ge \min(\alpha, D_{\mathrm{CM}}(4m_\pi^2)) > 0$ throughout $[0, 4m_\pi^2]$ (no low-energy subthreshold zero), and
     2. there exists a **unique** real physical-sheet Landau ghost pole $s_{\mathrm{L}} \in (-\infty, 0)$, with leading asymptotic scale
        $$|s_{\mathrm{L}}| \approx m_\pi^2 \exp\bigl(128\pi^2 \beta + 2\bigr).$$

**100-dps Arb/ACB verification (`data/theorem2_rho_ghost_and_cm.json`, recomputed inside `verify.py`):**
- Cut checks for $I_{\mathrm{CM}}$ at $s = 0.30$: `Im(I_CM) - rho_1 = 2.38e-54`, Sheet-I/II continuity `= 4.55e-53`.
- **`C13` `BW I`** (`arXiv:2501.00903` `params.dat`: $am_\rho = 0.46162254, g = 5.75554482, am_\pi = 0.18295, a = 0.11403$ fm): Sheet-II pole $a\sqrt{s_\rho} = 0.45980512 - 0.01116372\,i$ (`res_ub = 5.13e-102`), $|c_\rho/k_\rho| = 9.30395120$, **subthreshold Sheet-I ghost pole** $a\sqrt{s_{\mathrm{gh}}} = 0.04968571$ (**`85.98 MeV`**, asymptotic `0.05050`, `1.64%` rel. err., circle winding on $|s - 2m_\pi^2| = 1.99 m_\pi^2$ equals **`+1.0`**). Matched `CM`/`GS` gives $\alpha = 0.0023974528$, $\beta = 0.0109137880$, $|c_\rho/k_\rho| = 9.29791530$ (**`-0.0649%` shift**; exact `CM == GS` agreement), `sheetI_D_0 = 0.002397 > 0`, `sheetI_D_min_subthr = 0.000936 > 0`, **local** keyhole winding ($R = 20 m_\rho^2$) `= 0.0`, **deep-Euclidean Landau ghost pole** at
  $$a^2 s_{\mathrm{L}} = -240{,}483.3344776034 \qquad \bigl(a\sqrt{-s_{\mathrm{L}}} = 490.391002,\; \sqrt{-s_{\mathrm{L}}} = \mathbf{848.613\text{ GeV}}\bigr),$$
  matching $m_\pi^2 e^{128\pi^2\beta + 2}$ to ratio `1.000000`, with $|D_{\mathrm{GS}}(s_{\mathrm{L}}) - D_{\mathrm{CM}}(s_{\mathrm{L}})| \le 1.96\times 10^{-92}$, strict concavity $I_{\mathrm{CM}}''(s) > 0$ verified across grid points, and **global/far** keyhole windings `= +1.0` at both $R = 2|s_{\mathrm{L}}|$ and $R = 100|s_{\mathrm{L}}|$. Across the `C13` lattice fit window $a\sqrt{s} \in [0.40, 0.59]$, $|T_{\mathrm{CM}}(s)|/|T_{\mathrm{BW\,I}}(s)| - 1$ tilts from **`-2.59%`** at $0.40$ to **`+4.36%`** at $0.59$ (a `6.95%` slope swing).
- **`C13` `BW II`** (`arXiv:1807.08357/anc/BWII.dat`: $am_\rho = 0.46027072, g = 5.77111813, (ar_0)^2 = 9.60777294$): **subthreshold Sheet-I ghost pole** moves up to **`144.11 MeV`** (`+67.6%` heavier than `BW I`; barrier pole $a^2 s_{\mathrm{bar}} = -0.2824 < 0$).
- **Physical PDG `BW I`** ($m_\rho = 775.26$ MeV, $\Gamma_\rho = 147.4$ MeV, $m_\pi = 139.57039$ MeV, $g_{\rho\pi\pi} = 5.94220794$): Sheet-II pole $762.156 - 71.100\,i$ MeV, $|c_\rho/k_\rho| = 9.57380707$, **subthreshold Sheet-I ghost pole** at **`8.463156 MeV`** (asymptotic `8.4738 MeV`, `0.126%` rel. err., circle winding **`+1.0`**). Matched `CM`/`GS` gives $\alpha = 6953.1549$, $\beta = 0.0123338778$, $|c_\rho/k_\rho| = 9.56092681$ (**`-0.1345%` shift**), local keyhole winding ($R = 20 m_\rho^2$) `= 0.0`, **deep-Euclidean Landau ghost pole** at
  $$s_{\mathrm{L}} = -8.41666346\times 10^{11}\text{ MeV}^2 \qquad \bigl(\sqrt{-s_{\mathrm{L}}} = \mathbf{917.424\text{ GeV}}\bigr),$$
  matching $m_\pi^2 e^{128\pi^2\beta + 2}$ to ratio `1.000008`, $|D_{\mathrm{GS}}(s_{\mathrm{L}}) - D_{\mathrm{CM}}(s_{\mathrm{L}})| \le 6.17\times 10^{-85}$, and global/far keyhole windings **`= +1.0`** at both $R = 2|s_{\mathrm{L}}|$ and $R = 100|s_{\mathrm{L}}|$.
- **All `84/84` models of `arXiv:2611.21112`** (`data/theorem3_2501_2611_audit.json`): every model exhibits both (i) a subthreshold Sheet-I ghost pole in its unsubtracted $K$-matrix form (AIC average **`8.899 ± 0.268 MeV`** physical, **`79.649 ± 2.487 MeV`** at `C13`) and (ii) a deep-Euclidean Sheet-I Landau ghost pole ($\alpha > 0$ for `84/84`) when matched to `CM`/`GS`: $\sqrt{-s_{\mathrm{L}}} \in [339.2, 1404.0]\text{ GeV}$ (physical) and $[806.3, 3035.7]\text{ GeV}$ (`C13`). For the benchmark `da2_p1` model, matched `CM`/`GS` shifts $|c_\rho/k_\rho|$ by `-0.1440%` (physical, $\sqrt{-s_{\mathrm{L}}} = 755.024\text{ GeV}$) and `-0.0471%` (`C13`, $\sqrt{-s_{\mathrm{L}}} = 1632.716\text{ GeV}$), shifting the physical-to-`C13` ratio $\mathcal{R}$ from `1.08720` to `1.08615` (`-0.0970%`).

---

## 4. Theorem 3: Kinematic-Endpoint Violations, $s$-Independent $z$-Expansion Obstruction, and Primary-Source Audits

From the axial-current Lorentz decomposition in `arXiv:2501.00903` Eqs. (82)–(83) with $m_\rho$ replaced by $\sqrt{s}$, cancellation of the spurious kinematic poles at $q^2 = 0$ and at zero recoil $q^2 = s_-(s) := (m_B - \sqrt{s})^2$ (where the Källén function $\lambda(m_B^2, s, q^2) = 0$) imposes **two** exact conditions:
$$A_0(0, s) = R_0(s)\, A_{12}(0, s), \qquad A_{12}(s_-(s), s) = \frac{1}{R_0(s)}\, A_1(s_-(s), s), \qquad R_0(s) := \frac{8 m_B \sqrt{s}}{m_B^2 - s}.$$

**Theorem 3 (Kinematic obstruction of $s$-independent $z$-expansions).** If $A_0, A_1, A_{12}$ are parameterized independently of $s$ and $A_{12}(0) \neq 0$, then $A_0(0) = R_0(s) A_{12}(0)$ can hold for at most one value of $s$ (since $d R_0 / d\sqrt{s} = 8 m_B (m_B^2 + s)/(m_B^2 - s)^2 > 0$ on $(0, m_B)$). In particular, enforcing the relation at any real mass $s = m_\rho^2$ necessarily violates it both across the finite-volume dipion window and at the complex $\rho$ pole $s = s_\rho$ (where $R_0(s_\rho) \notin \mathbb{R}$).

**Audit of `arXiv:2501.00903/anc/params.dat` (Supplemental Material Table I: $am_B = 3.0696$, $am_{B^\star} = 3.0956$, $am_{B_1} = 3.3275$, $am_\pi = 0.18295$, $a^2 t_0 = 6.5$, $am_\rho = 0.46162254$; recomputed inside `verify.py`):**
- **Independent cross-check of `#8037`:** The axial $6\times 6$ covariance matrix has one zero eigenvalue (`-1.995e-16`), and the $a_1$-only $3\times 3$ submatrix $(A_{0,a_1}, A_{1,a_1}, A_{12,a_1})$ is already singular (`-1.996e-16`, while the $a_0$ $3\times 3$ submatrix is full rank with minimum eigenvalue `1.655e-08`). The null eigenvector satisfies $A_{1,a_1} = 0.10650684\,A_{0,a_1} + 0.10303127\,A_{12,a_1}$ (residual `-3.132e-09`), and the true $q^2 = 0$ condition is violated by $A_0(0) - R_0(m_\rho^2) A_{12}(0) = 0.034621 \pm 0.014281$ (**`2.4243 sigma`**, matching `#8037`'s reported `0.0346(143), 2.43 sigma`).
- **New `4.4957 sigma` zero-recoil endpoint violation:** Because `arXiv:2501.00903` fits 6 axial parameters with only 1 constraint (`183 - 5 = 178` dof), the zero-recoil relation at $a^2 s_- = (am_B - am_\rho)^2 = 6.8015$ is unconstrained and violated by
  $$A_{12}(s_-) - \frac{1}{R_0(m_\rho^2)} A_1(s_-) = 0.00337089 \pm 0.00074981 \quad (\mathbf{4.4957\,\sigma}).$$
- **Quantified $s$-independent obstruction:** Across the `C13` lattice fit window $a\sqrt{s} \in [0.40, 0.59]$, $R_0(s)$ swings from `1.060489` to `1.596646` (**`+50.56%`**). At the complex `C13` `BW I` pole, $R_0(s_\rho) = 1.225800 - 0.031129\,i$, giving $A_0(0) - R_0(s_\rho) A_{12}(0) = 0.034661 + 0.000245\,i$.

**84-model audit of `arXiv:2611.21112/anc/fit_results.h5` (recomputed inside `verify.py` from tabulated `(mR, gK, chi2, dof)` offline, and from raw HDF5 with `--sources-dir`):**
- **Schema convention note:** Eqs. (386)–(394) parameterize $m_\rho$ and $g^2$ linearly in $(r_\pi^2, r_\pi^3, r_\pi^{2\log}, r_\pi^{4\log}, r_{\eta_s}^2)$, whereas `fit_results.h5` stores linear `g_rho,phys` (in $\mathrm{fm}^{-1}$ for `m_rho,phys`, dimensionless for `g_rho,phys`) while `c_g,*` shift `g^2` ($g_K^2 = g_{\rho,\mathrm{phys}}^2 + \sum c_{g,x} r_x$). With this convention, our recomputation matches both the published physical-point pole (`744.16 ± 6.92 - i 68.82 ± 2.94 MeV` vs. published `744(11)(7) - i 69(7)(3) MeV`) and `#8037`'s physical-to-`C13` ratio $\mathcal{R} = |c_\rho/k_\rho|_{\mathrm{phys}} / |c_\rho/k_\rho|_{\mathrm{C13}}$ (`1.08022 ± 0.02409` vs. `#8037`'s `1.0802 ± 0.0241`), while additionally certifying `84/84` subthreshold `K`-matrix Sheet-I ghosts and `84/84` matched `CM` deep-Euclidean Landau ghosts.

**Verbatim primary-source typos cataloged (`7` total, `data/theorem3_2501_2611_audit.json`; re-verified from raw files when `--sources-dir` is supplied):**
1. `arXiv:2501.00903` `main.tex:147`: `"This corresponds to the hiqh-$q^2$ and low-$s$ region"` (`hiqh` for `high`).
2. `arXiv:2502.07333` `Bl4andVub.tex:349`: `"particularly in bin \"8,\""` (Table 1 defines only bins 1–7).
3. `arXiv:2502.07333` `Bl4andVub.tex:360`: `"experimental data and LCSRs prameters,"` (`prameters` for `parameters`).
4. `arXiv:2502.07333` `Bl4andVub.tex:377`: `"the $B_{l4}$ decay $B^0 \to \pi^+\pi^- l^+ \nu_l$,"` (charge non-conservation; should be $B^+$, cf. lines 97, 312).
5. `arXiv:2502.07333` `Bl4andVub.tex:380`: `"is in consistent with that obtained from the golden channel"` (`in consistent` for `consistent`, cf. line 358).
6. `arXiv:2212.08833` `lat22_leskovec.tex:225`: `\frac{1}{1-\frac{q^2}{m_{B^{\star}}}}` (missing `^2` on $m_{B^\star}$).
7. `arXiv:2611.21112` `anc/`: `suplemental_material.pdf` (`suplemental` for `supplemental`).

*(Note on external-input licensing: `params.dat`, `BWII.dat`, `fit_results.h5`, and the LaTeX files carry `http://arxiv.org/licenses/nonexclusive-distrib/1.0/` and are not redistributed raw; their SHA-256 digests are recorded in `data/theorem3_2501_2611_audit.json`.)*
