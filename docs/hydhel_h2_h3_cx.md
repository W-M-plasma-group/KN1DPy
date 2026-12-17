# HYDHEL H.2/H.3 hydrogen charge-exchange rate coefficients

## Source and reaction

These standalone rate evaluators implement reaction 3.1.8,
\(p+\mathrm{H}(1s)\rightarrow\mathrm{H}(1s)+p\), from D. Reiter,
*The data file HYDHEL: Atomic and Molecular Data for EIRENE*, January 13,
2020. H.2 is printed p. 158 / PDF p. 169; H.3 is printed p. 165 / PDF p. 176.
The supplied PDF remains a local reference and is not included in the
repository. Source coefficients and metadata are stored separately from
evaluation logic in
[`h2_cx_h0_data.py`](../KN1DPy/rates/hydhel/h2_cx_h0_data.py) and
[`h3_cx_h0_data.py`](../KN1DPy/rates/hydhel/h3_cx_h0_data.py).
The prior attribution and scientific-excerpt redistribution assessment for
this same source is recorded in [`hydhel_h1_cx.md`](hydhel_h1_cx.md).

The source describes H.2 as the single-temperature Maxwellian rate for a
stationary H(1s) target. H.3 is the beam-Maxwellian rate. The errata says H.2
was derived from H.3 at \(E_b=0.1\) eV and independently checked by averaging
the asymptotically correct H.1 cross section. It also says H.3 reaction 3.1.8
replaced the original Springer-book fit to improve consistency with H.1 and
energy conservation; the original H.3 fit is retained in `amjuel.tex` as
3.1.8org. The errata reports that H.2's temperature scale uses the proton
mass. The H.3 entry identifies \(T_p\) through the p+H reaction but does not
state its mass or energy-frame convention explicitly.

## Equations, coefficients, and units

The published coefficients use natural logarithms and the numerical
temperature and beam energy in eV. The rate fit is in cm³/s; returned values
are converted to m³/s by \(10^{-6}\).

For H.2:

\[
\ln\!\left[\frac{\langle\sigma v\rangle_{H.2}}
{\mathrm{cm^3\,s^{-1}}}\right]
=\sum_{i=0}^{8} b_i [\ln(T_p)]^i.
\]

The coefficients, in ascending temperature-power order, are:

```text
[-1.850280000000e+01, 3.708409000000e-01, 7.949876000000e-03,
 -6.143769000000e-04, -4.698969000000e-04, -4.096807000000e-04,
  1.440382000000e-04, -1.514243000000e-05, 5.122435000000e-07]
```

For H.3:

\[
\ln\!\left[\frac{\langle\sigma v\rangle_{H.3}}
{\mathrm{cm^3\,s^{-1}}}\right]
=\sum_{i=0}^{8}\sum_{j=0}^{8} a_{ij}
[\ln(T_p)]^i[\ln(E_b)]^j.
\]

Rows are temperature powers \(i\), columns are beam-energy powers \(j\):

| \(i_T \backslash j_E\) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | -1.831670498376e+01 | 1.650239332070e-01 | 5.025740610454e-02 | 5.288358515136e-03 | -2.437122342843e-03 | -4.461891214720e-04 | 1.731631548110e-04 | -1.588434781959e-05 | 4.482291414386e-07 |
| 1 | 2.143624996483e-01 | -1.067658289373e-01 | -5.304993033743e-03 | 8.289383645942e-03 | -9.698773663345e-05 | -4.470180279338e-04 | 7.944326905066e-05 | -5.303688417551e-06 | 1.235167254501e-07 |
| 2 | 5.139117192662e-02 | 9.536923957409e-03 | -1.306075129405e-02 | -1.033166370333e-03 | 1.280464204775e-03 | -8.453294908907e-05 | -3.040874906105e-05 | 4.747888095498e-06 | -1.923953750574e-07 |
| 3 | -9.896180369559e-04 | 6.315097684976e-03 | 2.655464630308e-03 | -1.365781346175e-03 | -1.859939123743e-04 | 1.237942304972e-04 | -1.588253432932e-05 | 6.603560345800e-07 | -1.970606344918e-09 |
| 4 | -2.495327546080e-03 | -1.265503371044e-03 | 7.569269700468e-04 | 2.756946036257e-04 | -1.107375149384e-04 | -7.217379426085e-06 | 5.769971321188e-06 | -6.717311113584e-07 | 2.440961351104e-08 |
| 5 | -2.417046684097e-05 | -6.945512319613e-05 | -2.956984088728e-04 | 2.318277483195e-05 | 3.704494397140e-05 | -6.066558692480e-06 | -4.951573401626e-07 | 1.437520597154e-07 | -6.998724470004e-09 |
| 6 | 1.177406072793e-04 | 3.698501620365e-05 | 3.424317896619e-05 | -9.815693511794e-06 | -4.285719813022e-06 | 1.169257650609e-06 | -4.968953461875e-10 | -1.618948982477e-08 | 9.440094842562e-10 |
| 7 | -1.483036457978e-05 | -3.348172574417e-06 | -1.527018819072e-06 | 8.362050692462e-07 | 2.058392726953e-07 | -7.463594884928e-08 | 5.924370389093e-10 | 1.078208689229e-09 | -6.619767848464e-11 |
| 8 | 5.351909441226e-07 | 9.728230870242e-08 | 1.676354786072e-08 | -2.237567830699e-08 | -3.081685803820e-09 | 1.450862501121e-09 | 4.434231893204e-11 | -3.324377862622e-11 | 1.935019679501e-12 |

The source entries do not give H.2/H.3 validity intervals or clipping rules.
The evaluators require positive finite inputs, evaluate the published
polynomials without clipping, and report a numeric error if the resulting SI
rate is not representable. This is a mathematical evaluation contract, not a
claim that every positive input is within a physically validated fit domain.
The standalone functions accept the database variables \(T_p\) and \(E_b\)
directly; they do not scale temperatures or energies for a physical isotope.
Scalar calls return Python floats. Array calls return NumPy arrays; H.3 uses
NumPy broadcasting.

## Independent checks

The new tests contain their own literal transcriptions of all 9 H.2 and 81 H.3
coefficients, separate from the production arrays. They evaluate the
polynomials by direct double summation, verify the H.3 row/column orientation,
check cgs-to-SI conversion, scalar/array behavior, input rejection, absence of
Janev-style clipping, and the H.2/H.3 relationship at \(E_b=0.1\) eV.
Across the plotted 0.1–4000 eV temperature interval, independent direct
evaluation gives a maximum H.2-to-H.3 difference of 0.000537% at 0.1 eV
beam energy.

### Maxwellian integration of H.1

As an independent physical comparison, the verified H.1 collision kernel
\(\sigma(g)g\) was integrated over a normalized proton Maxwellian. For the
comparison only, both thermal and beam velocities use the equivalent
1-amu laboratory-energy scale:

\[
v_t=\sqrt{\frac{2eT_p}{m_u}},\qquad
v_b=\sqrt{\frac{2eE_b}{m_u}},\qquad
y=\frac{v_b}{v_t}=\sqrt{\frac{E_b}{T_p}}.
\]

With \(x=g/v_t\), the normalized relative-speed density is
\[
p(x\mid y)=\frac{x}{\sqrt{\pi}y}
\left[e^{-(x-y)^2}-e^{-(x+y)^2}\right],\quad y>0,
\]
and \(p(x\mid0)=4x^2e^{-x^2}/\sqrt{\pi}\). The H.1 Maxwellian rate is
\[
K_{H.1}(T_p,E_b)=\int_0^\infty
\sigma_v^{H.1}(v_t x)\,p(x\mid y)\,dx.
\]

The first diagnostic implementation integrated directly over \(x\in[0,\infty)\).
That interval can be extremely broad relative to the displaced distribution
when \(y\gg1\); adaptive quadrature then missed the peak at \(x\simeq y\) and
could return an effectively zero rate with a zero error estimate. At
\(T_p=0.1\) eV and \(E_b=1000\) eV it returned
\(1.70374\times10^{-251}\) m³/s, while the correctly resolved result is
\(7.66166\times10^{-14}\) m³/s. At \(T_p=0.1\) eV and \(E_b=100\) eV it
returned \(2.32225\times10^{-43}\) m³/s instead of
\(4.36731\times10^{-14}\) m³/s. The previous quadrature error estimates and
figures based on those integrations are superseded.

The corrected method changes variables to \(z=x-y\), centering the domain on
the displaced peak. For \(y>0\), the density is evaluated stably as
\[
p_z(z\mid y)=\frac{y+z}{\sqrt{\pi}y}e^{-z^2}
\left[-\operatorname{expm1}\!\left(-4y(y+z)\right)\right],
\qquad z\ge -y,
\]
and for \(y=0\), \(p_z(z\mid0)=4z^2e^{-z^2}/\sqrt{\pi}\) for \(z\ge0\).
Quadrature is restricted to \([-\min(y,12),12]\), divided into bounded panels
no wider than two thermal-speed units, and explicitly split at the density
peak and transformed H.1 branch energies (0.1 eV and 500 keV). The omitted
Gaussian tails are negligible at double precision. This prevents the
adaptive integrator from stepping over a narrow displaced peak.

Independent fixed-order Gauss-Legendre integration verifies the corrected
values. The relative-speed density normalizes to one for drift ratios from
zero through 1000. At \(T_p=0.1\) eV and \(E_b=1000\) eV, tail cutoffs of 8,
10, and 12 thermal units agree to double precision; the largest reported
relative adaptive-quadrature error over the regenerated comparison grid is
\(1.099\times10^{-9}\). At \(T_p=100\) eV, the stationary-target integral is
\(4.4600442\times10^{-14}\) m³/s and agrees with a separate direct
Maxwellian-speed integral; changing to a \(10^{-8}\) eV beam changes the
result by less than \(2\times10^{-11}\) relative. In the cold-ion limit,
\(T_p=10^{-4}\) eV and \(E_b=1000\) eV gives
\(7.66145890\times10^{-14}\) m³/s, within \(3\times10^{-8}\) relative of the
finite-beam kernel \(\sigma_v^{H.1}(v_b)\). The velocity-to-energy conversion
is independently checked by reconstructing \(E_b=m_u v_b^2/(2e)\).

The regenerated comparisons use beam energies 0.1, 1, 4.48, 10, 100, and
1000 eV. The 4.48 eV point represents the molecular-hydrogen dissociation
energy scale. The displayed H.1/H.3/Janev comparisons are restricted to
\(y=\sqrt{E_b/T_p}\le10\); higher drift ratios remain in the CSV and the
separate quadrature-robustness data, rather than being presented as primary
plasma comparisons. The temperature grid spans 0.1–4000 eV, including low
detached-plasma conditions and the 1–2000 eV principal range. Here \(E_b\) is
the neutral beam energy relative to local ion flow, not the neutral's birth
energy.

Within the displayed \(y\le10\) conditions, H.1 Maxwellian averages and H.3
agree to within 1.1361% over \(T_p=1\)–2000 eV, and 1.2989% when extended to
4000 eV. At \(T_p=100\) eV and \(E_b=100\) eV, the H.1 integral is
\(5.12556\times10^{-14}\) m³/s and H.3 is \(5.10123\times10^{-14}\) m³/s, a
+0.4769% difference. The maximum absolute H.1/Janev difference over the
displayed 1–2000 eV range is 4.0332% (also the maximum through 4000 eV).
Janev is the historical implementation reference, not necessarily the
preferred physical reference.

The source reports H.3 maximum and mean relative fit errors of 1.1026% and
0.3105%, but gives no domain for those statistics. The largest observed
H.1-integral/H.3 difference slightly exceeds the reported maximum. This is
not attributable to the implemented polynomial sums (which match independent
direct sums to floating-point precision) or to the numerical quadrature
estimate. It is a small difference between independently represented fits
and/or their conventions; the absent source validity domain prevents a
stronger conclusion. The selected temperatures and beam energies are
comparison conditions, not source-established fit limits.

### Comparison with Janev

The existing Janev evaluator clips its temperature and neutral beam energy to
0.1–20.1 keV. All plotted Janev comparison points lie inside that interval.
Within the plotted temperature range and at the six listed beam energies,
the H.3/Janev relative difference ranges from -3.6962% to +3.6597% overall.
These differences compare distinct rate fits; they are not integration
errors. The updated H.3 fit was specifically introduced to better match H.1
and improve energy conservation.

The equivalence of \(E_b\) to a neutral laboratory beam energy evaluated in
the ion rest frame is the convention used for the H.1 integration, and it
produces rate-level consistency at approximately the published fit-error
scale. The H.3 entry itself does not explicitly state the beam-energy mass or
frame. This numerical comparison supports, but does not prove, that
interpretation.

### Local ADAS data inventory

The bundled ADAS directory contains `scd12_h.dat`, `acd12_h.dat`, and
`pec12_h_pju_h0.dat`; no data were downloaded for this assessment. The ADF11
SCD and ACD headers identify hydrogen and “SUMMERS ET AL 1996”. KN1DPy reads
their 24-point electron-density and 29-point electron-temperature grids as
effective ionization and recombination coefficients, respectively, in
cm³/s, then converts the returned rates to m³/s. Their independent variables
are \(n_e\) and \(T_e\), not relative collision energy or neutral beam speed.
They do not represent a total resonant ground-state \(p+\mathrm{H}(1s)\)
charge-exchange rate.

The ADF15 `pec12_h_pju_h0.dat` file contains 132 H + 0 photon-emissivity
blocks: 66 `EXCIT` and 66 `RECOM` line/transition-specific coefficients, each
tabulated against \(n_e,T_e\). KN1DPy selects the Ly-alpha and Balmer-alpha
excitation/recombination blocks and converts their cm³/s coefficients to
m³/s. These state- and line-selective photon-emissivity coefficients are not
a total charge-exchange coefficient. The local ADF15 metadata identifies
producer Martin O'Mullane and a production date, but does not identify a
specific total-CX reference. No total resonant ground-state hydrogen CX
dataset is present in the bundled ADAS files, so a scientifically meaningful
HYDHEL/ADAS rate comparison cannot be made from the current local inventory.
Selecting an external ADAS CX dataset remains a separate review item.

## Outputs and remaining scientific questions

Run the reproduction script from the repository root:

```powershell
.\.venv\Scripts\python.exe -m scripts.plot_hydhel_h2_h3_cx
```

It creates four figures and five CSV files under ignored
`Results/hydhel_h2_h3_cx/`: H.2/H.3 at 0.1 eV, H.3/Janev rates and their
relative difference, H.1 Maxwellian-integrated rates compared with H.2/H.3
and Janev, plus the H.1 quadrature-robustness cases. Comparison CSVs retain
all values, including the high-drift cases omitted from the primary plots.
They also record quadrature estimates, drift ratios, and the local-flow
energy convention.

Remaining source and physical questions:

- Establish the H.3 beam-energy reference mass and frame from authoritative
  database documentation or scientific review.
- Establish physically supported H.2/H.3 validity intervals and behavior
  outside them. Do not copy Janev's clipping limits without evidence.

## Atomic solver integration status

The optional `kinetic_h.cx_rate` configuration defaults to `"janev"` and
accepts `"hydhel"`. With `"hydhel"` and the full atomic `H_P_CX` operator,
the existing collision-matrix construction uses the H.1 kernel
\(\sigma(g)g\) at physical relative speed \(g=v_{\rm th}v_v\). Dividing this
kernel by \(v_{\rm th}\) preserves the matrix's normalized-velocity
convention. H.1 maps speed to
\(E_{\rm ref}=\tfrac12(1\ {\rm amu})g^2/e\), including its zero-speed limit.
The Maxwellian ion distribution and the solver's momentum and energy
calculations continue to use the physical isotope mass
\(m_{\rm species}=\mu\,m_{\rm H}\); no second isotope multiplier is applied
to H.1. Applying the hydrogen data to deuterium is an isotope-transfer
approximation, not a deuterium-specific database fit.

The solver-facing H.3 simple-rate path now uses the reviewed reference-mass
convention
\[
T_{\rm ref}=T_i\frac{1\ {\rm amu}}{\mu m_{\rm H}},\qquad
E_{b,\rm ref}=\frac{(1\ {\rm amu})|\mathbf v_n-\mathbf U_i|^2}{2e}.
\]
With \(v_{\rm th}^2=2eT_{\rm norm}/(\mu m_{\rm H})\), the beam-energy
argument can equivalently be computed from the normalized neutral-ion
relative velocity. These relations avoid applying the isotope factor twice;
the physical mass remains in the distribution and moments. The H.3
temperature-mass and beam-energy conventions themselves are not explicit in
the source, so this is a reviewed transfer convention rather than a source
statement. After converting both physical arguments, the solver-facing path
clips \(T_{\rm ref}\) and \(E_{b,\rm ref}\) to 0.1–20,100 eV. This is the
approved implementation convention adopted for consistency with the existing
Janev simple-CX path; it is **not** a published H.3 validity interval or
boundary rule. The standalone H.3 polynomial evaluator is unchanged and
continues to require positive finite inputs without clipping. There is no H.2
fallback or runtime Maxwellian quadrature.

The same model selection reaches `kn1d`, `kn1d_lite`, and the TORAX-facing
source configuration. The default remains Janev. The simple operator's gain
and loss, normalization, particle conservation, cache invalidation, and
physical moment calculations are unchanged. The actual isotope mass remains
in the velocity distribution and physical moments; no additional isotope
factor is applied inside H.3.

### Approved H.3 clipping assessment

The reproducible command

```powershell
.\.venv\Scripts\python.exe -m scripts.assess_hydhel_simple_cx_clipping
```

compares clipped H.3 with the independently integrated H.1 Maxwellian rate
at the unclipped equivalent-hydrogen arguments. It writes 40 cases to ignored
`Results/hydhel_simple_cx_clipping/clipping_assessment.csv`. The tested
physical ion temperatures are 0.3, 0.5, 1, 5, and 10 eV; the tested physical
neutral beam energies relative to local ion flow are 0, 0.01, 0.1, and 1 eV.
For isotope mass \(m_s=\mu m_{\rm H}\), both arguments are scaled by
\(m_{\rm ref}/m_s\), where \(m_{\rm ref}=1\) amu. The 1-amu H.1 integral uses
the same converted \(T_{\rm ref}\) and the true, unclipped beam energy. These
are comparison conditions, not source-established H.3 fit limits.

Across each four-energy set, the maximum absolute H.3/H.1 relative difference
occurs at zero beam energy:

| Physical \(T_i\) (eV) | H maximum \(|\Delta|\) (%) | D maximum \(|\Delta|\) (%) |
|---:|---:|---:|
| 0.3 | 9.73 | 17.52 |
| 0.5 | 5.75 | 11.49 |
| 1 | 2.44 | 5.75 |
| 5 | 0.86 | 0.97 |
| 10 | 0.74 | 0.86 |

This assessment quantifies the adopted approximation against a distinct
representation, not an H.3 implementation error. The source does not state
the validity domain for its reported 1.1026% maximum fit error; therefore
these low-temperature differences cannot be interpreted as a violation of
that statistic. In particular, the larger D differences arise after mapping
to half the H reference temperature and beam energy at the same physical H/D
conditions.

The practical minimum physical plasma ion temperature in our applications is
approximately 0.3 eV. Room-temperature neutral populations
(\(k_BT\simeq0.0259\) eV at 300 K) provide additional cold-neutral context,
but their birth energy is not the operator's beam argument: \(E_b\) is formed
from the neutral velocity relative to the local ion flow. The analysis does
not claim a validated H.3 rate for room-temperature source populations.

### Atomic mesh consistency

The atomic spatial-mesh refinement proxy now follows `cx_rate`: Janev
continues to use its existing `sigmav_cx_h0` call, while HYDHEL uses H.3 at
the corresponding 1-amu equivalent temperature and energy. The physical
temperature and minimum-speed energy are converted before applying the same
0.1–20,100 eV solver convention. To preserve the existing mesh algorithm,
this proxy still uses the minimum radial thermal speed and assumes zero
plasma flow; it is a scalar-rate mesh estimate, not the full
velocity-dependent CX operator. HYDHEL itself does not alter molecular mesh
rates; a separately selected `kinetic_h2.h2_rate = "degas2"` uses its own
effective destruction rates in the molecular mesh estimates.

No molecular CX, default model, Janev implementation, physical constant,
regression reference, or collision-operator formulation was changed.
