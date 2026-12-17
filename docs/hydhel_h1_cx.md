# HYDHEL H.1 hydrogen charge exchange

## Source and redistribution

This standalone evaluator implements reaction 3.1.8, resonant ground-state
hydrogen charge exchange \(p+\mathrm{H}(1s)\rightarrow\mathrm{H}(1s)+p\),
from D. Reiter, *The data file HYDHEL: Atomic and Molecular Data for EIRENE*,
version January 13, 2020. The coefficient source is H.1, printed page 57
(PDF page 68). The supplied PDF is a local reference and is not included in
the repository.

The [Forschungszentrum Jülich Impressum](https://www.eirene.de/old_eirene/html/impressum.html)
states that redistribution of excerpts for pedagogical, scientific, or private
purposes is permitted with source attribution, unless the relevant location
states otherwise. No contrary notice was found on the inspected HYDHEL cover
or reaction entry. The local coefficient excerpt includes attribution and
source page references; this finding is not a claim about commercial-use
permission.

## Fit and physical conventions

Let \(E_{\rm lab}\) be the tabulated laboratory energy in eV. The source gives
threshold \(E_{\rm th}=0\), `Mcross=1.0 amu`, a main-fit interval from 0.1 eV
through 500,000 eV, and low- and high-energy asymptotes. All logarithms are
natural. The source polynomials produce \(\ln(\sigma/\mathrm{cm}^2)\):

\[
\ln(\sigma/\mathrm{cm}^2)=
\begin{cases}
\sum_{i=0}^{2} a_i^{\rm low}(\ln E_{\rm lab})^i,
    & 0<E_{\rm lab}<0.1,\\
\sum_{i=0}^{8} a_i(\ln E_{\rm lab})^i,
    & 0.1\le E_{\rm lab}\le 500000,\\
\sum_{i=0}^{2} a_i^{\rm high}(\ln E_{\rm lab})^i,
    & E_{\rm lab}>500000.
\end{cases}
\]

The returned cross section is \(\sigma_{\mathrm{m}^2}
=10^{-4}\exp(\ln(\sigma/\mathrm{cm}^2))\). Coefficients, their source
precision, and the metadata are stored in
[`h1_cx_h0_data.py`](../KN1DPy/rates/hydhel/h1_cx_h0_data.py).

Published coefficients in ascending polynomial-power order:

| Branch | Coefficients |
|---|---|
| Main | `[-3.274123792568e+01, -8.916456579806e-02, -3.016990732025e-02, 9.205482406462e-03, 2.400266568315e-03, -1.927122311323e-03, 3.654750340106e-04, -2.788866460622e-05, 7.422296363524e-07]` |
| Low | `[-3.294589600000e+01, -1.713112000000e-01, 0.000000000000e+00]` |
| High | `[-5.787734011000e+01, 7.671416829000e+00, -5.208376804000e-01]` |

The source's `Mcross=1 amu` is the reference mass used to convert a physical
relative speed \(g\) to its tabulated energy:

\[
E_{\rm lab}[\mathrm{eV}]
=\frac{\tfrac12(1\ \mathrm{amu})g^2}{e},
\quad
1\ \mathrm{amu}=1.66053906660\times10^{-27}\ \mathrm{kg},
\quad
e=1.602176634\times10^{-19}\ \mathrm{J/eV}.
\]

It is not the physical mass of every isotope and is not the two-body reduced
mass. In particular, the p-H reduced mass is approximately 0.5 amu; that
quantity does not replace the source's `Mcross`. HYDHEL H.1 is proton-hydrogen
data, not a separate deuterium fit. The evaluator's speed form accepts the
physical relative speed directly and uses the source's one-amu reference;
it has no isotope argument or implicit H/D rescaling.

The existing solver uses `mu=1` for H and `mu=2` for D, with its velocity
normalization based on `mu * H_MASS`; `H_MASS` is
`1.6726231e-27 kg`. The existing Janev CX routine accepts energy directly and
the kinetic code derives relative energy with `H_MASS` and the repository's
legacy eV constant. At a fixed relative speed, that convention gives an
energy about 0.728% above the HYDHEL one-amu reference. The Janev function
does not declare a separate reduced-mass argument. These conventions are
recorded; Janev's implementation remains unchanged. The HYDHEL solver call
instead derives the reference energy from the physical
relative speed, using the source's 1-amu mass. The solver's actual H/D mass
continues to determine `vth` and the ion Maxwellian; transferring p-H data to
D is therefore an equivalent-relative-velocity approximation. Janev's
energy convention is unchanged.

## API behavior

```python
from KN1DPy.rates.hydhel import (
    sigma_cx_h0_hydhel,
    sigma_v_cx_h0_hydhel,
)
```

`sigma_cx_h0_hydhel(E_lab_eV)` evaluates the source branches and returns
\(\mathrm{m}^2\). Inputs must be real, finite, and nonnegative. At exactly
zero, the published low-energy asymptote diverges:

\[
\sigma(E)\propto E^{-0.1713112}\rightarrow+\infty.
\]

That is not the zero-speed collision limit. Since
\(E_{\rm lab}\propto g^2\),

\[
\sigma(g)g\propto g^{1-2(0.1713112)}
=g^{0.6573776}\rightarrow0.
\]

`sigma_v_cx_h0_hydhel(g_m_s)` evaluates this kernel in log space and returns
exactly zero at \(g=0\), in \(\mathrm{m}^3\,\mathrm{s}^{-1}\). Scalar inputs
return Python floats; array inputs preserve their shape. No energy clipping
is used.

The standalone evaluator is selected for the full atomic `H_P_CX` operator
with `kinetic_h.cx_rate = "hydhel"`. The zero-speed `sigma(g)*g` helper keeps
the full collision kernel finite without evaluating `0 * inf`. The simple
operator remains Janev-only pending review of the H.3 low-energy boundary;
the mesh refinement estimate also retains its Janev CX proxy. See
[`hydhel_h2_h3_cx.md`](hydhel_h2_h3_cx.md) for the operator and boundary
status.

## Numerical comparison

The H.1 main coefficients are exactly the same published coefficient values
used by the existing Janev polynomial. The H.1 PDF transcription and Janev
implementation have distinct documentary citations (Reiter's 2020 HYDHEL
entry and the Janev 1987 book, respectively), but the exact coefficient
identity means the perfect numerical agreement is not independent
cross-database validation. The H.1 entry itself does not identify a separate
experimental source for these coefficients, so independent underlying
scientific provenance cannot be established from the inspected records.

Outside that common range, the Janev implementation clips its input to
0.1–20.1 keV, so its returned flat values are not a valid Janev prediction
there. The comparison plots only label its in-range values as valid. HYDHEL's
low branch gives a rising cross section toward zero energy, while its
high-energy branch continues beyond 500 keV.

The coefficient branches are numerically continuous to their published
precision:

| Boundary | Left branch \(\sigma\) (m²) | Right branch \(\sigma\) (m²) | Relative jump |
|---:|---:|---:|---:|
| 0.1 eV | low: `7.296093079471e-19` | main: `7.296111150007e-19` | `+2.4767414e-6` |
| 500 keV | main: `4.295989253920e-25` | high: `4.295989055323e-25` | `-4.6228321e-8` |

Selected main/asymptote outputs are:

| \(E_{\rm lab}\) (eV) | \(\sigma\) (m²) |
|---:|---:|
| \(10^{-8}\) | `1.1541673005e-17` |
| 0.1 | `7.2961111500e-19` |
| 13.6 | `4.4595920961e-19` |
| 100 | `3.1434441364e-19` |
| 1,000 | `1.7440776585e-19` |
| 20,100 | `4.9930381752e-20` |
| 500,000 | `4.2959892539e-25` |
| 1,000,000 | `5.2343252065e-27` |

The reproducible script is
[`plot_hydhel_h1_cx.py`](../scripts/plot_hydhel_h1_cx.py). It writes three
requested comparison figures, a high-energy transition detail, and CSV files
for the cross-section curve, valid-range relative difference, low-energy
kernel, representative values, branch checks, actual evaluator behavior, and
same-speed energy conventions under ignored `Results/hydhel_h1_cx/`. The
focused evaluator-behavior plot calls both production evaluators over energies
below and above Janev's range. It shows the Janev evaluator's clipped output
and HYDHEL's source branches; its dotted, unclipped polynomial curve is a
diagnostic calculation, not output from the Janev evaluator and not a
validity claim outside the Janev fit interval.

The database-energy comparison feeds identical \(E_{\rm lab}\) values to both
cross-section evaluators. A separate physical-speed comparison converts the
same relative speed using each convention: at \(g=138913.88\ \mathrm{m/s}\),
HYDHEL's one-amu energy is 100 eV, while KN1DPy's legacy `H_MASS`/`Q`
conversion gives 100.727694 eV. The corresponding cross sections are
`3.1434441e-19 m²` and `3.1380475e-19 m²`, respectively (`-0.17168%` for
Janev relative to HYDHEL). This is an energy-axis convention effect, not a
difference between the polynomial coefficients. It does not resolve how a
future D-specific solver call should map onto HYDHEL.

Run the reproduction script from the repository root:

```powershell
.\.venv\Scripts\python.exe -m scripts.plot_hydhel_h1_cx
```

The source fit reports a maximum error of \(2.25\times10^{-3}\); comparisons
to Janev outside their shared interval are not used to infer fit accuracy.

Verification used 32 H.1 test cases plus the existing atomic reaction and CX
baseline coverage: **66 targeted tests passed** after the independent
clipping and same-speed checks were added. The full `.venv` suite
reported **302 passed, 13 pre-existing failures, and 17 existing warnings**;
all 48 regression snapshots passed. The failures remain the 12 known velocity
geometry validation cases and the existing energy-bin normalization assertion.
No new warning or regression-reference change was observed. The complete run
command was `.\.venv\Scripts\python.exe -m pytest -q`.

## Remaining questions

- HYDHEL H.1 is specific to p-H. No deuterium-specific coefficient or
  isotope-mass prescription is supplied by this entry; application to D is
  an isotope-transfer approximation.
- The atomic mesh refinement estimator still uses Janev's CX rate when the
  HYDHEL full operator is selected. Assess a data-model-consistent mesh proxy
  before integrated scientific verification.
- Standalone H.2/H.3 rate evaluators are now implemented and documented in
  [`hydhel_h2_h3_cx.md`](hydhel_h2_h3_cx.md). H.3 reference conventions and
  low-energy handling remain open for the simple operator.
