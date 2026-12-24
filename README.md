# mAb-Bioreactor-Scale-up

**Dimensional analysis and scale-up of a monoclonal antibody process, shake flask to 250 L.**

A reproducible engineering analysis of what actually constrains a Chinese Hamster Ovary
(CHO) fed-batch process when you move it from the bench to a 250 L stirred tank — worked
from the Buckingham Pi theorem rather than from rules of thumb, with every number
computed in the notebook and every assumption stated.

---

## Why this exists

Most scale-up guidance is folklore: hold the tip speed under 1.5 m s⁻¹, shake the flasks
gently, keep the cells away from the impeller. This repository tests that folklore
numerically. Three of the results contradict it.

**1. A gently shaken flask is harsher than the production tank.**
Computed with the Büchs orbital-shaker correlation, 600 mL in a 2 L flask at 110 rpm runs
at ~110 W m⁻³ — about **twice** the specific power input of a 250 L tank at 50 W m⁻³. The
`V^(-2/3)` term means a *smaller* fill raises specific power input, which is the opposite
of most people's intuition. Cells are already in the rougher environment.

**2. Constant P/V is not just convention — it is the only criterion that preserves the
shear group.** Under geometric similarity, writing `N ∝ S^a` turns every dimensionless
group into a power of the scale factor `S`. Constant P/V sets `3a + 2 = 0`, which makes
the Kolmogorov-length exponent `−(3a+2)/4` *exactly zero*. η is invariant, so η/d_cell is
invariant. Of five candidate criteria, only this one holds the group that decides whether
a cell feels the turbulence at all.

**3. No criterion can hold every group at once.** The required exponents are
`a = −2` (constant Reynolds), `−1` (tip speed), `−2/3` (P/V), `−1/2` (Froude) and
`0` (mixing time). No two agree, so only `S = 1` satisfies them all. Scale-up is
impossible in the strict sense; the engineering question is only what you sacrifice.

The real constraint turns out not to be mechanical at all. It is a **mass-transfer
scissors**: oxygen supply scales with partial pressure (fix it by enriching), while carbon
dioxide removal scales with carrier-gas *moles* (fix it only with flow). Enrich to solve
oxygen and you starve CO₂ stripping. The window between them — roughly 0.02–0.05 vvm on
oxygen-enriched gas — is what the design has to hit.

---

## Headline numbers

| Quantity | Value | Note |
|---|---|---|
| Π₈ = η / d_cell at 50 W m⁻³ | **3.4** | > 1, so bulk turbulence cannot deform the cell |
| Margin to mechanical disruption | **~10⁶×** | operating 0.05 W kg⁻¹ vs 10⁵–10⁶ W kg⁻¹ |
| Scale factor, 2 L → 250 L | **S = 5.0** | 125× volume is 5× every length |
| Mixing time penalty | **×2.9** (to 15.7 s) | Damköhler 0.20 — affordable |
| Peak viable cell density | **23 × 10⁶ mL⁻¹**, day 11 | from the fed-batch kinetics |
| Peak kLa required | **4.9 h⁻¹** O₂-enriched, 36 h⁻¹ on air | air is not viable above ~5 × 10⁶ mL⁻¹ |
| kLa correlation spread | **> 1 order of magnitude** | measure it; do not predict it |

---

## Contents

A single self-contained notebook, `mAb_scaleup_250L_Run1.ipynb` (49 cells, 20 code cells),
which generates all four figures itself.

| Section | Covers |
|---|---|
| 1 | Dimensional analysis: 11 variables, 3 dimensions, 8 Pi groups |
| 2 | Geometric similarity and the scaling exponents; the impossibility result |
| 3 | What must not change, chosen in the cell's reference frame; Damköhler analysis |
| 4 | Is the flask gentler than the tank? Plus the cell-sorter test of Π₈ |
| 5 | Oxygen: OUR, required kLa, Monte Carlo over correlation uncertainty |
| 6 | Carbon dioxide: the flow-limited term most models omit |
| 7 | Bubbles, interfacial area, and why two spargers beat one |
| 8 | Seed train and clonal origin |
| 9 | Fed-batch growth kinetics: the trajectory that sets peak demand |
| 10 | CHO vs SP2/0 — a glycosylation decision, not an engineering one |
| 11 | Design summary and a measure-don't-predict protocol |
| 12 | Format comparison: stirred tank vs rocking (wave) bag; adherent formats |
| 13 | Scope and what is deliberately absent |

### Figures

| File | Shows |
|---|---|
| `scaleup_train_mint.png` | The scale-up train: what is held constant, what is allowed to drift |
| `scaleup_250L.png` | Kolmogorov scale, the three criteria, kLa demand, the O₂/CO₂ scissors |
| `fedbatch_kinetics.png` | Growth, viability, metabolites, titer, and the transient oxygen demand |
| `format_comparison.png` | Stirred single-use tank against a rocking bag |

---

## Running it

```bash
git clone https://github.com/christophergaughan/mAb-Bioreactor-Scale-up.git
cd mAb-Bioreactor-Scale-up
pip install numpy matplotlib
jupyter notebook mAb_scaleup_250L_Run1.ipynb
```

Or open directly in Google Colab. Runtime is a few seconds on CPU. The Monte Carlo section
uses CuPy on a GPU when one is present (Runtime → Change runtime type → A100 GPU) and falls
back to NumPy otherwise; at the default 2 × 10⁵ draws the difference is not noticeable.

No data files, no credentials, no external services. Every number is computed from the
equations in the notebook.

---

## Core equations

```
Power                P  = Po ρ N³ D⁵
Specific power       ε̄  = (P/V)/ρ
Kolmogorov length    η  = (ν³/ε̄)^(1/4)
Shear group          Π₈ = η / d_cell                      ← governs free suspension
Mixing time (95 %)   θ₉₅ = 5.9 T^(2/3) ε̄^(-1/3) (D/T)^(-1/3)
Oxygen demand        OUR = q_O₂ X
Required transfer    kLa = OUR / (C* − C_L)
Achievable transfer  kLa = A (P/V)^a v_s^b                ← A, a, b sampled, not assumed
Shake flask          P/V = Ne′ ρ n³ d⁴ V^(-2/3)
Carbon dioxide       pCO₂ = gas-side (flow-limited) + liquid-film term
```

---

## Scope and limitations

Stated plainly, because a polished analysis invites more trust than it has earned:

- **Geometry defaults are generic.** `Po = 1.3`, `D/T = 0.38`, `H/T = 1.5`. Set these to
  your actual vessel — an elephant-ear impeller runs nearer `Po ≈ 0.3–0.8`.
- **The growth-kinetics parameters are literature-typical, not fitted to any clone.** The
  shape of the trajectory is instructive; the absolute numbers are placeholders until you
  have your own growth, uptake and productivity data.
- **These are vessel-averaged correlations, not computational fluid dynamics.** Local
  energy dissipation near the impeller tip runs roughly an order of magnitude above the
  mean, and bubble-rupture dissipation higher still. For free suspension the Π₈ margin is
  wide enough that averages suffice; for microcarriers it is not.
- **Π₈ is necessary but not sufficient.** A cell sorter reaches Π₈ ≈ 0.04 at 10⁶ W kg⁻¹
  and cells survive, because exposure lasts tens of microseconds. Damage needs intensity
  *and* duration; the notebook adds specific energy dose as a second group.
- **Non-geometric similarity breaks the Section 2 algebra.** Real vessel families are not
  geometrically similar; redo the exponents if yours is not.
- **Not covered:** heat transfer (forgiving at 250 L, binding above ~2,000 L), medium and
  feed design beyond the glucose strategy, foam and antifoam (which can cut kLa by ~25 %).

---

## References

- Chung CH, Mirakhur B, Chan E, Le QT, Berlin J, Morse M, Murphy BA, Satinover SM, Hosen J, Mauro D, Slebos RJ, Zhou Q, Gold D, Hatley T, Hicklin DJ, Platts-Mills TAE. Cetuximab-induced anaphylaxis and IgE specific for galactose-alpha-1,3-galactose. *New England Journal of Medicine*. 2008;358(11):1109-1117. doi:[10.1056/NEJMoa074943](https://doi.org/10.1056/NEJMoa074943). PMID: 18337601.
- Dutta S, Kumar V, Singh A, et al. Bioprocess strategies for enhanced performance in single-use bioreactors for biomolecule synthesis: A biokinetic approach. *Food Bioengineering*. 2024;3(3):337-351. doi:[10.1002/fbe2.12104](https://doi.org/10.1002/fbe2.12104).
- Godoy-Silva R, Chalmers JJ, Casnocha SA, Bass LA, Ma N. Physiological responses of CHO cells to repetitive hydrodynamic stress. *Biotechnology and Bioengineering*. 2009;103(6):1103-1117. doi:[10.1002/bit.22339](https://doi.org/10.1002/bit.22339).
- Hu W, Berdugo C, Chalmers JJ. The potential of hydrodynamic damage to animal cells of industrial relevance: current understanding. *Cytotechnology*. 2011;63(5):445-460. doi:[10.1007/s10616-011-9368-3](https://doi.org/10.1007/s10616-011-9368-3).
- Kim J, Luo H, White WI, Rees WA, Venkat RV, et al. Impact of Fc N-linked glycans on in vivo clearance of an immunoglobulin G1 antibody produced by NS0 cell line. *mAbs*. 2020;12(1):1844928. doi:[10.1080/19420862.2020.1844928](https://doi.org/10.1080/19420862.2020.1844928).
- Nienow AW. Reactor engineering in large scale animal cell culture. *Cytotechnology*. 2006;50(1-3):9-33. doi:[10.1007/s10616-006-9005-8](https://doi.org/10.1007/s10616-006-9005-8). PMID: 19003068.
- Singh V. Disposable bioreactor for cell culture using wave-induced agitation. *Cytotechnology*. 1999;30(1-3):149-158. doi:[10.1023/A:1008025016272](https://doi.org/10.1023/A:1008025016272).
- Wierzchowski K, Pilarek M. Mass transfer characteristics in disposable rocking bioreactors: A critical review and quantitative data catalogue. *Chemical Engineering Journal*. 2024;499:155966. doi:[10.1016/j.cej.2024.155966](https://doi.org/10.1016/j.cej.2024.155966).

Nienow (2006) is the spine of the hydrodynamic argument and was read in full; the others
are cited from their abstracts and records.

---

## Related

- [ProteinA-Column-Chromatography-Scale-up](https://github.com/christophergaughan/ProteinA-Column-Chromatography-Scale-up) — the downstream capture step for the same process.

---

## Author

**Christopher Gaughan, Ph.D.**
AntibodyML Consulting LLC · [antibodyml.io](https://antibodyml.io) · clgaughan@antibodyml.io

Computational antibody developability, bioprocess engineering, and the space between
AI-designed sequences and manufacturing reality.

## License

MIT
