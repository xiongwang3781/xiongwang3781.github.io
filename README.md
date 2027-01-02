# Xiong Wang — Academic Homepage & Scientific Product Showcase

Zero-build, bilingual (**EN / 中文**), data-driven academic homepage designed for GitHub Pages (`https://xiongwang3781.github.io/`).

## Directory Structure

```text
xiongwang3781.github.io/
├── index.html                   # Main homepage shell (renders from data/*.json)
├── Griggs_CUGW_blank.html       # Offline browser-based CUGW 5 GPa Griggs data reduction & figure studio
├── cv.html                      # Public privacy-safe A4 printable academic CV
├── favicon.svg                  # Site icon
├── .nojekyll                    # Bypass Jekyll processing on GitHub Pages
├── .github/workflows/deploy.yml # Zero-build GitHub Pages deployment workflow
├── assets/
│   ├── css/style.css            # Editorial design system & responsive layout
│   ├── js/app.js                # Bilingual UI, filtering, 3D modal & media lightbox
│   └── img/                     # Field photograph & portrait
├── data/
│   ├── profile.json             # Bio, research areas, grants, appointments, education
│   ├── publications.json        # Journal papers & open datasets
│   └── products.json            # One featured entry for the AIMER platform
├── products/                    # Each product lives in its own isolated folder
│   ├── hthp-3d-suite/           # 5 GPa Griggs 3D model and assembly GIFs
│   ├── griggs-data-reduction/   # Preview asset for Griggs_CUGW_blank.html
│   └── vpsc-amphibole/          # VPSC8 hornblende microstructure animations (4 GIFs)
└── AIMER/                       # Browser-based Rock Deformation Lab and original scripts
```

## AIMER · Rock Deformation Lab

**AI** for **M**icrostructure **E**volution and **R**heology. The French
verb *aimer* means “to love” or “to like”.

The desktop and mobile menus scroll to the same homepage card. Its single
launch button opens [AIMER](AIMER/) on this domain. The lab header and
footer link back to the academic homepage. Original standalone tool URLs
still work.

Serve `/AIMER/` to run the repository copy. The bilingual lab uses built-in browser modules, SVG
and Canvas. No MATLAB, package manager, build step or data upload is required.
The original .m files are preserved for reference. They are not loaded by the lab.

| Link | Input and interpretation |
| --- | --- |
| [Deformation Mechanism Maps](AIMER/#map) | Overlay diameter (μm) and differential stress (MPa) as `GrainSize,Stress`. For calcite use `GrainSize,EquivalentStress` in the same units. Click the map to inspect the fastest mechanism and component rates. |
| [Flow Law](AIMER/#flow-law) | Search the parameter table, inspect an equation and its sources, or compare up to five terms. Use the parameter plot to explore stress exponent n and activation energy Q. |
| [Piezometers](AIMER/#piezometer) | Filter published methods by mineral and measurement, calculate stress in MPa, and export the selected catalog as CSV or its references as RIS. Calibrations with different grain statistics, resolution or stress measures remain separate. |
| [Finite strain](AIMER/#strain) | Vertical shortening followed by simple shear, conserving area. The animation interpolates parameters, not physical time. |
| [Lithospheric strength](AIMER/#strength) | A two-layer teaching model with frictional failure and dislocation creep. Compare normal and reverse faulting, a prescribed geotherm, peak strength and vertically integrated strength. |
| [Microstructures · EBSD](AIMER/#ebsd) | PyMTEX reads Oxford Instruments Channel 5 `.ctf` files only. Reconstruct grains for scans, export areas and equivalent diameters, and inspect a Cartesian axis on an upper-hemisphere equal-area projection. No symmetry expansion or ODF fitting. Limit of 25 MB and 150,000 indexed points. |
| [Microstructures · grain shape](AIMER/#grains) | Import `diameter_um,angle_deg` with 2D long axes measured counterclockwise from +X, 0–180°. Each grain counts once. The default 240 grains are synthetic. |
| [VPSC simulation](AIMER/#vpsc) | Compare four precomputed VPSC8 runs, inspect relative slip activity and view separate hornblende animations. Download the [notebook](AIMER/AIMER-VPSC8.ipynb) to rerun with custom increments. Load its `aimer.csv` here. |
| [Griggs lab](AIMER/#griggs) | Open the CUGW data reduction studio or explore the [5 GPa Griggs assembly](AIMER/#apparatus) in 3D with WebGL. |

The first PyMTEX import downloads Pyodide 0.28.3, NumPy, SciPy and the
[PyMTEX](https://github.com/mtex-toolbox/pymtex) Python wheel (`mtex==1.0.0`)
from the optional `AIMER/runtime/` directory if bundled, or from jsDelivr and PyPI
when the local runtime is absent. Serve over HTTPS or localhost for the integrity
check. Try the built-in two-grain CTF at 10° and five pixels to reproduce two
48 μm² regions. PyMTEX applies its default CTF reference frame correction.

The VPSC8 notebook uses Linux, gfortran, NumPy and Matplotlib. It downloads the
pinned [LANL example](https://github.com/lanl/VPSC_code/tree/99ad39b8a869b600bd100238dbb88ae9ec8261cf/ex09_olivine)
or reads a local `VPSC_code/` directory. The open case starts from the closed
case's first saved state. Column positions 1, 2, 3 of the open run represent
modes 1, 3, 4 respectively. The example uses model stress units. See the
[VPSC license](AIMER/VPSC-LICENSE.txt).

Use comma or tab separated measurements. An optional header identifies the
columns. Files stay in the open page and reloading clears the session. SVG and
PNG include the current settings and map references. The map CSV distinguishes
probe, samples and grid using `source`. The `flow_law_doi` column identifies
the source or sources (separated by `|`). The grid uses 50 intervals per decade. Mineral selection keeps
separate controls and sample overlays until reload. Deep links select a
mineral but do not encode probe settings or uploaded data.

### Piezometers

[Meyers & Kohlstedt (2026)](https://doi.org/10.1029/2026JB034417) calibrated
San Carlos olivine at 1250 °C and 300 MPa in torsion. Choose the measurement protocol
before entering a diameter. Eq. 13 uses the [mean equivalent circle diameter](AIMER/#piezometer?method=ol-torsion)
with a 4/π correction. Eqs. 14–15 use [grain intercepts](AIMER/#piezometer?method=ol-torsion-li)
at 10° or [subgrain intercepts](AIMER/#piezometer?method=sg-torsion-li) at 1° with a
factor of 1.5. Enter a corrected mean directly or paste individual uncorrected
measurements. Results include equivalent stress and shear stress. See the
[EBSD archive](https://doi.org/10.5281/zenodo.19289023).

For Carrara marble, distinguish [peak stress](AIMER/#piezometer?method=calcite-peak)
from [large-strain equivalent stress](AIMER/#piezometer?method=calcite-torsion).
These protocols use a number mean. The [pooled fit](AIMER/#piezometer?method=calcite)
uses an RMS diameter. The historical [rotation](AIMER/#piezometer?method=calcite-rotation)
and [migration](AIMER/#piezometer?method=calcite-migration) comparisons use the negative
slopes shown in Rutter (1995), Fig. 7. The printed Eq. 1 omits that sign.

[Olivine and orthopyroxene XRD](AIMER/#piezometer?method=sg-poly) shows seven
experiments in the [Goddard et al. (2023) preprint supplement](https://doi.org/10.22541/essoar.169755254.46171679/v1).
The export pairs the 60 reported peak stresses (S2) with interval averages (S3)
by experiment, sample, phase and reflection. Table headings resolve a swap
in the SI introduction. The separate S4 caption describes final stresses and
a 2° intercept prediction. Without its values and the full methods, the site
keeps this comparison separate from the 1° EBSD calibration.

The [catalog](AIMER/#piezometer) covers seven groups of microstructural, elastic and structural methods.
It tracks primary articles, supporting studies and labeled preliminary results, with a December 2026 search cutoff.
It is a curated collection and may omit studies. For a given material, observable and stress definition,
use the newest verified revision. Different protocols remain separate. For example, the
[2025 median-intercept proposal](https://doi.org/10.5194/egusphere-egu25-907) excludes grain boundaries,
whereas the [2020 calibration](https://doi.org/10.1029/2020GL090056) uses a 1° threshold and an arithmetic mean.
Stress and pressure estimates are in MPa. Depth uses m and GND density uses m⁻². Check calibration bounds and stress definitions before comparison.

Each entry links its displayed relation or protocol to the evidence used, including the equation,
table or figure when available. The CSV includes these audit fields. RIS contains distinct cited works.
The optical quartz branches use [Holyoke & Kronenberg, Fig. 10](https://doi.org/10.1016/j.tecto.2010.08.001)
for regimes 2–3 and the Bishop high-stress refit for regime 1. Both already include the apparatus correction.
The Cross EBSD workflow accepts GOS, diameter and border status for individual grains. It locates the knee of
the cumulative distribution before excluding grains on the map boundary.
[Johnson et al.](https://doi.org/10.1029/2026JB034882) give two all-grain perimeter fits in Eqs. 4–7
and harmonic diameter fits in Eq. 22 and Table 4. Only the 0.2 µm fit includes W1051.
The displayed log coefficient error excludes residual scatter. See the
[authors’ MTEX script and dataset](https://doi.org/10.6084/m9.figshare.31252141).

The [quartz compilation](https://doi.org/10.1016/j.jsg.2026.105674) uses 2D RMS sizes.
Axial and shear limits come from [Table S1](https://ars.els-cdn.com/content/image/1-s2.0-S019181412600060X-mmc1.xlsx).
Matching the nine Cross grain sizes to the original run IDs yields 36 axial size observations,
including repeats, and 20 shear observations. The app retains the printed coefficients.
For the [coesite and quartz TEM method](https://doi.org/10.2138/am-2025-10052), enter total
density in cm⁻² or paste intersection count, thickness (nm), line length (µm) and area (µm²)
per image. The calculation averages densities by area before applying the power law.
The article's rounded inputs and printed fits do not exactly reproduce its supplementary predictions.
For [wet halite](https://doi.org/10.1016/j.tecto.2004.10.002), Eq. 1 and Table 2 determine
the positive thermal term and the two sets of regression coefficients.
The [Platt models](https://doi.org/10.1016/j.jsg.2023.104987) use metres and pascals internally.
Their approximate grain-size curves use Appendix B for quartz, olivine and calcite and the
published Section 11 prefactor for feldspar.

The fabric-dependent quartz wattmeters follow [Tokle & Hirth](https://doi.org/10.1029/2020JB021475),
Eqs. 6 and 7 and the [authors’ code](https://doi.org/10.3929/ethz-b-000473283).
They use exp[(Q − Qg)/RT]. Printed Eq. 8 reverses this sign. For n = 3 the site uses
Table 1's 8.3 × 10⁻¹³, while the script uses 8.0 × 10⁻¹³. The [olivine growth correction](https://doi.org/10.1029/2020JB020415)
assumes a known constant P–T anneal and applies the grain-size calibration after reversing growth.

The quartz-in-zircon calculators use crystal-frame tensor components. The three relaxation
matrices were transcribed to six significant digits from [Gonzalez, Mazzucchelli, Angel & Alvaro
(2021), Data Set S2](https://doi.org/10.4121/14537856) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
All 45 S1 → S3 strain vectors reproduce to within 10⁻¹². With the tabulated stiffnesses,
the extreme pressures differ from the ranges in §5.2 by up to 1.7 MPa.
Inferring entrapment conditions requires additional constraints.

For HR-EBSD, supply a proper rotation mapping crystal to sample coordinates and six observable
Nye components. Olivine uses [pinv6](https://doi.org/10.1016/j.ultramic.2016.06.002) in the curvature basis.
Quartz uses [19 dislocation types](https://doi.org/10.1016/j.jsg.2017.12.012) with the edge/screw
weights of Eq. 8. The code sums absolute densities within families. Family contributions can
be nonunique. Neither density nor map-relative stress alone determines absolute paleostress.

The [Bai & Kohlstedt](https://doi.org/10.1016/0040-1951%2892%2990365-D) calculator uses
Eq. 2 directly with B = 0.00174 and s = 1.37. Multiply their Table 1 values by 10¹¹ to get m⁻².
The [original Taylor model](https://doi.org/10.1098/rspa.1934.0106) uses shear strain and available
glide length. The forest-density relation has a separate entry.
[Stipp et al.](https://doi.org/10.1029/2005JB003852), Fig. 8 reproduces the optical calibration.
The orthopyroxene calculator uses [Linckens et al., Eq. 2](https://doi.org/10.1016/j.epsl.2013.11.037)
with the original 1.5 intercept correction. The rounded transcription in Speciale et al. is shown for comparison.

For apparent calcite twin counts the [Rybacki et al.](https://doi.org/10.1016/j.tecto.2013.04.021)
calculator follows Eqs. 5–6, Fig. 6 and the abstract. The denominator in Eq. 7 would reverse the observed trend.
The [de Bresser](https://doi.org/10.1029/96JB01759) TEM models use Eq. 6 and the Table 4 polycrystal rows.
The printed prefactor in Eq. 8 is inconsistent with the stated SI density and Burgers vector, so it is omitted.

The [orientation method](https://doi.org/10.1029/2024JB030113) takes precomputed activities
and sample-frame partial molar strains for one independent exchange. It minimizes centered absolute
deviations with a trace-free tensor. The decoupled option compares user-supplied forward simulations.
The [6D fault-slip method](https://doi.org/10.1016/j.jsg.2026.105639) uses the stated unit length
of the six-vector. Slip lines alone leave both tensor signs admissible.

The [cubic-host models](https://doi.org/10.1016/j.lithos.2019.105218) implement Eqs. 5–7.
Use your own volume and axial ratios from equations of state and replace the illustrative relaxation
matrix with the one for the actual mineral pair, orientation and geometry. Relaxation acts on strain.
The inverse converts dimensionless inputs to microstrain.

Some calculators are conversions. Matched-reference halite scaling requires an actual density and
stress pair from comparable conditions. For tourmaline microboudins, paste one row per aspect-ratio
class with aspect ratio, fractured count and total count. The elastic matrix fit maximizes the grouped
binomial likelihood in [Matsumura et al., Eqs. 1, 7, 9 and 11](https://doi.org/10.1186/s40623-017-0669-4). Equation 2 converts the fitted parameter to MPa.

### Flow Law

The [catalogue](AIMER/#flow-law) covers the terms used in all twenty mechanism maps
and both ductile layers of the strength profile. It also includes additional
mineral and whole-rock fits. The 252 rows cover 20 mineral and 17 rock categories,
with 80 DOI records and 3 additional archival links. Alternative fits, estimates, extrapolation scenarios,
model inputs, inversions and proxies have separate entries. The collection is
selective. Check the linked experiments before using a fit in a model.

* [Hansen (1982)](AIMER/#flow-law?example=gr-h82-dry) compares Westerly granite,
  quartzites and diorite at 1 GPa. Equations 11, 13–16 of the
  [thesis](https://hdl.handle.net/1969.1/DISSERTATIONS-394859) use kcal/mol.
  The pooled dry fit is separate from the older catalogue entry for Westerly granite.
* [Mica and mica schist](AIMER/#flow-law?example=ms-power) uses the refits
  in [Tokle et al. (2023), Fig. 15](https://doi.org/10.1016/j.jsg.2023.104835).
  The two muscovite fits use the same data. The exponential expression is
  C σ² exp(α σ − Q/RT) with stress in MPa. Keep the two biotite orientations
  separate. The exponential terms are excluded from the n–Q plot.
* [An₅₀](AIMER/#flow-law?example=pl-lab22) uses three Newtonian fits at a fixed
  reference grain size of 10 µm. [An₆₀ regime I](AIMER/#flow-law?example=pl-lab98)
  converts the SI prefactor with a grain-size exponent of 2.7. This pooled
  diffusion fit includes residual melt. It is separate from the wet An₆₀ map.
* [Dry](AIMER/#flow-law?example=sil25-sc-2-295) and
  [wet](AIMER/#flow-law?example=sil22-sc-2-0.7) olivine normalizations in
  Silber et al. are alternatives. Choose one set of exponents per material.
  The DD05 experimental fits use grain-size classes. Only the separate
  compiled diopside map terms reconstruct a continuous size dependence.
* [Wet natural plagioclase](AIMER/#flow-law?example=pl-bai24) uses the
  [Baïsset et al. (2024)](https://doi.org/10.1016/j.jsg.2023.105010)
  abstract's dislocation law for water-added natural samples (≈0.29 wt% H₂O)
  in a Griggs-type apparatus at 1 GPa, 700–800 °C. No An content is
  assigned. This fit is kept separate from both synthetic An₆₀ terms.
* [Latest fits](AIMER/#flow-catalog) keeps all ties from the most recent lead
  publication year for each material, specified composition, mechanism, water variable and treatment
  in this catalogue. The lead source can be a compilation. Year alone does
  not indicate applicability. All versions restores older fits, model inputs,
  estimates and scenarios. Search by author or DOI across versions.
* [Low-temperature indentation](AIMER/#sly) compares 72 phase, temperature
  and model combinations from [Sly et al. (2023), Table 2](https://doi.org/10.1016/j.tecto.2023.229850).
  Each entry is a mean with one standard deviation. The four hardness
  conversions share the same indents. The calculator solves Eq. 3 on
  0 < σ ≤ σₚ with stresses in GPa and temperature converted to K.
  Select A, H* and σₚ from the published grid. A trial curve is conditional
  on these choices. Reproducing the authors’ lowest-RMSE envelopes in Fig. 4
  and Figs. S1–S15 requires the parameter sets referenced in Tables S5–S8.
* [Orléans quartz experiments](AIMER/#isto) compares 66 measurements at 1 GPa
  by temperature, material and water treatment. The data come from the
  accepted manuscripts of [Ghosh et al. (2022), Tables 2a–b](https://hdl.handle.net/10037/27586)
  and [Ghosh et al. (2024), Table 1](https://hdl.handle.net/10037/36586).
  All 30 stress–rate pairs from the 2024 manuscript were checked against
  Table 1, excluding two peak stresses and the blank OR116. The publisher's
  [Crossref record](https://api.crossref.org/works/10.1016/j.epsl.2024.118857)
  identifies the [corrigendum](https://doi.org/10.1016/j.epsl.2024.118857)
  for that article. Neither the [HAL record](https://insu.hal.science/insu-04649827v1)
  nor the [Norwegian archive](https://hdl.handle.net/11250/3683800) supplied
  its text. [Zenodo](https://doi.org/10.5281/zenodo.10800930) contains EBSD
  data. The 2024 observations remain excluded from calculations. The two Tana expressions
  share one calibration. Set fugacity independently in MPa. The 1500 MPa
  preset illustrates the calculation at a user-specified fugacity.
* [Ji, Li & Xu (2021)](AIMER/#ji-review) transcribes [Tables 2 and 3](https://doi.org/10.19762/j.cnki.dizhixuebao.2021034)
  for comparison only. Search by material, cited author or DOI, and filter by
  verification status. No rows feed the calculator. Original parameters and
  units take precedence where checked. For example, the En entry in pyroxene
  row 12 corresponds to Jd in [Moghadam et al. (2010), Table 2](https://doi.org/10.1093/petrology/egq006).
  The [Di–Jd comparison](AIMER/#flow-law?example=mo-di) uses natural logarithms
  for A and restricts predictions to the observed temperature and stress bounds.
  Di₂₅Jd₇₅ is omitted. Using the published ln A of +4.3 in Eq. 1 gives rates
  roughly 1500–9800 times those in Table 1. The check is reproducible in
  [flow-evidence.test.mjs](AIMER/flow-evidence.test.mjs).
  The [Simpson quartzite comparison](AIMER/#flow-law?example=qt-koch-wet)
  uses the unrounded stress exponents and activation enthalpies from
  [Koch et al. (1989)](https://doi.org/10.1029/JB094iB10p13975).
* The follow-up covered 94 previously unresolved rows, including 26 quartz
  rows. Eighteen have a complete equation or coefficients from primary evidence.
  Four match the cited fits, three differ, five are conversions from the same
  normalized law, five have alternate primary sources and one uses shear
  stress and shear rate. The remaining 76 retain separate evidence notes.
  Select **Follow-up**, **Incomplete** or **Quartz** in the comparison to
  export a subset with locators and additional source URLs. Direct abstracts
  and secondary comparisons are identified separately.
  [Chopra (1980), Table 4.3](https://doi.org/10.25911/5d66684b00956)
  gives the two wet dunite fits for 2.76–77. The author’s thesis also
  identifies the low-stress fit in 2.68 as wet, contrary to the dry label.
  [Luan (1989), Table 6.3](https://doi.org/10.25911/5d6f9e6ae9aab)
  supports n and Q in 2.01, but the prefactor is unresolved.
* [Quadrant quartzite](AIMER/#flow-law?example=qt-hansen) uses
  [Hansen (1982), Eq. 15](https://hdl.handle.net/1969.1/DISSERTATIONS-394859)
  with K = 0.035 and 41.3 kcal/mol. [Garnet](AIMER/#flow-law?example=grt-wj-alm)
  converts [Wang & Ji (1999), Table 1 and Eq. 3](https://www.researchgate.net/publication/263425121)
  for five compositions. For μ in GPa and melting temperature in K,
  A = exp(40.1)/(1000 μ)³ and Q = 32 R Tₘ/1000 in kJ/mol. Table 2
  bounds come from ductile entries with reported flow stress.
* Compare strain rates at a common stress, or switch to temperature versus
  flow stress at a prescribed strain rate. The plots keep each term separate.
  Intersections indicate equal rates for a pair and do not establish dominance.
* Select a row to see its formula, coefficient units, stress definition, recorded
  bounds and sources. Use MPa for stress, μm for size, K for temperature, GPa for
  pressure, kJ/mol for Q or H and cm³/mol for V. Water fugacity in MPa, OH content in
  H per 10⁶ Si and water in ppm by mass are separate variables. The prefactor A depends on these
  units and the exponents. A missing term is distinct from a measured zero.
* Dashed curves mark extrapolation beyond **recorded** bounds or assumed scenarios.
  Some ranges are incomplete. Fixed-temperature fits appear as single points in
  the temperature sweep. The Fangshan dolomite transition remains blank. The
  n–Q plot excludes H, C(T), diffusion-coefficient and exponential formulations.
* The [garnet amphibolite example](AIMER/#flow-law?example=amp-wang) uses
  [Wang et al. (2023), Eq. 1](https://doi.org/10.1029/2022GL102320), a bulk
  experimental fit. The [southern Tibet plagioclase](AIMER/#flow-law?example=wang-s1-2&view=stress)
  and [endmember](AIMER/#flow-law?example=wang-s1-1&view=stress) examples use
  [Wang et al. (2026)](https://doi.org/10.1130/G54469.1),
  [supplementary Table S1, v1](https://doi.org/10.1130/GEOL.S.33006923.v1).
  The Hbl row follows that table. The separate GRL fit has different A and Q.
* The stress–rate view offers 354 observations at their tabulated temperatures
  and within the visible stress range. These are comparison data from the
  underlying studies. They do not provide an independent validation.

| Example | Points | Source and treatment |
| --- | ---: | --- |
| [Tana quartzite](AIMER/#flow-law?example=qt-ghosh) | 22 | [Ghosh et al. (2022), Eq. 4 and Tables 2a–b](https://doi.org/10.1016/j.epsl.2022.117814), 0.1 wt% added water only |
| [Damaping dunite](AIMER/#flow-law?example=ol-zheng26) | 19 | [Jiang et al. (2026), Eq. 2 and Table 2](https://doi.org/10.16539/j.ddgzyckx.2025.00.031). Four hardening stages marked a are excluded. |
| [Water-unsaturated diopside](AIMER/#flow-law?example=di-li24) | 37 | [Li et al. (2024), Eq. 5 and Table 1](https://doi.org/10.1029/2024JB029472). Select a step to match structural water at the stress reading. |
| [Diopside with forsterite](AIMER/#flow-law?example=di-fo21) | 38 | [Ghosh et al. (2021), Eq. 4 and Table 1](https://doi.org/10.1029/2020JB019855). Uses the size at each step. Excludes KG-389 with missing size. |
| [Clinopyroxene and plagioclase](AIMER/#flow-law?example=cpxpl-as) | 42 | [Zhang et al. (2025), Eqs. 4–5 and Table 1](https://doi.org/10.1016/j.jsg.2025.105492). Highest-temperature observations retained outside the Q fit in each series. |
| [Fe-free forsterite](AIMER/#flow-law?example=fo-li26) | 37 | [Li et al. (2026), Eq. 4 and Table 2](https://doi.org/10.3390/min16090881). Select a stress step to match its temperature and estimated grain size. |
| [Olivine + clinopyroxene](AIMER/#flow-law?example=olcpx-10) | 38 | [Zheng et al. (2026), Tables 1–2](https://doi.org/10.3390/min16020218). Independent bulk fits at 10, 30 and 50 vol% Cpx. The comparison includes both end members from Table 2. |
| [Diopside](AIMER/#flow-law?example=di-dry-dis) | 27 | [Jiang et al. (2026), Table 1](https://doi.org/10.3390/min16030232), water-saturated runs |
| [Anhydrite](AIMER/#flow-law?example=anh) | 17 | [Dorner et al. (2014), Table 1](https://doi.org/10.5194/se-5-805-2014), converted indentation reference values |
| [Panzhihua gabbro](AIMER/#flow-law?example=gab-he-hot&view=stress) | 15 | [He et al. (2003), Table 2 and Eqs. 3–4](https://doi.org/10.1360/03yd9064), split at the experimental regime boundaries |
| [Gabbro](AIMER/#flow-law?example=gab) | 62 | [Zhou et al. (2012), Table 1](https://doi.org/10.1029/2011JB008646), time-corrected values excluding flags c, d and missing pairs |

The catalogue exports filtered parameters as CSV and deduplicated references as
RIS. The comparison exports SVG, 3× PNG and CSV including the probe, provenance,
units, flags and visible observations. **Copy comparison link** stores the
selection and conditions in the URL fragment. Uploaded files are excluded.
The [equations](AIMER/flow-laws.mjs), [references](AIMER/sources.mjs),
[observations](AIMER/flow-samples.mjs) and [plot functions](AIMER/flow-plot.mjs)
are local ES modules. Entries checked against GeoParams.jl link to the specific
revision and source line.

### Deformation mechanism maps

Most maps use 1–10,000 μm grain diameters. Two other inputs are described below. Mechanism boundaries mark equality
of the fastest rates. The brown vertical lines on the calcite map mark changes
of equation. Dashed contours show the dominant rate except on the dry
orthopyroxene map, where the total rate is the default.
The probe also reports their estimated sum. The plot domains include
extrapolations. They omit melting, brittle failure and phase transitions.

| Map | Calibration and interpretation |
| --- | --- |
| [Dry olivine](AIMER/#olivine) | [Warren & Hansen (2023)](https://doi.org/10.1146/annurev-earth-031621-063756), Table 1 and note c. HZK11 diffusion paired with dislocation-accommodated grain-boundary sliding, plus dislocation creep. |
| [Wet olivine](AIMER/#wet-olivine) | [Warren & Hansen (2023)](https://doi.org/10.1146/annurev-earth-031621-063756), Table 1, ppm H/Si rows, or [Hirth & Kohlstedt (2003)](https://doi.org/10.1029/138GM06), Table 1, constant C<sub>OH</sub> rows. |
| [Quartz](AIMER/#quartz) | Rutter & Brodie (2004), [grain-size-sensitive](https://doi.org/10.1016/j.jsg.2004.04.006) and [intracrystalline](https://doi.org/10.1016/S0191-8141%2803%2900096-8) fits at 300 MPa confinement. The fits differ in water conditions. Only the latter contains an explicit fugacity factor. Their sum is illustrative. |
| [Plagioclase](AIMER/#plagioclase) | Dry or wet synthetic anorthite at 300 MPa. [Rybacki & Dresen (2000)](https://doi.org/10.1029/2000JB900223), Table 2. |
| [Anorthite–diopside](AIMER/#an-di) | [Dimanov & Dresen (2005), Eq. 1 and Tables 3a–b](https://doi.org/10.1029/2004JB003431). Thirteen diffusion fits share eight dislocation fits by water treatment and composition. Use `Temperature_K,Stress` (K, MPa). The reciprocal temperature scale spans 1323–1523 K at 300 MPa. Sieve cutoffs are fixed by sample. |
| [Glaucophane and blueschist](AIMER/#blueschist) | [Hufford et al. (2026), Fig. 9](https://doi.org/10.1029/2025JB033622) compares glaucophane creep and glide with [Tokle et al. (2023), Eq. 5](https://doi.org/10.1029/2023JB026848). Use `NeckLength,EquivalentStress` for mean microboudin neck length (1–100,000 μm) and σ = 2τ (MPa). The three temperature presets are extrapolations. The sum only compares experiments on different materials. |
| [Dry labradorite](AIMER/#dry-an55) | [Bystricky et al. (2027), Eq. 1 and Tables 2–5](https://doi.org/10.1029/2026JB035272). [All Pl](AIMER/#flow-law?example=by27-all-pl-diff) pools PI-530, PB-308 and the final five PI-532 steps. Four individual fits offer free or fixed dislocation n. |
| [Dry plagioclase–clinopyroxene](AIMER/#pl-cpx) | Seven runs at 25, 50 or 75 vol% plagioclase. [PI-573](AIMER/#flow-law?example=by27-pi-573-t5-diff), PI-586 and PI-597 offer both regression choices. Use the number mean plagioclase diameter after deformation. [Original data](https://doi.org/10.5281/zenodo.24175114). |
| [Wet plagioclase An₆₀](AIMER/#wet-an60) | Synthetic labradorite with 0.3 wt% H₂O. [Rybacki & Dresen (2004)](https://doi.org/10.1016/j.tecto.2004.01.006), Table 1, p. 175. The [Flow Law comparison](AIMER/#flow-law?example=pl-diff) and the map share both parameter sets. Water content is implicit. The compiled experiments were unpublished and their temperature and stress limits remain unverified. |
| [Wet albite](AIMER/#wet-albite) | Ab₁₀₀ at 0.2 wt% H₂O. Offerhaus (2001) as compiled in [Rybacki & Dresen (2004), Table 1](https://doi.org/10.1016/j.tecto.2004.01.006). Original experimental bounds unverified. |
| [Protoenstatite and olivine](AIMER/#protoen-ol) | Seven dry runs at 300 MPa, including pure enstatite. [Bystricky et al. (2024), Tables 2 and 6](https://doi.org/10.1029/2023JB027699). The two terms share a run ID. Fixed p = 3 and dislocation n = 3.5. |
| [Orthoenstatite and olivine](AIMER/#orthoen-ol) | Five dry runs at 450 MPa from the same study, Tables 2 and 7. PI-561 lacks a diffusion fit and appears only in Flow Law. |
| [Dry diopside](AIMER/#diopside) | Pre-dried diopside at 300 MPa, 1323–1523 K. Both terms from [Dimanov & Dresen (2005)](https://doi.org/10.1029/2004JB003431) as compiled by [Bürgmann & Dresen (2008), Supplemental Table 1](https://doi.org/10.1146/annurev.earth.36.031207.124326). The diffusion grain-size dependence (p = 3) is reconstructed. |
| [Wet diopside](AIMER/#wet-diopside) | Same compilation and grain-size assumption, using both fits for as-received diopside assumed to be water saturated. The mechanism boundary depends on this assumption. |
| [Dry clinopyroxene](AIMER/#clinopyroxene) | [Bystricky & Mackwell (2001)](https://doi.org/10.1029/2001JB000333), Eq. 5, hot-pressed aggregate, both terms. The 300–430 MPa pressure range is recorded separately from the empty fixed-pressure field. |
| [Wet clinopyroxene](AIMER/#wet-clinopyroxene) | Water-saturated clinopyroxenite. [Hier-Majumder et al. (2005)](https://doi.org/10.1029/2004JB003414) for diffusion and [Chen et al. (2006)](https://doi.org/10.1029/2005JB003885) for dislocation creep. Coefficients from [Bürgmann & Dresen (2008)](https://doi.org/10.1146/annurev.earth.36.031207.124326), [Supplemental Table 1](https://www.annualreviews.org/deliver/fulltext/ea/36/1/ea.36.burgmann.all.pdf?itemId=/content/suppdata/10.1146/annurev.earth.36.031207.124326/1). |
| [Dry orthopyroxene](AIMER/#orthopyroxene) | Orthoenstatite, 450 MPa at 1200 or 1250 °C. [Bruijn & Skemer (2014)](https://doi.org/10.1002/2014GL060607), Table 1, Eqs. 3, 5, 8 and Fig. 3. The two inferred diffusion laws give alternative boundaries. |
| [Wet orthopyroxene](AIMER/#wet-orthopyroxene) | Hydrous enstatite. [Zhang et al. (2017)](https://doi.org/10.1002/2017JB014400) for diffusion and [Zhang et al. (2020)](https://doi.org/10.1029/2019GL085895) for dislocation creep. The extrapolation follows [Boneh et al. (2021)](https://doi.org/10.3390/min11090995), Fig. 11 and [Table S1](https://www.mdpi.com/2075-163X/11/9/995/s1). |
| [Calcite](AIMER/#calcite) | [Gilgannon & Herwegh (2025)](https://doi.org/10.5194/se-16-877-2025), Tables 4–5 and Eqs. 6–11. Compare composition-dependent diffusion and dislocation creep with two points from the [experimental compilation](https://doi.org/10.5194/se-16-877-2025-supplement). |
| [Bridgmanite](AIMER/#bridgmanite) | 25 GPa, 1900 K only. [Tsujino et al. (2022)](https://doi.org/10.1126/sciadv.abm1821), Eqs. 1–2 and Table S2, D111 fits with n = 3 or 3.5. Diffusion combines lattice and grain-boundary terms using [Yamazaki et al. (2000)](https://doi.org/10.1016/S0031-9201%2800%2900135-7). Low-stress rates are extrapolations. |

#### Reproducing the wet pyroxene maps

Each term is ε̇ = A σⁿ d⁻ᵖ fʳ exp[−1000 (E + PV)/(RT)] in s⁻¹. Use differential
stress σ and water fugacity f in MPa, diameter d in μm, pressure P in GPa,
temperature T in K, activation energy E in kJ/mol and V in cm³/mol.
R = 8.314 J/(mol·K). The units of A are MPa⁻⁽ⁿ⁺ʳ⁾ μmᵖ s⁻¹.

| Material and mechanism | A | n | p | r | E | V |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Wet clinopyroxene, diffusion | 10<sup>6.1</sup> | 1 | 3 | 1.4 | 340 | 14 |
| Wet clinopyroxene, dislocation | 10<sup>6.7</sup> | 2.7 | 0 | 3 | 670 | 0 |
| Wet orthopyroxene, diffusion | 32 | 1 | 3 | 0.7 | 200 | 14 |
| Wet orthopyroxene, dislocation | 9.97 × 10¹⁰ | 3 | 0 | 0 | 600 / 597 / 594 | 10 / 20 / 30 |

For Sleaford Bay clinopyroxenite, the two fits are independent. The table
uses the rounded log₁₀ A values from the compilation. Keep T within the
overlap of the diffusion (1321–1421 K) and dislocation (1373–1473 K)
experiments. The latter covered 34–261 MPa differential stress. Select
the paired confinement and fugacity values (150, 140) or (300, 280) MPa.
At 1400 K and 100 MPa differential stress, the two pairs predict critical
diameters of 39.83 and 25.92 μm, respectively.

For orthopyroxene, the calculated slice follows sample H69-15F at 4.6 GPa
and 1320 °C (1593.15 K). The diffusion experiments covered 3.8–6.3 GPa
and 1323–1573 K. The dislocation experiments covered 0.3 GPa and
1373–1473 K. Both terms extrapolate in temperature and the dislocation
term extrapolates in pressure. Table S1 estimates f ≈ 100 GPa for diffusion,
entered as 100,000 MPa. The dislocation prefactor already accounts for
water. Keep the three assumed V values paired with their respective E
values. The initial V = 20 is the middle scenario. At 80 MPa and 20 μm,
diffusion gives 2.17 × 10⁻⁶ s⁻¹. The three dislocation rates are
3.36 × 10⁻⁵, 1.31 × 10⁻⁶ and 5.09 × 10⁻⁸ s⁻¹. The CSV includes
`assumed_Vdis_cm3_mol`, `fH2O_MPa`, `model_scope` and `critical_diameter_um`.

#### Reproducing the calcite map

The equivalent strain rate for each term is
ε̇ = A (σ<sub>eq</sub> / 1 MPa)ⁿ (d / 1 μm)⁻ᵖ Xᵘ exp[−200000/(RT)].
Use the MgCO₃ mole fraction X, e.g. 0.01 for 1 mol%. For torsion,
σ<sub>eq</sub> = √3 |τ| and ε̇<sub>eq</sub> = |γ̇| / √3. The equivalent stress
in axisymmetric compression is the magnitude of the differential stress.

| Term | A (s⁻¹) | n | p | u | Active diameter (μm) |
| --- | ---: | ---: | ---: | ---: | --- |
| Diffusion | 3.40 × 10⁷ | 1 | 3 | 0.8 | All |
| Fine dislocation | 4.00 × 10⁻⁸ | 7 | 3 | −2.7 | d ≤ 200 |
| Coarse dislocation | 2.16 × 10⁻⁸ | 7 | 0 | −0.6 | d ≥ 30 |

The paper leaves the exact cutoffs open. AIMER includes both dislocation
terms at 30 and 200 μm. Their sum determines the dislocation field and
the CSV also records each term separately. The critical stress is where
this sum equals diffusion. All terms share an assumed Q = 200 kJ/mol,
so changing temperature alone changes rates while preserving this boundary.
The model has no water or pressure term. The temperature control spans
673 K (Fig. 5) to 1108 K (Carrara marble, experiment 36LM830 in the
supplement). The fits use data at 1073 K. Fine synthetic specimens
had X = 0.07–0.17 and coarse natural material had X = 0.000013–0.023974.
The control starts at 0.001 following the low-Mg limit in the paper.
Applying either fit beyond its composition or temperature requires extrapolation.

Two buttons load points from the published compilation at 1073 K
([Gilgannon & Herwegh, CC BY 4.0](https://doi.org/10.5194/se-16-877-2025-supplement)).
The last column is computed by AIMER. These are calibration comparisons.

| Experiment | d (μm) | X | σ<sub>eq</sub> (MPa) | Observed (s⁻¹) | Predicted (s⁻¹) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Herwegh et al. (2003)](https://doi.org/10.1016/S0012-821X%2803%2900284-X), Mgcc-60_cd-77 | 14.55 | 0.070 | 50.4 | 4.87 × 10⁻⁵ | 1.47 × 10⁻⁵ |
| [Rutter (1995)](https://doi.org/10.1029/95JB02500), run 37 | 272 | 0.00925 | 42 | 8.00 × 10⁻⁶ | 1.52 × 10⁻⁵ |

#### Reproducing the wet olivine and dry orthopyroxene maps

Both maps use differential stress σ in MPa, diameter d in μm and rates in
s⁻¹. The critical diameter at a given stress is where the two rates are
equal. Both maps have a **Load example** button in Methods. Loading an
example preserves any sample overlay.

For wet olivine, use ε̇ = A σⁿ d⁻ᵖ C<sub>OH</sub>ʳ exp[−1000(E + PV)/(RT)] with P in
GPa, E in kJ/mol, V in cm³/mol, T in K and R = 8.314 J/(mol·K). The model
assumes no melt and includes the two wet terms only. It can overestimate
strength near the dry limit. The underlying [diffusion](https://doi.org/10.1029/2000JB900179)
and [dislocation](https://doi.org/10.1029/2000JB900180) experiments of Mei &
Kohlstedt (2000) used 1473–1573 K and 100–450 MPa. Controls allow extrapolation.

| Calibration | Mechanism | A | n | p | r | E | V |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| WH23 (default) | Diffusion | 2.9 × 10⁵ | 1 | 3 | 1 | 335 | 1.9 |
| WH23 | Dislocation | 20 | 3.5 | 0 | 1.2 | 480 | 11 |
| HK03 | Diffusion | 1 × 10⁶ | 1 | 3 | 1 | 335 | 4 |
| HK03 | Dislocation | 90 | 3.5 | 0 | 1.2 | 480 | 11 |

Use C<sub>OH</sub> in H per 10⁶ Si with the appropriate spectroscopic
calibration. WH23 updated the prefactors (Eq. 5, β = 3.5) and the diffusion
activation volume. Switching retains the numeric concentration. There is
no automatic conversion between calibrations, ppm by weight H₂O or water
fugacity. HK03 notes c and e give 7.8 × 10⁻¹⁵ and 2.5 × 10⁻¹² s⁻¹ for the
two mechanisms at 1673 K, 1 GPa, 1000 H/10⁶ Si, 10 mm and 0.3 MPa.

For orthopyroxene, ε̇<sub>dis</sub> = 6.92 × 10⁸ σ<sup>2.9</sup> exp[−600000/(RT)]
uses Lawlis (1998) as tabulated by Bruijn & Skemer. The authors interpret
grain-size-sensitive flow as diffusion and estimate ε̇<sub>diff</sub> = C(T) σ d⁻ᵖ.
At 1200 and 1250 °C, respectively, C(T) is 1.9 × 10⁻⁶ and 7.0 × 10⁻⁶ for
the rheological approach (p = 3), or 1.42 × 10⁻⁶ and 7.11 × 10⁻⁶ for the
microstructural approach (p = 2.49). C(T) includes the thermal term.
Table 1 prints μm³ for both coefficients. The displayed units follow Eq. 8,
μmᵖ MPa⁻¹ s⁻¹, using the tabulated numeric values with d in μm. Figure 3
of the paper contours the total rate. AIMER reproduces its five levels from
10⁻¹² to 10⁻⁴ s⁻¹ by solving for stress at each diameter. The contour selector
also offers the dominant rate for comparison. The choice changes only the
lines and leaves the probe, mechanism boundary and CSV rates unchanged.
The [paper](https://espm.wustl.edu/files/2016/11/Bruijn-2014-2gm8yus.pdf)
and [authors’ data](https://espm.wustl.edu/files/2016/11/Bruijn_Skemer_GRL_data-1dtc361.zip)
define the calibration. We follow their convention of adding 273 to °C and
using R = 8.31446 J/(mol·K). At 1250 °C and 7 MPa, the critical diameters
are 45.6 and 100.4 μm. The probe at 70 μm illustrates how the predicted
dominant mechanism changes between the two approaches.

#### Other sources

Quartz and feldspar fits and the hot-pressed clinopyroxene coefficients
were checked against the [GeoParams compilation](https://github.com/JuliaGeodynamics/GeoParams.jl/tree/bfd43c6bf2e2262a6da90f41e432bb3f1883dc11/src/CreepLaw/Data).
For bridgmanite, Ω is an independent molar-volume estimate, in m³/mol,
computed separately from the Table S2 parameters. Reproduce the value offline
with BurnMan 3.2.0 using `m = burnman.minerals.SLB_2011.mg_perovskite()`,
then `m.set_state(25e9, 1900)` and `m.molar_volume`. The site runs the
model directly in JavaScript.

Serve from the repository root as below. Optional model checks use
`node --test AIMER/*.test.mjs` with a recent Node.js version.

## How to Add a New Product in 2 Steps

You do **not** need to edit any HTML, CSS, or JavaScript to add future products:

1. Create a folder under `products/<your-product-id>/` and drop in your `.html`, `.gif`, `.mp4`, or `.png` files.
2. Append one entry to `data/products.json` under `"items"`:

### Example A — Interactive HTML / WebGL Tool (`type: "interactive"`)

```json
{
  "id": "my-new-3d-tool",
  "category": "3d-apparatus",
  "type": "interactive",
  "featured": true,
  "badge": { "en": "Interactive 3D Tool", "zh": "交互式 3D 工具" },
  "year": "2026",
  "title": { "en": "My New Interactive Tool", "zh": "我的新交互可视化工具" },
  "summary": { "en": "Short description...", "zh": "简短介绍……" },
  "tags": ["Three.js", "Rock Physics"],
  "preview": "products/my-new-3d-tool/preview.gif",
  "appUrl": "products/my-new-3d-tool/index.html"
}
```

### Example B — Single Animation / Postdoc Project GIF (`type: "media"`)

```json
{
  "id": "postdoc-project-anim",
  "category": "mechanics",
  "type": "media",
  "featured": false,
  "badge": { "en": "Postdoctoral Research Animation", "zh": "博士后项目动态演示" },
  "year": "2026",
  "title": { "en": "Plagioclase Lower-Crustal Rheology Animation", "zh": "下地壳斜长石流变变形实验动图" },
  "summary": { "en": "Short scientific caption...", "zh": "简明科学说明……" },
  "tags": ["Plagioclase", "Lower Crust", "Deformation"],
  "preview": "products/postdoc-project/demo.gif"
}
```

> Tip: Supported product types are `"interactive"` (3D/Web app modal), `"external"` (direct link to `appUrl` with a translated `launchLabel`), `"gallery"` (multi-GIF switcher + lightbox), `"media"` (single GIF/image + lightbox), and `"code"` (script list with GitHub links). The category filter appears when the catalog contains more than two products and uses the labels in `"categories"`.

## Local Preview

```bash
python -m http.server 8765
```

Then open `http://localhost:8765/` in your browser.

## Deployment to GitHub Pages

Copy or push the contents of this directory to the `main` branch of `xiongwang3781/xiongwang3781.github.io`. The included `.github/workflows/deploy.yml` publishes the static site directly with no Node or Ruby build step.
