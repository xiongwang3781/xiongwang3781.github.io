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
│   ├── hthp-3d-suite/           # HTHP 3D Models (Griggs / Multi-Anvil) + GIFs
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
| [Rheology](AIMER/#map) | Choose a mineral, then overlay grain diameter (μm) and differential stress (MPa) as `GrainSize,Stress`. Click the map to inspect the fastest mechanism and component rates. |
| [Rheology · finite strain](AIMER/#strain) | Vertical shortening followed by simple shear, conserving area. The animation interpolates parameters, not physical time. |
| [Lithospheric strength](AIMER/#strength) | A two-layer teaching model with frictional failure and dislocation creep. Compare normal and reverse faulting, a prescribed geotherm, peak strength and vertically integrated strength. |
| [Microstructures · EBSD](AIMER/#ebsd) | PyMTEX reads Oxford Instruments Channel 5 `.ctf` files only. Reconstruct grains for scans, export areas and equivalent diameters, and inspect a Cartesian axis on an upper-hemisphere equal-area projection. No symmetry expansion or ODF fitting. Limit of 25 MB and 150,000 indexed points. |
| [Microstructures · grain shape](AIMER/#grains) | Import `diameter_um,angle_deg` with 2D long axes measured counterclockwise from +X, 0–180°. Each grain counts once. The default 240 grains are synthetic. |
| [VPSC simulation](AIMER/#vpsc) | Compare four precomputed VPSC8 runs, inspect relative slip activity and view separate hornblende animations. Download the [notebook](AIMER/AIMER-VPSC8.ipynb) to rerun with custom increments. Load its `aimer.csv` here. |
| [Griggs experiments](AIMER/#griggs) | Open the CUGW data reduction studio or the apparatus workspace. |
| [3D apparatus](AIMER/#apparatus) | Switch between the 5 GPa Griggs and [18/12 multi-anvil](AIMER/#anvil) assemblies. WebGL required. The multi-anvil viewer uses local Three.js r128, precompiled Tailwind 3.4.17 CSS and inline Lucide 0.460.0 icons. See the [license notices](products/hthp-3d-suite/anvil-assets/LICENSES.txt). |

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

### Deformation mechanism maps

All maps use 1–10,000 μm grain diameters. Boundaries mark equality of the
fastest component rates. Dashed contours show the dominant rate except on
the orthopyroxene map, where the total rate is the default.
The probe also reports their estimated sum. The plot domains include
extrapolations. They omit melting, brittle failure and phase transitions.

| Map | Calibration and interpretation |
| --- | --- |
| [Dry olivine](AIMER/#olivine) | [Warren & Hansen (2023)](https://doi.org/10.1146/annurev-earth-031621-063756), Table 1 and note c. HZK11 diffusion paired with dislocation-accommodated grain-boundary sliding, plus dislocation creep. |
| [Wet olivine](AIMER/#wet-olivine) | [Warren & Hansen (2023)](https://doi.org/10.1146/annurev-earth-031621-063756), Table 1, ppm H/Si rows, or [Hirth & Kohlstedt (2003)](https://doi.org/10.1029/138GM06), Table 1, constant C<sub>OH</sub> rows. |
| [Quartz](AIMER/#quartz) | Rutter & Brodie (2004), [grain-size-sensitive](https://doi.org/10.1016/j.jsg.2004.04.006) and [intracrystalline](https://doi.org/10.1016/S0191-8141%2803%2900096-8) fits at 300 MPa confinement. The fits differ in water conditions. Only the latter contains an explicit fugacity factor. Their sum is illustrative. |
| [Plagioclase](AIMER/#plagioclase) | Dry or wet synthetic anorthite at 300 MPa. [Rybacki & Dresen (2000)](https://doi.org/10.1029/2000JB900223), Table 2. |
| [Dry clinopyroxene](AIMER/#clinopyroxene) | [Bystricky & Mackwell (2001)](https://doi.org/10.1029/2001JB000333), Eq. 5, hot-pressed aggregate, both terms. The 300–430 MPa pressure range is recorded separately from the empty fixed-pressure field. |
| [Orthopyroxene](AIMER/#orthopyroxene) | Orthoenstatite, 450 MPa at 1200 or 1250 °C. [Bruijn & Skemer (2014)](https://doi.org/10.1002/2014GL060607), Table 1, Eqs. 3, 5, 8 and Fig. 3. The two inferred diffusion laws give alternative boundaries. |
| [Bridgmanite](AIMER/#bridgmanite) | 25 GPa, 1900 K only. [Tsujino et al. (2022)](https://doi.org/10.1126/sciadv.abm1821), Eqs. 1–2 and Table S2, D111 fits with n = 3 or 3.5. Diffusion combines lattice and grain-boundary terms using [Yamazaki et al. (2000)](https://doi.org/10.1016/S0031-9201%2800%2900135-7). Low-stress rates are extrapolations. |

#### Reproducing the wet olivine and orthopyroxene maps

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
`node --test AIMER/models.test.mjs` with a recent Node.js version.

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
