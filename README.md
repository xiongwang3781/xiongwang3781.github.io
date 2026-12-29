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
│   └── products.json            # AIMER and high-pressure apparatus 3D models
├── products/                    # Each product lives in its own isolated folder
│   ├── hthp-3d-suite/           # HTHP 3D Models (Griggs / Multi-Anvil) + GIFs
│   ├── griggs-data-reduction/   # Preview asset for Griggs_CUGW_blank.html
│   └── vpsc-amphibole/          # VPSC8 hornblende microstructure animations (4 GIFs)
└── AIMER/                       # Browser-based Rock Deformation Lab and original scripts
```

## AIMER · Rock Deformation Lab

The desktop and mobile menus and the product card open [AIMER](AIMER/)
on the homepage's own domain in a new tab. Keep the two navigation links
in `index.html` and the product's `appUrl` in `data/products.json` in sync.
The AIMER header and footer both return to the academic homepage.

Serve `/AIMER/` to run the repository copy. The bilingual lab uses built-in browser modules, SVG
and Canvas. No MATLAB, package manager, build step or data upload is required.
The original .m files are preserved for reference. They are not loaded by the lab.

| Link | Input and interpretation |
| --- | --- |
| [Rheology](AIMER/#map) | Dry olivine. Overlay diameter (μm) and differential stress (MPa) as `GrainSize,Stress`. Click the log-log map to inspect the fastest rate and the sum of three mechanisms. |
| [Rheology · finite strain](AIMER/#strain) | Vertical shortening followed by simple shear, conserving area. The animation interpolates parameters, not physical time. |
| [Lithospheric strength](AIMER/#strength) | A two-layer teaching model with frictional failure and dislocation creep. Compare normal and reverse faulting, a prescribed geotherm, peak strength and vertically integrated strength. |
| [Microstructures · EBSD](AIMER/#ebsd) | PyMTEX reads Oxford Instruments Channel 5 `.ctf` files only. Reconstruct grains for scans, export areas and equivalent diameters, and inspect a Cartesian axis on an upper-hemisphere equal-area projection. No symmetry expansion or ODF fitting. Limit of 25 MB and 150,000 indexed points. |
| [Microstructures · grain shape](AIMER/#grains) | Import `diameter_um,angle_deg` with 2D long axes measured counterclockwise from +X, 0–180°. Each grain counts once. The default 240 grains are synthetic. |
| [VPSC simulation](AIMER/#vpsc) | Compare four precomputed VPSC8 runs, inspect relative slip activity and view separate hornblende animations. Download the [notebook](AIMER/AIMER-VPSC8.ipynb) to rerun with custom increments. Load its `aimer.csv` here. |
| [Griggs experiments](AIMER/#griggs) | Open the existing CUGW data reduction studio or 3D apparatus viewer. |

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
PNG include the current settings. The map CSV contains the probe, overlay rows
and a regular 201 × 151 grid in log space. Filter by `source` before reusing it.

The methods panel documents units, equations and simplifications. Unlike the
fixed 1.5 GPa diffusion term in the original example, the selected pressure
applies to all three flow laws. The map is exploratory. Check the underlying
experimental calibrations before drawing quantitative conclusions.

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
