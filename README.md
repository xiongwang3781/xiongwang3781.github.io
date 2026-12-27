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
│   └── products.json            # Interactive 3D tools, animations & open code catalog
├── products/                    # Each product lives in its own isolated folder
│   ├── hthp-3d-suite/           # HTHP 3D Models (Griggs / Multi-Anvil) + GIFs
│   ├── griggs-data-reduction/   # Preview asset for Griggs_CUGW_blank.html
│   └── vpsc-amphibole/          # VPSC8 hornblende microstructure animations (4 GIFs)
└── AIMER/                       # Open MATLAB experimental & geodynamic scripts
```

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

> Tip: Supported product types are `"interactive"` (3D/Web app modal), `"gallery"` (multi-GIF switcher + lightbox), `"media"` (single GIF/image + lightbox), and `"code"` (script list with GitHub links). New categories added to `"categories"` automatically appear in the filter bar.

## Local Preview

```bash
python -m http.server 8765
```

Then open `http://localhost:8765/` in your browser.

## Deployment to GitHub Pages

Copy or push the contents of this directory to the `main` branch of `xiongwang3781/xiongwang3781.github.io`. The included `.github/workflows/deploy.yml` publishes the static site directly with no Node or Ruby build step.
