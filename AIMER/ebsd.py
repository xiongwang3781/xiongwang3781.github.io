"""PyMTEX 1.0.0 analysis for the AIMER browser worker. Input stays in memory."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import mtex


def analyze(content, kind, threshold, min_pixels, unit):
    reconstruction = []
    if kind in ('ctf', 'ang'):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / ('scan.' + kind)
            path.write_text(content, encoding='utf-8')
            scan = mtex.loadEBSD(str(path))
        indexed = scan.isIndexed.ravel()
        if not 0 < np.count_nonzero(indexed) <= 150000:
            raise ValueError('Expected 1–150000 indexed pixels')
        ids = scan.phase.ravel()[indexed].astype(int)
        rot = scan.rotations.reshape(-1)[indexed]
        excluded = int((~indexed).sum())
        unit = 'deg' if kind == 'ctf' else 'rad'
        if threshold:
            scale = {'nm': 0.001, 'um': 1., 'µm': 1., 'μm': 1., 'mm': 1000.}[scan.scanUnit]
            grains = mtex.calcGrains(scan, angle=threshold*mtex.degree, minPixel=min_pixels)
            # The current mtex polygon.area uses 64-bit repeat counts unsupported
            # on wasm32. Integrate the oriented loops returned by calcGrains.
            for i in np.flatnonzero(grains.isIndexed & (grains.numPixel >= min_pixels)):
                area = 0.
                for loop in grains.loops[i]:
                    x, y = grains.V[loop].T
                    area += (x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
                area = abs(float(area)) * scale**2
                reconstruction.append([int(grains.phase[i]), int(grains.numPixel[i]), area, 2*np.sqrt(area/np.pi)])
    else:
        table = np.asarray(json.loads(content), dtype=float)
        ids = table[:, 0].astype(int)
        rot = mtex.rotation.byEuler(*(table[:, 1:].T*mtex.degree), 'Bunge')
        excluded = 0

    angles = np.column_stack(rot.Euler('Bunge')) / mtex.degree
    axes = np.asarray(rot.matrix()).reshape(-1, 3, 3)
    vectors = axes.transpose(0, 2, 1)
    vectors = np.where(vectors[:, :, 2:] < -1e-14, -vectors, vectors)
    projection = vectors[:, :, :2] / np.sqrt(1+np.abs(vectors[:, :, 2:]))
    rows = np.column_stack((ids, angles, projection.reshape(-1, 6)))
    return json.dumps(dict(rows=rows.round(9).tolist(), excluded=excluded, unit=unit,
                           grains=reconstruction, version=mtex.__version__), allow_nan=False)
