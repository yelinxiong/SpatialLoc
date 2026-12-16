# SpatialLoc

Measure how a protein signal is distributed across individual cells. SpatialLoc combines aligned cell labels, nuclear masks and one fluorescence channel to quantify the cell edge, interior, nucleus and whole cell.

![SpatialLoc concept illustration](docs/cover.png)

*AI-generated illustration for conceptual use.*

## Quick start

Run these commands from the repository directory in a fresh Python 3.13 environment. The example uses synthetic data.

```sh
python -m pip install .
python example.py
```

## Measure four compartments

| Region | Pixels included |
| --- | --- |
| Whole cell | All pixels carrying the same positive cell ID |
| Nucleus | Cell pixels with a positive nuclear label |
| Edge | Non-nuclear pixels touching a different label or the image exterior through a horizontal or vertical neighbor |
| Interior | Remaining non-nuclear pixels |

## Python usage

```python
import numpy as np
from spatialloc import quantify

labels = np.full((5, 5), 42)
nuclei = np.zeros_like(labels)
nuclei[2, 2] = 1
image = np.full(labels.shape, 4.0)
image[1:-1, 1:-1] = 2

measurements = quantify(labels, nuclei, image, threshold=4)
```

Use aligned two-dimensional arrays. Cell and nuclear labels must be nonnegative integers, with zero for background. Give each cell a unique ID. Nuclear membership follows pixel overlap. Choose the intensity threshold for each marker separately.

## Read the output

Each row corresponds to one `cell_id`. Each region has a pixel count (`_px`), mean intensity (`_mean`) and proportion of pixels at or above the threshold (`_coverage`). Empty regions and those containing nonfinite intensities receive missing means and coverage.

| Column | Definition |
| --- | --- |
| `ratio` | Edge mean divided by interior mean |
| `fraction` | Edge mean divided by the sum of edge and interior means |
| `reason` | Explanation for a missing region or zero denominator |

The fraction compares means without weighting by region size. It does not measure the share of total fluorescence at the edge.

## Interpretation

Use nonnegative intensities. The function rejects masked arrays and negative intensities. To preserve exclusions, convert masked intensity images to floating point and fill excluded pixels with NaN before calling `quantify`. Supply complete cells because cropping creates artificial edges. The edge is one pixel wide, so its physical width depends on image resolution. Biological membrane localization requires independent validation.
