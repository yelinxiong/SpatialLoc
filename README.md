# SpatialLoc

**Research preview · 0.1.0.dev0 · Release on hold**

![SpatialLoc concept illustration](docs/cover.png)

*AI-generated concept art. No patient images or experimental outcomes are shown.*

SpatialLoc measures one protein channel per call across whole cells, nuclear pixels, a one-pixel inner edge and the remaining non-nuclear interior. It returns one row per positive cell ID.

## Inputs and outputs

Call `quantify(labels, nuclei, image, threshold)` on aligned 2D arrays. Use nonnegative integer masks with zero background and a distinct cell ID per object. Nuclear assignment uses overlap with any positive nuclear label. The edge includes four-neighbor contacts with another label or the image exterior. Both the edge and interior exclude nuclear pixels.

For each region, the output reports pixel count, mean intensity and the fraction of pixels at or above the threshold. Empty regions and regions containing nonfinite values receive missing means and coverage. For nonnegative data, `ratio` divides edge mean by interior mean. The `fraction` column divides edge mean by the sum of those two means. It is not the fraction of total protein signal.

## Run locally

Use a fresh Python 3.13 environment in this folder.

```sh
python -m pip install .
python example.py
python -m unittest -v test_core
```

## Practical considerations

Use nonnegative intensity values. Convert masked images to floating point and fill excluded pixels with NaN before calling `quantify`. Supply complete cells with unique IDs. A one-pixel geometric edge alone cannot establish biological membrane localization.
