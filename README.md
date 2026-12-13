# SEM-BSE Oxide Analysis (Fiji / ImageJ)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164965.svg)](https://doi.org/10.5281/zenodo.25164965)

Fiji/ImageJ macros for measuring oxide content, porosity and thickness of thermal-spray coatings from SEM backscattered-electron (BSE) cross-section images.

## Features

- Automatic coating detection, including images where the substrate is brighter than the coating
- Oxide and pore classes from grey-level thresholds relative to the coating matrix peak
- Oxide threshold from EDS calibration, 2 x FWHM of the matrix peak, or a fixed value, with an interactive preview
- EDS calibration: correlates the oxide fraction with an EDS oxygen map over a range of thresholds and reports the best match
- Exclusion of foreign particles (grit, substrate fragments) that would otherwise count as oxide
- Coating thickness from evenly spaced measurement lines
- Local oxide content in a grid of cells (mean ± SD)
- Batch mode without dialogs
- CSV output (summary, per cell, per thickness line, grey-level histogram) and overlay images with scale bar

## Requirements

- [Fiji](https://fiji.sc/)
- Python 3 with numpy, scipy and Pillow (only for `normalize_contrast.py`)

## Installation

Copy the `.ijm` files to `Fiji.app/plugins/` and restart Fiji. The macros appear under **Plugins > Coating Oxide Analysis** and **Plugins > Oxide MultiOtsu**.

## Usage

1. Open an SEM-BSE cross-section image in Fiji.
2. Run the macro. Set the pixel size, the coating detection and the starting oxide threshold.
3. Adjust the thresholds and grid in the preview window. Oxide is shown in red/orange, pores in blue, excluded particles with a magenta outline.
4. Tick **Done** to save the results.

Results are written to `Fiji_results/<sample>/`, where `<sample>` is the name of the image's folder. The tables `summary.csv`, `oxide_columns.csv` and `thickness_lines.csv` collect all images; running an image again replaces its rows.

### Batch mode

```
open("path/to/image.tif");
runMacro("path/to/Coating_Oxide_Analysis.ijm",
         "oxide=31 pore=108 columns=10 rows=1 lines=20 skip=50 out=[path/to/results]");
```

| Argument | Meaning |
|---|---|
| `oxide` | oxide threshold below the matrix peak (grey levels), `auto` (2 x FWHM) or `eds` (saved calibration) |
| `pore` | pore threshold below the matrix peak |
| `columns`, `rows` | grid for local oxide content |
| `lines` | number of thickness lines |
| `skip` | skip grid cells with less coating than this % of the fullest cell |
| `coating` | `auto`, `bright` or `dark` metal phase |
| `out` | results folder |

### Automatic thresholds: `Oxide_MultiOtsu.ijm`

Alternative without manually chosen thresholds: a 3-class multi-Otsu on the coating histogram (pore / oxide / matrix).

- Log-weighted histogram by default; plain Otsu splits the large matrix peak when oxide and pores are only a few %.
- Thresholds are also reported as offsets below the matrix peak, for comparison with an EDS calibration.
- Uncertainty columns: thresholds +/- 5 grey levels, oxide mask eroded/dilated by 1 px, grid of cells.
- Optional run over all images of a folder, with outlier flags at the same magnification.

```
runMacro("path/to/Oxide_MultiOtsu.ijm", "image=[path/to/image.tif] all=0 out=[path/to/results]");
```

### Contrast normalisation

Images taken with different SEM brightness/contrast settings shift the grey levels and therefore the oxide threshold. `normalize_contrast.py` stretches every image so that the substrate and coating matrix peaks land on the same grey levels:

```
python normalize_contrast.py IN_DIR OUT_DIR --substrate 195 --matrix 230
```

## Method

Grey-level classes relative to the coating matrix peak, following Saaedi et al. (2008):

| Class | Grey level |
|---|---|
| Pore | < peak - 108 |
| Dark grey contrast (DGC, oxide) | peak - 108 ... midpoint |
| Medium grey contrast (MGC, oxide) | midpoint ... peak - 31 |
| Matrix | peak - 31 ... peak + 36 |
| White | > peak + 36 |

Oxide area % = (DGC + MGC pixels) / all coating pixels (pores included) x 100.

The default thresholds suit Ni-Cr based HVOF coatings imaged at 15 kV. For other materials or instruments, calibrate the oxide threshold with an EDS map or check it in the preview.

The defaults for the data bar, pixel size and EDS map export match a Thermo Fisher Phenom SEM; adjust `DATABAR` and `PX_1000X_UM` at the top of the macro for other instruments.

## Citation

If you use these macros in published work, please cite:

> Özcan, A. (2026). *SEM-BSE Oxide Analysis macros for Fiji/ImageJ* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25164965

GitHub's **Cite this repository** button (from `CITATION.cff`) gives the same reference in APA and BibTeX format.

## Reference

J. Saaedi, T.W. Coyle, S. Mirdamadi, H. Arabi, J. Mostaghimi, *Phase formation in a Ni-50Cr HVOF coating*, Surface & Coatings Technology 202 (2008) 5804-5811. https://doi.org/10.1016/j.surfcoat.2008.05.056

## License

MIT
