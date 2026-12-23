# Bayesian statistical modeling to predict observer-specific optimal windowing parameters in magnetic resonance imaging

This repository contains the source code and parameters for the Bayesian statistical model used in the research paper titled **"Bayesian statistical modeling to predict observer-specific optimal windowing parameters in magnetic resonance imaging**" by Kohei Sugimoto, Masataka Oita, and Masahiro Kuroda, published in *Heliyon*  2023 (doi: [10.1016/j.heliyon.2023.e19038](https://doi.org/10.1016/j.heliyon.2023.e19038)).


## Quick start

Requires Python 3.10 or later.

```bash
pip install git+https://github.com/SugimotoKohei/Prediction_Optimal_Windowing_Parameters_in_MRI.git
```

Find the name of your imaging condition (94 are available):

```bash
mri-window list head
```

Predict the window level (WL) and window width (WW) for a folder holding one DICOM series:

```bash
mri-window predict path/to/series --condition head_t2
```

This shows the windows of all three MRI operators. To save DICOM copies with the window of one operator:

```bash
mri-window predict path/to/series --condition head_t2 --operator 1 --output path/to/new_folder
```

The original files are not changed. The copies form a new series (new series and image UIDs). Patient information is kept, so the copies are **not** anonymized.

Add `--json` for machine-readable output. For compressed DICOM, also run `pip install "pylibjpeg[all]"`. Enhanced (multi-frame) DICOM is not supported.

From Python, with an array of any shape:

```python
from mri_window import predict

level, width = predict(volume, "head_t2", operator=1)
```

The parameters were estimated from images of a single 1.5 T scanner (Siemens Avanto fit) at one facility. Results for other scanners, field strengths or facilities have not been validated. This is research software, not a medical device.

### How the window is calculated

1. Voxels with a value above 0 (after DICOM rescaling) are taken as foreground, over the whole series. Pixels that the DICOM file declares as padding are left out.
2. Their 1st, 10th, 20th, ..., 90th and 99th percentiles are matched to the standard histogram of the imaging condition.
3. The lower and upper edges of the standardized window (WL ± WW/2) are mapped back to the image by piecewise-linear interpolation, extended linearly outside the 1st to 99th percentiles. WL and WW are then calculated from the two edges.

This is the procedure of the paper (sections 2.2 and 2.5). The paper does not say how values outside the 1st to 99th percentiles are handled. The linear extension follows the default of [intensity-normalization](https://github.com/jcreinhold/intensity-normalization) 2.x, whose file format the standard histograms use.

### Unusual published values

For the combinations below, the published standardized window has a negative WW or lies entirely outside the standard scale of 1 to 100. The tool calculates them like any other and prints a note.

| Imaging condition | Operator | Standardized WW |
| --- | --- | --- |
| `prostate_b2000` | 1 | positive |
| `prostate_b2000` | 2, 3 | negative |
| `prostate_t2_cor` | 1, 2, 3 | positive |
| `prostate_t2_tra_fs` | 2 | negative |

A negative standardized WW gives a negative predicted WW. It is shown, but `--output` cannot save it because DICOM requires a positive WW.

## Method overview

### Training

1. Prepare the dataset of raw histograms from MRI images for each protocol and MRI operator.
2. Create mapping functions from raw histograms to standard histograms for each protocol, applying Nyul normalization.
3. Map windowing parameters to standard histograms for each protocol to obtain standardized windowing parameters.
4. Fit the standardized windowing parameters to a Bayesian statistical model and obtain the optimal standardized windowing parameters for each protocol and MRI operator.

### Prediction

1. Prepare the MRI image for which you want to obtain the optimal windowing parameters.
2. Specify the protocol and select an arbitrary MRI operator (who has set the windowing parameters).
3. Map the standardized optimal windowing parameters from the protocol and MRI operator selected in step 2 to the MRI images prepared in step 1.
4. Obtain the optimal windowing parameters at the original scale using the inverse function of the mapping function.

## Data Locations

- The Bayesian statistical model use in the paper, written in *Stan*, is located in `model/model.stan`.
- Standardized histograms generated using Nyul's standardizization can be found in `parameters/standardized_histograms`. Each `.npy` file is a 2 × 11 array: the first row holds the values on the standard scale (1 to 100), the second row the matching percentiles.
- Standardized windowing parameters are located in `parameters/standardized_windowing_parameters.csv`.

## Requirements for training

The prediction tool above does not need these. The paper reports Python 3.8.12 for preprocessing, and R 4.1.3 with RStan 2.19.3 for fitting the model.

`model/model.stan` follows equations (6) and (7) of the paper: one covariance matrix per MRI operator, and one standard deviation of the random effects per imaging condition. It uses the array syntax of current Stan. It needs Stan 2.26 or later and was checked with CmdStan 2.38.0. The [first published file](https://github.com/SugimotoKohei/Prediction_Optimal_Windowing_Parameters_in_MRI/blob/e0cbdb8/model/model.stan) had these two the other way round and used the old array syntax.

Data for the model:

- `Y[n]` is the standardized WL and WW, in this order. The first published file expected WW first, although its comment said WL first. `mu`, `cov`, `corr`, `Y_pred` and `Y_pred_operator` follow the same order.
- `X` is the design matrix of the operators, for example `[[1,0,0],[1,1,0],[1,0,1]]` for three operators.

Each standard deviation of the random effects is estimated from only as many values as there are operators, so Stan may report some divergent transitions. Check the diagnostics, and raise `adapt_delta` if needed.

Python packages for preprocessing: numpy, pydicom, nibabel, intensity-normalization

## License

- Code and Stan model: [MIT](LICENSE)
- Published parameters in `parameters/`: [CC BY 4.0](parameters/LICENSE). Please credit the paper above when you use them.
