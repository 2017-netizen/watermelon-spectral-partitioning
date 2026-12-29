# L600 watermelon spectra and soluble solids prediction

## Version 2.0.1

This release corrects the five mean residual standard deviations in Supplementary Table S2-11 and worksheet Supp_S2_11a. The regression of absorbance on batch and mean SSC has 63 residual degrees of freedom (70 fruits minus a design rank of 7). Version 2.0.0 used 62. The correction leaves the spectra, interval boundaries, partial correlations, fitted models and SSC predictions unchanged. The plotting scripts also use larger labels and thicker lines.

Use [v2](v2/) for the revised study. The [data workbook](v2/data/L600_Data_Consolidated_EN.xlsx) contains 402 slice spectra and 359 intact-fruit spectra from 95 fruits. The wavelength grid runs from 650 to 950 nm in steps of 2 nm. The five intervals are S1 (650–690), S2 (692–722), S3 (724–752), S4 (754–824) and S5 (826–950 nm).

The [earlier release](https://github.com/2017-netizen/watermelon-spectral-partitioning/releases/tag/v1.0.1) is archived at [Zenodo](https://doi.org/10.5281/zenodo.23369512). The root-level directories 02_Data, 03_Code, docs and tests and the root script run_reproduction.m refer to that earlier workflow. Keep its files separate from the v2 analyses.

### Inputs and validation

* The identifiers in fruit_map.csv link records in intact.csv to fruits, measurement positions, SSC references, weights and five outer-fold assignments. Match by record ID, which need not be consecutive. For each training subset the weights are rescaled to a mean of one. Validation gives each fruit equal total weight.
* In inner_folds.csv column 1 contains the record ID. Columns 2–26 are ordered by repeat and then outer fold. A zero marks an outer test record. Values 1–5 indicate the inner validation fold. All observations from a fruit stay together at both levels.
* predictions.csv contains out-of-fold predictions for each record in each repeat. The six primary ranges are Full and S1 through S5. Expand and Shrink refer to shifts in nm at each end of S4. Two uses the boundaries derived from the two assembled treatments. SSC and its prediction errors are in degrees Brix.
* market_fruit.csv contains three-position averages for 70 fruits with measured peel thickness. In figures/data/spectra.csv the first column codes original peel (1), 1 mm (2) and 5 mm (3). Subsequent columns are absorbances. Slice records lack individual fruit identifiers. Some fruits contributed to both experiments. Cross-validation evaluates prediction on held-out fruits within the study.
* The workbook includes the two supplementary table series and the full screening grid. Screening and the common all-wavelength comparison use different tuning grids. The reported processing times are specific to the test computer and exclude acquisition and transfer.

### Reproduction

Work in a writable copy. MATLAB R2023b with the Statistics and Machine Learning and Signal Processing toolboxes was used. Parallel refitting also requires the Parallel Computing Toolbox.

1. From v2/analysis, run `matlab -batch "verify_release"`. This recomputes spectral segmentation (500 resamples), absolute absorbance contrasts (5,000 resamples), adjusted intact-fruit associations and the six primary all-wavelength ridge fits. The script checks each prediction against predictions.csv, writes outputs in the working directory and prints RELEASE CHECK PASSED on success. Expected boundary midpoints are 691, 723, 753 and 825 nm.
2. Extract v2/Grid288.zip to a separate directory. Run `matlab -batch "gcollect"` there to reconstruct rank.csv from saved feature selections and fitted fold results. Verify 288 combinations and 147 meeting the screening criterion. The first 15 columns correspond to figures/data/grid.csv. This step needs no external SPA code.
3. To refit the regressors with saved feature sets, copy the .m files, licenses, input.mat, pre.mat and pick directory into a fresh directory without runs. Run `matlab -batch "gfit('rf',1);gfit('reg',1);gcollect"`. For a full refit including feature selection, start with the .m files, licenses and input.mat only. Obtain projections_qr.m from the [SPA authors](https://www.ele.ita.br/~kawakami/spa/) in their [gui_spa archive](https://www.ele.ita.br/~kawakami/spa/gui_spa.zip) under the applicable terms and place it in local_dependencies. Run `matlab -batch "grun(1,'local_dependencies')"`. Existing fit blocks are reused, so keep runs from different settings separate. Refitting all combinations can take considerably longer than replaying them.
4. In v2/figures, use Python 3.12.16 with `python -m pip install -r requirements.txt`, then run `python figures.py` and `python figure_S1.py`. The scripts read the included plot data and save raster and vector graphics to out. Times New Roman was used for the original layout.

The supplied code focuses on these analyses. The workbook also includes additional sensitivity analyses and timing summaries. The acquisition application and external SPA implementation are not distributed. The original calibration and validation measurements cannot be reconstructed from the earlier release alone.

### Citation and terms

Cite this repository and version 2.0.1 using CITATION.cff. The authors' code is covered by the MIT license in LICENSE. Research data are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), see [data terms](v2/data/LICENSE.txt). Grid288.zip includes the license notices for airPLS and libPLS. Third-party rights remain with their respective authors. Verify the included files against SHA256SUMS.txt before running the scripts.
