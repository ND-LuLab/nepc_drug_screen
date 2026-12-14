# Data and R setup

Download these four ZIP files into the `data/` directory. The three input archives contain the screen and qPCR measurements, processed expression data, model objects and plotting inputs. The figure tables contain the values underlying the individual panels.

- Reproduction inputs: [part 1](https://drive.google.com/file/d/1uqa-otSHRymi4jfZ6rbK95Wztx2_9esx/view), [part 2](https://drive.google.com/file/d/1cRxcRAR96Ttoweok6TyNxRFF-kPSGl1J/view), [part 3](https://drive.google.com/file/d/15BZRl30Uc8XpGe60X0-zlVQYVhhrZzbA/view)
- Figure tables: [Source_Data.zip](https://drive.google.com/file/d/1bemWKzFKNgibIm4zExihbuMRGlZMNYqC/view)

If Google Drive asks for permission, use **Request access** on the file. From the repository root, unpack the archives:

```sh
for part in 1 2 3; do
  unzip -qo "data/Reproduction_inputs_${part}_of_3.zip" -d data/inputs
done
unzip -qo data/Source_Data.zip -d data/figure_tables
```

## R packages

The scripts were run with R 4.6.2. Install the required packages from R in the repository root:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
packages <- read.delim("code/packages.tsv")
BiocManager::install(packages$Package, ask = FALSE, update = FALSE)
```

The [package list](../code/packages.tsv) records the versions used. The figure scripts request Arial for text.

## Analysis starting points

The RNA-seq workflow starts with a fitted DESeq2 object, gene-level Wald statistics and a normalized expression matrix. The dose-response analysis draws curves from the recorded fit parameters. The combination analysis calculates Bliss and HSA from plate measurements.

## Study measurements

[Study_measurements.zip](https://drive.google.com/file/d/1Ur2dWJfdnC5AMu96Mv77SRoLf4EVhWb7/view) contains the well-level data used for reporter calibration, screening, concentration response, qPCR and combination assays.
