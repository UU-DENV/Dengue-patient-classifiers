# Dengue-patient-classifiers

This repository contains the codes used to a) Classify the pediatric dengue patients into three disease phases based on their plasma protein LFQ values using two types of classifiers (see below) and b) Derive a directional relationship between plasma protein LFQ values and clinical variables using a mixed linear model.

It is linked to the medRXIV preprint

Shamorkina, T. M., Nteak, S. K., Lay, S., Kallor, A. A., Ly, S., Duong,V., ... & Snijder, J. (2026). Plasma proteomics identifies early markers of endothelial and inflammatory activation associated with dengue disease severity in children. Medrxiv.

The three classes of disease states are:
```
a) Acute vs Recovery
b) Hospitalized vs Subclinical
c) Dengue Fever (DF) vs Dengue Hemorrhagic Fever (DHF)
```
Plasma peptide LFQ values per patient are normalized, batch-corrected then input to the classifiers, which learns a decision boundary between each class based on these LFQ values.

There are two types of classifiers used:

a) Random forest: This uses a random forest classifier to make decisions about the patient's disease state based on
their plasma LFQ values. Also uses Mean GINI coefficient to determine which genes contribute most significantly to 
the classification task and SHAP calculations to inform what the model is learning.

b) Logistic regression with elastic net: This uses a logistic regression classifier with an elastic net regularization to make decisions about the patient's disease state based on their plasma LFQ values. Also uses Mean GINI coefficient to determine which genes contribute most significantly to the classification task and SHAP calculations to inform what the model is learning.

# Software dependencies & operating systems

```
1) Operating system/s: Windows 11, Red Hat Enterprise Linux

2) R version 4.5.1

3) RStudio version 2026.10.1

4) Anaconda version 25.7.0
```

# R-Package versions
```
1) dplyr version 1.2.1

2) tidyr version 1.3.2

3) ggplot2 version 4.0.3

4) pROC version 1.19.1

5) glmnet version 5.1

6) gridExtra version 2.3.1

7) randomForest version 4.7.1.2

8) lme4 version 2.0.6

9) lmerTest version 3.2.1

10) limma version 3.66.0

11) broom 1.0.13

12) variancePartition 1.40.2
```
# Code testing & hardware requirements

The codes have been tested on Windows 11 (x86 64-bit) and Red Hat Enterprise Linux (RHEL).

No non-standard hardware are required.

# Installation guide

#Downloading and installing R & RStudio

Download R 4.6.1 and follow the setup instructions from the following link

```
https://cran.r-project.org/
```
Choose "Download R for Windows" if using a Windows machine or "Download R for Linux (Debian, Fedora/Redhat, Ubuntu)"
if using a Linux machine. 

Download RStudio and follow the setup instructions from the following link

```
https://docs.posit.co/ide/user/download.html
```

#Downloading and installing R packages required to run the models

To download and run all the R packages that were used in the analysis, open RStudio (once installed) and run:

```
#Install the 'pak' package to regenerate the environment containing all the packages in their current versions

install.packages('pak')

#Copy the lock file 'pkg.lock' (supplied in the Git repository) containing all the packages and their versions to your
#local directory and install them using the command 

pak::lockfile_install("pkg.lock") 
```

#Typical installation time on a regular computer (including download)

~10 minutes

## Demo/instructions for use/reproduction 

#Instructions to run on data

Input to the codes: a) LFQ csv file: Containing the subject ids, their clinical status and the plasma protein
LFQ values
b) Cohort csv file: The file containing the cohort-level data to merge with (a).

To run the mixed-linear model and random forest/logisitic regression codes, open RStudio or the R terminal
and run the codes as follows (ensuring that the cohort and LFQ files are in the same directory):

```
Rscript dengue_mixed_linear_model.R
Rscript dengue_logistic_regression_classifier.R
Rscript dengue_random_forest_classifier.R
```

Expected outputs: a) Mixed linear model: Correlation plots of AP vs RP, Volcano plots, Variance partition violin plots,
Tables of Spearmans' rho

b) Logistic regression and random forest classifiers: ROC curves, Absolute coefficient (Logistic regression) and Mean 
decrease in gini (Random forest) lollipop plots

#Reproducing the analysis results

Running the codes described in this section with the full-versions of the datasets provided (included in the full-versions
folder in the repository) to ensure full reproducibility of the results, including figures.

Expected runtime: 5 minutes


