# MTT analysis in HT22 cells after oxygen–glucose deprivation

This repository contains the Python script for the MTT concentration series in Figure 1 and Table S2. It compares HT22 cells exposed to heat-killed *Ruminococcus gauvreauii* (HK-Rg) during reoxygenation and glucose restoration with untreated OGD/R controls from the same experiment.

## Input

Obtain the accompanying Table S1 workbook separately. The repository contains code and documentation only. Place the workbook one directory above the folder containing `analysis.py` and name it `Table_S1.xlsx`, or supply its actual path in the command below.

The script opens the workbook in read-only mode. Keep the following worksheet names and layouts intact.

| Worksheet | Cells | Purpose |
| --- | --- | --- |
| `MTT dose series` | B–J from row 8 | Individual well readings used to calculate group means |
| `MTT read means` | B–I from row 8 | Checks of well counts, means and relative absorbance |
| `MTT sensitivity` | B8–I13 and B18–I23 | Checks of descriptive statistics and sign tests |

## Run

Tested with Python 3.12.16 and openpyxl 3.1.5. Run the following commands in the folder containing the script.

```shell
python -m pip install -r requirements.txt
python analysis.py ../Table_S1.xlsx --out ../results
```

Use a fresh output directory for each run. The script prints the input file's SHA-256 digest and stops before overwriting either output file.

## Analyses

Each independent culture contributes one pair of treated and control means per available concentration at 490 nm. Technical wells are averaged within each group. Repeated readings do not increase the sample size. Relative absorbance is expressed as a percentage of the matched control. Concentrations are nominal CFU equivalents per mL. The final concentration for the highest nominal dose (10⁹) could not be verified.

- **Reference analysis** (`primary`). The reference readings were selected retrospectively. For experiment E2, this analysis uses the repeat reading.
- **Sensitivity analysis** (`sensitivity_ERR044`). The flagged first reading replaces the E2 repeat. No matched observation was available for 10⁷ in that reading. The other experiments are unchanged.

The two analyses should be interpreted separately. The script uses a two-sided exact sign test and an exploratory two-sided paired t-test of log-transformed means. Holm adjustment is applied across the six concentrations separately for each test and each selection of readings. The t-test uses the within-culture log ratios and assumes that these differences are independent across cultures and normally distributed. The implementation is specific to this study's two to four paired observations per concentration.

## Outputs

| File | Contents |
| --- | --- |
| `Table_S2.csv` | Six concentrations per analysis, including medians, ranges, geometric mean ratios, percentage changes and unadjusted and adjusted P values |
| `MTT_pairs.csv` | Matched means, relative absorbance, log ratios and source rows for each experiment and concentration |

The study workbook used for verification yielded 12 summary rows and 41 paired records (21 reference and 20 sensitivity). The paired records overlap across analyses. The percentage change is calculated as 100 × (geometric mean ratio − 1), which differs from the change in the median.
