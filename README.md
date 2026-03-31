# rosetta — GSoC 2026 Hard Test

**Nicolás Mínguez Aguirre** · Data Science, Universidad Pública de Navarra · [nicolas.minguez@outlook.com](mailto:nicolas.minguez@outlook.com)

Hard test solution for the [rosetta GSoC 2026 project](https://github.com/rstats-gsoc/gsoc2026/wiki/rosetta).

---

## What this is

A Python function `deseq2(counts, metadata, design)` that takes pandas DataFrames,
runs DESeq2 via rpy2, and returns a pandas DataFrame of results.

---

## Setup

**R dependencies** — run inside R or RStudio:
```r
install.packages("BiocManager")
BiocManager::install("DESeq2")
```

**Python dependencies:**
```bash
pip install rpy2 pandas pytest
```

---

## Run the tests

```bash
pytest test_deseq2.py -v
```
Test results:
```
=================================== test session starts ====================================
platform darwin -- Python 3.9.6, pytest-8.4.2, pluggy-1.6.0
collected 6 items                                                                          

test_deseq2.py::test_negative_counts_raises PASSED                                   [ 16%]
test_deseq2.py::test_mismatched_samples_raises PASSED                                [ 33%]
test_deseq2.py::test_counts_not_dataframe_raises PASSED                              [ 50%]
test_deseq2.py::test_metadata_not_dataframe_raises PASSED                            [ 66%]
test_deseq2.py::test_valid_inputs_pass PASSED                                        [ 83%]
test_deseq2.py::test_column_order_mismatch_is_fine PASSED                            [100%]

==================================== 6 passed in 0.25s =====================================
```

---

## Try the function

```python
import numpy as np
import pandas as pd
from deseq2 import deseq2

np.random.seed(42)

ctrl = np.random.negative_binomial(50, 0.5, (20, 3))
trt  = np.random.negative_binomial(80, 0.5, (20, 3))
data = np.hstack([ctrl, trt])

counts = pd.DataFrame(
    data,
    index=[f"gene{i}" for i in range(20)],
    columns=["ctrl1","ctrl2","ctrl3","trt1","trt2","trt3"]
)

metadata = pd.DataFrame(
    {"condition": ["control","control","control","treated","treated","treated"]},
    index=counts.columns
)

print(deseq2(counts, metadata, design="~ condition"))
```
DESeq2 results (20 genes, 6 samples):
```
         baseMean  log2FoldChange     lfcSE      stat    pvalue      padj
gene0   63.019464        0.068077  0.267793  0.254216  0.799329  0.967013
gene1   58.778139        0.028792  0.281568  0.102257  0.918552  0.967013
gene2   57.974750        0.162786  0.273458  0.595284  0.551653  0.967013
gene3   63.070811        0.037693  0.331206  0.113806  0.909392  0.967013
gene4   57.117795        0.054860  0.264894  0.207103  0.835929  0.967013
gene5   60.756512        0.063119  0.206072  0.306297  0.759379  0.967013
gene6   65.508231       -0.270906  0.270219 -1.002542  0.316082  0.967013
gene7   65.392606       -0.091566  0.252525 -0.362602  0.716902  0.967013
gene8   64.694318       -0.012297  0.250712 -0.049050  0.960880  0.967013
gene9   63.854039        0.121633  0.274043  0.443845  0.657155  0.967013
gene10  63.180981        0.141159  0.274310  0.514596  0.606835  0.967013
gene11  53.690678       -0.161818  0.235064 -0.688402  0.491200  0.967013
gene12  62.990988        0.028271  0.253680  0.111442  0.911266  0.967013
gene13  60.505568       -0.318731  0.214492 -1.485980  0.137284  0.967013
gene14  66.073945        0.063143  0.245624  0.257073  0.797123  0.967013
gene15  68.797012        0.147469  0.207164  0.711845  0.476561  0.967013
gene16  63.925162       -0.121082  0.258352 -0.468671  0.639305  0.967013
gene17  61.760404        0.225811  0.232652  0.970595  0.331750  0.967013
gene18  63.384879       -0.010496  0.253791 -0.041355  0.967013  0.967013
gene19  63.338386       -0.188650  0.253701 -0.743590  0.457125  0.967013
```
No genes reach significance (padj < 0.05) as expected — the counts are randomly generated with no real differential signal.