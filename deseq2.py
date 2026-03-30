import pandas as pd


def validate(counts, metadata, design):
    if not isinstance(counts, pd.DataFrame):
        raise TypeError("counts must be a DataFrame")
    if not isinstance(metadata, pd.DataFrame):
        raise TypeError("metadata must be a DataFrame")
    if (counts.values < 0).any():
        raise ValueError("counts cannot be negative")
    if not counts.columns.equals(metadata.index):
        raise ValueError("Sample names must match between counts and metadata")


def deseq2(counts, metadata, design="~ condition"):
    validate(counts, metadata, design)

    import rpy2.robjects as ro
    from rpy2.robjects import pandas2ri
    from rpy2.robjects.packages import importr

    pandas2ri.activate()

    deseq2_r = importr("DESeq2")
    base = importr("base")

    r_counts = ro.conversion.py2rpy(counts.astype(int))
    r_meta = ro.conversion.py2rpy(metadata)

    dds = deseq2_r.DESeqDataSetFromMatrix(
        countData=r_counts,
        colData=r_meta,
        design=ro.Formula(design),
    )
    dds = deseq2_r.DESeq(dds)
    res = deseq2_r.results(dds)

    return ro.conversion.rpy2py(base.as_data_frame(res))
