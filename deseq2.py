import pandas as pd


def validate(counts, metadata, design):
    if not isinstance(counts, pd.DataFrame):
        raise TypeError("Counts must be a DataFrame.")
    if not isinstance(metadata, pd.DataFrame):
        raise TypeError("Metadata must be a DataFrame.")
    if (counts.values < 0).any():
        raise ValueError("Counts cannot be negative.")
    if set(counts.columns) != set(metadata.index):
        raise ValueError("Sample names must match between counts and metadata")


def deseq2(counts, metadata, design="~ condition"):
    validate(counts, metadata, design)

    import rpy2.robjects as ro
    from rpy2.robjects import pandas2ri
    from rpy2.robjects.packages import importr

    deseq2_r = importr("DESeq2")
    base = importr("base")

    with ro.conversion.localconverter(ro.default_converter + pandas2ri.converter):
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