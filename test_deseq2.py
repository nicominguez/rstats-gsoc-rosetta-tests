import pandas as pd
import pytest
from deseq2 import validate


def test_negative_counts_raises():
    counts = pd.DataFrame({"s1": [-1, 2], "s2": [3, 4]}, index=["g1", "g2"])
    metadata = pd.DataFrame({"condition": ["a", "b"]}, index=["s1", "s2"])
    with pytest.raises(ValueError, match="Counts cannot be negative."):
        validate(counts, metadata, "~ condition")


def test_mismatched_samples_raises():
    counts = pd.DataFrame({"s1": [1, 2], "s2": [3, 4]}, index=["g1", "g2"])
    metadata = pd.DataFrame({"condition": ["a", "b"]}, index=["WRONG1", "WRONG2"])
    with pytest.raises(ValueError, match="Sample names must match between counts and metadata"):
        validate(counts, metadata, "~ condition")


def test_counts_not_dataframe_raises():
    counts = [[1, 2], [3, 4]]
    metadata = pd.DataFrame({"condition": ["a", "b"]}, index=["s1", "s2"])
    with pytest.raises(TypeError, match="Counts must be a DataFrame."):
        validate(counts, metadata, "~ condition")


def test_metadata_not_dataframe_raises():
    counts = pd.DataFrame({"s1": [1, 2], "s2": [3, 4]}, index=["g1", "g2"])
    metadata = [["a", "b"], ["c", "d"]]
    with pytest.raises(TypeError, match="Metadata must be a DataFrame."):
        validate(counts, metadata, "~ condition")


def test_valid_inputs_pass():
    counts = pd.DataFrame({"s1": [1, 2], "s2": [3, 4]}, index=["g1", "g2"])
    metadata = pd.DataFrame({"condition": ["a", "b"]}, index=["s1", "s2"])
    validate(counts, metadata, "~ condition")


def test_column_order_mismatch_is_fine():
    # Same sample names, different order — this is VALID, should not raise
    counts = pd.DataFrame({"s1": [1, 2], "s2": [3, 4]}, index=["g1", "g2"])
    metadata = pd.DataFrame({"condition": ["b", "a"]}, index=["s2", "s1"])
    validate(counts, metadata, "~ condition")