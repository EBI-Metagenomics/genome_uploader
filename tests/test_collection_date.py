import pytest

from genomeuploader.constants import MISSING_VALUE_PRIVATE, MISSING_VALUE_PUBLIC
from genomeuploader.genome_upload import get_collection_date


@pytest.mark.parametrize("input_date,expected", [
    ("01-13-2021", "2021-01-13"),
    ("04/Jan/2010", "2010-01-04"),
    ("2021-01-13", "2021-01-13"),
    ("2021", "2021"),
    # missing-value terms ENA accepts are kept, in ENA's lowercase spelling
    ("NOT APPLICABLE", "not applicable"),
    ("not applicable", "not applicable"),
    ("missing", "missing"),
    ("not provided", "not provided"),
    ("missing: control sample", "missing: control sample"),
])
def test_get_collection_date_reformat(input_date, expected):
    assert get_collection_date(input_date, MISSING_VALUE_PUBLIC) == expected


@pytest.mark.parametrize("missing_value", [MISSING_VALUE_PRIVATE, MISSING_VALUE_PUBLIC])
@pytest.mark.parametrize("input_date", [
    # missing values ENA doesn't accept
    "", "not available", "NA",
    # values that are not dates
    "not a date", "13-13-2021", "2021-13-13", "yesterday",
])
def test_get_collection_date_replaces_unaccepted_values(input_date, missing_value):
    assert get_collection_date(input_date, missing_value) == missing_value
