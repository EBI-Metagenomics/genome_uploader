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
@pytest.mark.parametrize("input_date", ["", "not available", "NA"])
def test_get_collection_date_replaces_unaccepted_missing_values(input_date, missing_value):
    assert get_collection_date(input_date, missing_value) == missing_value


# a given value that can't be read must not be dropped silently
@pytest.mark.parametrize("input_date", ["not a date", "13-13-2021", "2021-13-13", "yesterday", "2019/06/11 10:00"])
def test_get_collection_date_unparsable_raises(input_date):
    with pytest.raises(ValueError, match="could not be parsed"):
        get_collection_date(input_date, MISSING_VALUE_PUBLIC)
