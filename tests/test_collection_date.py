import pytest
from genomeuploader.genome_upload import get_collection_date

@pytest.mark.parametrize("input_date,expected", [
    ("01-13-2021", "2021-01-13"),
    ("04/Jan/2010", "2010-01-04"),
    ("NOT APPLICABLE", "not applicable"),
    ("not applicable", "not applicable"),
    ("missing", "missing"),
    ("", "missing: third party data"),
    ("not provided", "not provided"),
    ("2021-01-13", "2021-01-13"),
])
def test_get_collection_date_reformat(input_date, expected):
    assert get_collection_date(input_date) == expected


@pytest.mark.parametrize("invalid_date", [
    "not a date",
    "13-13-2021",
    "2021-13-13",
    "yesterday",
])
def test_get_collection_date_invalid_raises_valueerror(invalid_date):
    with pytest.raises(ValueError, match="could not be parsed"):
        get_collection_date(invalid_date)