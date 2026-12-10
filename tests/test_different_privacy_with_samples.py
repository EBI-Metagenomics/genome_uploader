
import pytest
import responses

from genomeuploader.constants import BIN_CHECKLIST, MISSING_VALUE_PRIVATE, MISSING_VALUE_PUBLIC
from genomeuploader.genome_upload import GenomeUpload, get_collection_date, get_location_metadata, normalise_country

@pytest.fixture
def genome_upload_public_instance(tmp_path):
    args = {
        "bins": True,
        "live": False,
        "private": False,
        "tpa": False,
        "centre_name": "EMG",
        "force": False,
        "out": str(tmp_path),
        "upload_study": "ERP000000",
        "genome_info": str(tmp_path / "genome_info.tsv"),
        "test_suffix": None,
        "verbose": False,
    }
    return GenomeUpload(args)

@pytest.fixture
def genome_upload_private_instance(tmp_path):
    args = {
        "bins": True,
        "live": False,
        "private": True,
        "tpa": False,
        "centre_name": "EMG",
        "force": False,
        "out": str(tmp_path),
        "upload_study": "ERP000000",
        "genome_info": str(tmp_path / "genome_info.tsv"),
        "test_suffix": None,
        "verbose": False,
    }
    return GenomeUpload(args)

@responses.activate
def test_all_public_get_metadata_with_privacy_success(genome_upload_public_instance):
    sample_accession = "SAMN00000001"
    responses.add(
        responses.POST,
        "https://www.ebi.ac.uk/ena/portal/api/search",
        json=[{
            "sample_accession": sample_accession,
            "collection_date": "2022-01-01",
            "country": "France",
            "location": "48.8566 N 2.3522 E"
        }]
    )

    metadata = genome_upload_public_instance.get_metadata_with_privacy(sample_accession, privacy_status=False)
    assert metadata["country"] == "France"
    assert metadata["latitude"].startswith("48.85")
    assert metadata["longitude"].startswith("2.35")
    assert metadata["collection_date"] == "2022-01-01"

@pytest.mark.parametrize(
    "uploader, missing_value",
    [("genome_upload_public_instance", MISSING_VALUE_PUBLIC), ("genome_upload_private_instance", MISSING_VALUE_PRIVATE)],
)
@responses.activate
def test_get_metadata_with_privacy_missing_fields(request, uploader, missing_value):
    # the missing value follows --private, even for a sample found with the public API
    genome_upload_instance = request.getfixturevalue(uploader)
    # Mock ENA sample API response with missing fields
    sample_accession = "SAMN00000002"
    responses.add(
        responses.POST,
        "https://www.ebi.ac.uk/ena/portal/api/search",
        json=[{
            "sample_accession": sample_accession,
            "collection_date": "",
            "country": "",
            "location": ""
        }]
    )

    metadata = genome_upload_instance.get_metadata_with_privacy(sample_accession, privacy_status=False)

    assert metadata == {
        "country": missing_value,
        "latitude": missing_value,
        "longitude": missing_value,
        "collection_date": missing_value,
    }

@responses.activate
def test_get_sample_metadata_private_submission_public_sample(monkeypatch, genome_upload_private_instance, public_sample_data):
    # Simulate first privacy attempt returns None, second returns valid data
    def emulate_get_metadata_with_privacy(accession, privacy_status):
        if privacy_status is False:
            return None
        else:
            metadata_dict = get_location_metadata(public_sample_data, BIN_CHECKLIST, MISSING_VALUE_PRIVATE)
            if metadata_dict:
                metadata_dict["collection_date"] = get_collection_date(
                    public_sample_data["collection_date"], MISSING_VALUE_PRIVATE
                )
                return metadata_dict
            else:
                return None

    monkeypatch.setattr(genome_upload_private_instance, "get_metadata_with_privacy", emulate_get_metadata_with_privacy)
    metadata = genome_upload_private_instance.get_sample_metadata("SAMEA7687881")

    assert metadata["country"] == "Norway"
    assert metadata["latitude"].startswith("66.07")
    assert metadata["longitude"].startswith("12.58")
    assert metadata["collection_date"] == "2019-06-11"

MISSING = object()  # stands for the privacy-specific missing value


@pytest.mark.parametrize("missing_value", [MISSING_VALUE_PRIVATE, MISSING_VALUE_PUBLIC])
@pytest.mark.parametrize(
    "value, expected",
    [
        ("Norway", "Norway"),
        ("Norway:Bodo", "Norway"),
        ("Norway: Bodo, Nordland", "Norway"),
        ("Czechia", "Czechia"),
        ("missing: control sample", "missing: control sample"),
        ("not collected", "not collected"),
        # matched exactly, as the checklist spells it
        ("Not Collected", MISSING),
        ("Turkey", MISSING),
        ("Atlantis", MISSING),
        ("", MISSING),
        ("NA", MISSING),
    ],
)
def test_location_metadata_country(value, expected, missing_value):
    expected = missing_value if expected is MISSING else expected
    # private samples carry latitude and longitude, public ones carry location
    private_sample = {"sample_accession": "SAMEA1", "country": value, "latitude": "66.07", "longitude": "12.58"}
    public_sample = {"sample_accession": "SAMEA1", "country": value, "location": "66.07 N 12.58 E"}
    assert get_location_metadata(private_sample, BIN_CHECKLIST, missing_value)["country"] == expected
    assert get_location_metadata(public_sample, BIN_CHECKLIST, missing_value)["country"] == expected


@pytest.mark.parametrize(
    "value, expected",
    [
        ("Norway", "Norway"),
        # matched exactly, as the checklist spells it
        ("norway", MISSING_VALUE_PRIVATE),
        ("Not Collected", MISSING_VALUE_PRIVATE),
        # accepted for other fields, but not by this checklist's country list
        ("missing", MISSING_VALUE_PRIVATE),
        ("restricted access", MISSING_VALUE_PRIVATE),
    ],
)
def test_normalise_country_uses_only_checklist_values(value, expected):
    allowed = frozenset({"Norway", "not collected", "not provided"})
    assert normalise_country(value, allowed, MISSING_VALUE_PRIVATE) == expected


@pytest.mark.parametrize("missing_value", [MISSING_VALUE_PRIVATE, MISSING_VALUE_PUBLIC])
@pytest.mark.parametrize(
    "value, expected",
    [
        ("66.07", "66.07000000"),
        ("-12.5800000049", "-12.58000000"),
        ("not collected", "not collected"),
        ("Restricted Access", "restricted access"),
        ("", MISSING),
        ("not available", MISSING),
        ("NaN", MISSING),
    ],
)
def test_location_metadata_coordinates(value, expected, missing_value):
    expected = missing_value if expected is MISSING else expected
    sample = {"sample_accession": "SAMEA1", "country": "Norway", "latitude": value, "longitude": value}
    metadata = get_location_metadata(sample, BIN_CHECKLIST, missing_value)
    assert metadata["latitude"] == metadata["longitude"] == expected


# a given value that can't be read must not be dropped silently
@pytest.mark.parametrize("value", ["north-ish", "66.07N", "inf"])
def test_location_metadata_unparsable_coordinate_raises(value):
    sample = {"sample_accession": "SAMEA1", "country": "Norway", "latitude": value, "longitude": "12.58"}
    with pytest.raises(ValueError, match=f"Coordinate '{value}' could not be parsed."):
        get_location_metadata(sample, BIN_CHECKLIST, MISSING_VALUE_PRIVATE)


@responses.activate
def test_unparsable_sample_metadata_names_the_sample(genome_upload_public_instance):
    responses.add(
        responses.POST,
        "https://www.ebi.ac.uk/ena/portal/api/search",
        json=[{"sample_accession": "SAMEA1", "collection_date": "2019/06/11 10:00", "country": "Norway", "location": "66.07 N 12.58 E"}],
    )
    with pytest.raises(ValueError, match="Collection date '2019/06/11 10:00' could not be parsed. Check metadata for sample SAMEA1."):
        genome_upload_public_instance.get_metadata_with_privacy("SAMEA1", privacy_status=False)
