import json
from urllib.parse import parse_qs

import pytest
import responses
from requests.exceptions import ConnectionError, HTTPError

from genomeuploader.ena import EnaQuery, get_checklist_countries, parse_checklist_countries
from genomeuploader.exceptions import EnaParseError


def read_json(path):
    with open(path, "r") as jpath:
        return json.load(jpath)


def read_xml(path):
    with open(path, "r") as xpath:
        return xpath.read()


@responses.activate
def test_ena_study(public_study_data, private_study_data, public_study_json, private_study_xml):
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_study_json))

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/studies/xml/ERP125469",
        body=read_xml(private_study_xml),
        content_type="application/xml",
    )

    ena_study_public = EnaQuery(accession="ERP125469", query_type="study", private=False)

    ena_study_private = EnaQuery(
        accession="ERP125469",
        query_type="study",
        private=True,
    )
    assert ena_study_public.build_query() == public_study_data
    assert ena_study_private.build_query() == private_study_data


@responses.activate
def test_ena_run(public_run_data, private_run_data, public_run_json, private_run_json):
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_run_json))

    responses.add(responses.GET, "https://www.ebi.ac.uk/ena/submit/report/runs/ERR4918394", json=read_json(private_run_json))

    ena_run_public = EnaQuery(accession="ERR4918394", query_type="run", private=False)

    ena_run_private = EnaQuery(accession="ERR4918394", query_type="run", private=True)
    assert ena_run_public.build_query() == public_run_data
    assert ena_run_private.build_query() == private_run_data
    # the platform must be requested explicitly, otherwise manifests get PLATFORM "None"
    public_request_fields = parse_qs(responses.calls[0].request.body)["fields"][0].split(",")
    assert "instrument_model" in public_request_fields


@responses.activate
def test_ena_run_from_assembly(public_run_from_assembly_xml, public_runs_from_coassembly_xml, private_run_from_assembly_xml):
    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/browser/api/xml/ERZ2626953",
        body=read_xml(public_run_from_assembly_xml),
        content_type="application/xml",
    )

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/browser/api/xml/ERZ27230724",
        body=read_xml(public_runs_from_coassembly_xml),
        content_type="application/xml",
    )

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/analyses/xml/ERZ2626953",
        body=read_xml(private_run_from_assembly_xml),
        content_type="application/xml",
    )

    ena_run_from_assembly_public = EnaQuery(accession="ERZ2626953", query_type="run_assembly", private=False)
    ena_run_from_assembly_private = EnaQuery(accession="ERZ2626953", query_type="run_assembly", private=True)
    ena_runs_from_coassembly_public = EnaQuery(accession="ERZ27230724", query_type="run_assembly", private=False)

    assert ena_run_from_assembly_public.build_query() == ["ERR4918394"]
    assert ena_run_from_assembly_private.build_query() == ["ERR4918394"]
    assert ena_runs_from_coassembly_public.build_query() == ["SRR1632795", "SRR1632796", "SRR1632797"]


@responses.activate
def test_ena_run_from_assembly_missing_run_ref():
    xml_without_run_ref = "<ANALYSIS_SET><ANALYSIS><IDENTIFIERS><PRIMARY_ID>ERZ0000001</PRIMARY_ID></IDENTIFIERS></ANALYSIS></ANALYSIS_SET>"
    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/browser/api/xml/ERZ0000001",
        body=xml_without_run_ref,
        content_type="application/xml",
    )
    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/analyses/xml/ERZ0000001",
        body=xml_without_run_ref,
        content_type="application/xml",
    )

    ena_run_from_assembly_public = EnaQuery(accession="ERZ0000001", query_type="run_assembly", private=False)
    ena_run_from_assembly_private = EnaQuery(accession="ERZ0000001", query_type="run_assembly", private=True)

    assert ena_run_from_assembly_public.build_query() is None
    assert ena_run_from_assembly_private.build_query() is None


@responses.activate
def test_ena_study_runs(public_study_runs_json, private_study_runs_json):
    """response mock limited to 10 runs for the study, need to check if there is page limit"""
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_study_runs_json))

    responses.add(responses.GET, "https://www.ebi.ac.uk/ena/submit/report/runs/ERP125469", json=read_json(private_study_runs_json))

    ena_study_runs_public = EnaQuery(accession="ERP125469", query_type="study_runs", private=False)

    ena_study_runs_private = EnaQuery(accession="ERP125469", query_type="study_runs", private=True)

    assert len(ena_study_runs_public.build_query()) == 10 and len(ena_study_runs_private.build_query()) == 10


@responses.activate
def test_ena_sample(public_sample_data, private_sample_data, public_sample_json, private_sample_xml):
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_sample_json))

    responses.add(responses.GET, "https://www.ebi.ac.uk/ena/submit/report/samples/xml/ERS5444411", body=read_xml(private_sample_xml))

    ena_sample_public = EnaQuery(accession="SAMEA7687881", query_type="sample", private=False)

    ena_sample_private = EnaQuery(accession="ERS5444411", query_type="sample", private=True)

    assert ena_sample_public.build_query() == public_sample_data
    assert ena_sample_private.build_query() == private_sample_data


@responses.activate
def test_ena_assembly_info(public_assembly_info_data, private_assembly_info_data, public_assembly_info_json, private_assembly_info_xml):
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_assembly_info_json))

    responses.add(responses.GET, "https://www.ebi.ac.uk/ena/browser/api/xml/ERZ23498047",
                  body=read_xml(private_assembly_info_xml))

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/analyses/xml/ERZ23498047",
        body=read_xml(private_assembly_info_xml),
        content_type="application/xml",
    )

    ena_assembly_info_public = EnaQuery(accession="ERZ23498047", query_type="assembly", private=False)
    ena_assembly_info_private = EnaQuery(accession="ERZ23498047", query_type="assembly", private=True)

    assert ena_assembly_info_public.build_query() == public_assembly_info_data
    assert ena_assembly_info_private.build_query() == private_assembly_info_data


@responses.activate
def test_ena_exceptions(monkeypatch):
    ena_query = EnaQuery(
        accession="ERP125469",
        query_type="study",
        private=True,
    )

    public_api_data = {
        "format": "json",
        "includeMetagenomes": True,
        "dataPortal": "ena",
        "result": "study",
        "query": "secondary_study_accession=ERP125469",
        "fields": "study_accession,study_title,study_description",
    }

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/studies/ERP125469",
        body=ConnectionError("Test retry private error"),
    )

    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", body=ConnectionError("Test retry public error"))

    with pytest.raises(
        ValueError,
        match="Could not find ERP125469 in ENA after 3 attempts. Error: Test retry private error",
    ):
        ena_query.retry_or_handle_request_error(
            request=ena_query.get_request,
            url="https://www.ebi.ac.uk/ena/submit/report/studies/ERP125469",
        )
    assert responses.assert_call_count("https://www.ebi.ac.uk/ena/submit/report/studies/ERP125469", 3)

    with pytest.raises(ValueError, match="Could not find ERP125469 in ENA after 3 attempts. Error: Test retry public error"):
        ena_query.retry_or_handle_request_error(request=ena_query.post_request, data=public_api_data)
    assert responses.assert_call_count("https://www.ebi.ac.uk/ena/portal/api/search", 3)

    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/studies/ERPXYZ",
        body=HTTPError("Test failure error"),
    )

    with pytest.raises(HTTPError):
        ena_query.retry_or_handle_request_error(
            request=ena_query.get_request,
            url="https://www.ebi.ac.uk/ena/submit/report/studies/ERPXYZ",
        )
    assert responses.assert_call_count("https://www.ebi.ac.uk/ena/submit/report/studies/ERPXYZ", 1)


CHECKLIST_URL = "https://www.ebi.ac.uk/ena/browser/api/xml/ERC000050"


def test_parse_checklist_countries(checklist_xml):
    countries = parse_checklist_countries(checklist_xml)
    assert {"Czechia", "Turkiye", "North Macedonia", "South Sudan", "Norway", "Baltic Sea"} <= countries
    assert {"not provided", "missing: control sample", "missing: third party data"} <= countries
    assert not {"Turkey", "Swaziland", "Macedonia"} & countries


def test_parse_checklist_countries_without_country_field():
    with pytest.raises(EnaParseError):
        parse_checklist_countries("<CHECKLIST_SET><CHECKLIST><FIELD><LABEL>other</LABEL></FIELD></CHECKLIST></CHECKLIST_SET>")


@responses.activate
def test_get_checklist_countries_fetches_once_and_retries(checklist_xml, monkeypatch):
    monkeypatch.setattr("genomeuploader.ena.sleep", lambda _: None)
    get_checklist_countries.cache_clear()
    responses.add(responses.GET, CHECKLIST_URL, body=ConnectionError("reset"))
    responses.add(responses.GET, CHECKLIST_URL, body=checklist_xml)
    try:
        first = get_checklist_countries("ERC000050")
        second = get_checklist_countries("ERC000050")
    finally:
        get_checklist_countries.cache_clear()
    assert "Czechia" in first
    assert second is first
    assert len(responses.calls) == 2


@responses.activate
def test_ena_private_study_without_description():
    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/studies/xml/ERP125469",
        body="<STUDY_SET><STUDY><DESCRIPTOR><STUDY_TITLE>Title</STUDY_TITLE><STUDY_DESCRIPTION/></DESCRIPTOR></STUDY></STUDY_SET>",
        content_type="application/xml",
    )
    study = EnaQuery(accession="ERP125469", query_type="study", private=True).build_query()
    assert study == {"study_accession": "ERP125469", "study_title": "Title", "study_description": ""}


ASSEMBLY_ACCESSION = "ERZ0000001"


@responses.activate
def test_private_assembly_without_refs_falls_back_to_public():
    responses.add(
        responses.GET,
        f"https://www.ebi.ac.uk/ena/submit/report/analyses/xml/{ASSEMBLY_ACCESSION}",
        body="<ANALYSIS_SET><ANALYSIS/></ANALYSIS_SET>",
        content_type="application/xml",
    )
    public = {"study_accession": "PRJEB1", "sample_accession": "SAMEA1", "sampling_platform": "ILLUMINA"}
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=[public])

    assert EnaQuery(accession=ASSEMBLY_ACCESSION, query_type="assembly", private=True).build_query() == public


@responses.activate
def test_private_study_without_study_element_falls_back_to_public(public_study_json, public_study_data):
    responses.add(
        responses.GET,
        "https://www.ebi.ac.uk/ena/submit/report/studies/xml/ERP125469",
        body="<STUDY_SET/>",
        content_type="application/xml",
    )
    responses.add(responses.POST, "https://www.ebi.ac.uk/ena/portal/api/search", json=read_json(public_study_json))

    assert EnaQuery(accession="ERP125469", query_type="study", private=True).build_query() == public_study_data
