import json
import subprocess
import xml.etree.ElementTree as et
from datetime import datetime as dt
from pathlib import Path
from urllib.parse import parse_qs

import pytest
import requests
import responses as responses_lib

from genomeuploader.ena import CredentialsManager
from genomeuploader.ena_submit import EnaSubmit
from genomeuploader.genome_upload import *

ENA_DEV_REPORT_URL = "https://wwwdev.ebi.ac.uk/ena/submit/report"


def requests_body_fields(body) -> list:
    """Returns the 'fields' requested in a form-encoded ENA portal API POST body."""
    if isinstance(body, bytes):
        body = body.decode()
    return parse_qs(body)["fields"][0].split(",")


class Tests:
    @responses_lib.activate
    def test_register_genome_samples_in_ena_uses_webin_v2_queue(self, tmp_path, monkeypatch):
        monkeypatch.setattr("genomeuploader.ena_submit.CredentialsManager.get_credentials", lambda: ("user", "password"))
        monkeypatch.setattr("genomeuploader.ena_submit.time.sleep", lambda _: None)

        payload_xml = tmp_path / "submission.xml"
        payload_xml.write_text(
            "<WEBIN><SUBMISSION_SET><SUBMISSION><ACTIONS><ACTION><ADD/></ACTION></ACTIONS></SUBMISSION></SUBMISSION_SET><SAMPLE_SET><SAMPLE alias=\"genome_1\" center_name=\"EMG\"/></SAMPLE_SET></WEBIN>"
        )

        receipt_path = tmp_path / "submission_receipt.xml"
        queue_url = "https://wwwdev.ebi.ac.uk/ena/submit/webin-v2/submit/queue"
        poll_url = "https://wwwdev.ebi.ac.uk/ena/submit/webin-v2/submit/poll/ERA000001"
        final_receipt = '<RECEIPT success="true"><SAMPLE accession="ERS000001" alias="genome_1"/></RECEIPT>'

        responses_lib.add(responses_lib.POST, queue_url, json={"submissionId": "ERA000001", "_links": {"poll": {"href": poll_url}}}, status=200)
        responses_lib.add(responses_lib.GET, poll_url, body="queued", status=202)
        responses_lib.add(responses_lib.GET, poll_url, body=final_receipt, status=200, content_type="application/xml")

        ena_submit = EnaSubmit(payload_xml, receipt_path, 1, live=False)
        alias_map = ena_submit.register_genome_samples_in_ena()

        assert alias_map == {"genome_1": "ERS000001"}
        assert receipt_path.read_text() == final_receipt
        assert b"<WEBIN>" in responses_lib.calls[0].request.body


    def test_genomeuploader_end_to_end(self, tmp_path):
        timestamp = str(int(dt.timestamp(dt.now())))
        with open("tests/fixtures/input_fixture.tsv", "r") as f:
            lines = f.readlines()
        number_of_bins = len(lines) - 1
        command = [
            "python",
            "genomeuploader/genome_upload.py",
            "-u",
            "ERP159782",
            "--genome_info",
            "tests/fixtures/input_fixture.tsv",
            "--out",
            "tests/fixtures/",
            "--bins",
            "--test-suffix",
            f"end-to-end-{timestamp}",
        ]

        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, f"Run failed: {result.stderr}"

        # Check required output files
        expected_files = [
            "tests/fixtures/bin_upload/manifests_test/",
            "tests/fixtures/bin_upload/genome_samples.xml",
            "tests/fixtures/bin_upload/submission_receipt.xml",
            "tests/fixtures/bin_upload/registered_bins_test.tsv",
        ]
        for path in expected_files:
            assert Path(path).exists(), f"Missing expected output: {path}"

        # check registered samples tsv
        filepath = "tests/fixtures/bin_upload/registered_bins_test.tsv"
        with open(filepath, "r") as f:
            lines = f.readlines()
        # should have the same number of genomes (including header)
        assert len(lines) == number_of_bins + 1
        # should have sample id (ERS) and suffix from --test-suffix command
        assert "ERS" in "".join(lines) and "end-to-end" in "".join(lines)

        # without --centre_name the XML must not set center_name, so ENA takes it from the Webin account
        samples_xml = et.parse("tests/fixtures/bin_upload/genome_samples.xml").getroot()
        assert samples_xml.find("SUBMISSION_SET/SUBMISSION").get("center_name") is None
        assert all(sample.get("center_name") is None for sample in samples_xml.iter("SAMPLE"))

        # registered samples should get the centre name of the test Webin account
        auth = CredentialsManager.get_credentials()
        for line in lines[1:]:
            sample_accession = line.strip().split("\t")[1]
            response = requests.get(f"{ENA_DEV_REPORT_URL}/samples/xml/{sample_accession}", auth=auth)
            assert response.status_code == 200, f"Could not fetch {sample_accession}: {response.text}"
            sample = et.fromstring(response.content).find("SAMPLE")
            assert sample.get("center_name") == "EBI-EMG"

    def test_genomeuploader_re_register_samples(self, tmp_path):
        timestamp = str(int(dt.timestamp(dt.now())))
        with open("tests/fixtures/input_fixture.tsv", "r") as f:
            lines = f.readlines()
        number_of_bins1 = len(lines) - 1
        command = [
            "python",
            "genomeuploader/genome_upload.py",
            "-u",
            "ERP159782",
            "--genome_info",
            "tests/fixtures/input_fixture.tsv",
            "--out",
            "tests/fixtures/",
            "--bins",
            "--test-suffix",
            f"registered-{timestamp}",
            "--centre_name",
            "EMG",
        ]
        result1 = subprocess.run(command, capture_output=True, text=True)
        assert result1.returncode == 0, f"First run failed: {result1.stderr}"

        with open("tests/fixtures/input_with_registered_fixture.tsv", "r") as f:
            lines = f.readlines()
        number_of_bins2 = len(lines) - 1
        command = [
            "python",
            "genomeuploader/genome_upload.py",
            "-u",
            "ERP159782",
            "--genome_info",
            "tests/fixtures/input_with_registered_fixture.tsv",
            "--out",
            "tests/fixtures/",
            "--bins",
            "--test-suffix",
            f"registered-{timestamp}",
            "--centre_name",
            "EMG",
        ]
        result2 = subprocess.run(command, capture_output=True, text=True)
        assert result2.returncode == 0, f"Second run failed: {result2.stderr}"

        # Check required output files
        expected_files = [
            "tests/fixtures/bin_upload/manifests_test/",
            "tests/fixtures/bin_upload/genome_samples.xml",
            "tests/fixtures/bin_upload/genome_samples_retry.xml",
            "tests/fixtures/bin_upload/submission_receipt.xml",
            "tests/fixtures/bin_upload/submission_receipt_retry.xml",
            "tests/fixtures/bin_upload/registered_bins_test.tsv",
        ]
        for path in expected_files:
            assert Path(path).exists(), f"Missing expected output: {path}"

        # check registered samples tsv
        filepath = "tests/fixtures/bin_upload/registered_bins_test.tsv"
        with open(filepath, "r") as f:
            lines = f.readlines()
        # should have 3 lines + header
        assert len(lines) == number_of_bins2 + 1
        # Check sample count, retry XML should include only new genomes, excluding registered in first round
        # genome_samples will still contain all of them
        with open("tests/fixtures/bin_upload/genome_samples.xml") as f:
            assert f.read().count("alias=") == number_of_bins2
        with open("tests/fixtures/bin_upload/genome_samples_retry.xml") as f:
            assert f.read().count("alias=") == number_of_bins2 - number_of_bins1

    @responses_lib.activate
    def test_genomeuploader_extract_ena_info_assembly(self, tmp_path):
        genome_info = {
            "MAG1": {
                "accessions": ["ERZ23498047"],
                "accessionType": "assembly",
                "co-assembly": False,
            }
        }

        # 1. assembly_info query
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[{"study_accession": "PRJEB71644", "sample_accession": "SAMEA114545946", "sampling_platform": "ILLUMINA"}],
        )
        responses_lib.add(
            responses_lib.GET,
            "https://www.ebi.ac.uk/ena/browser/api/xml/ERZ23498047",
            body='<ANALYSIS_SET><ANALYSIS><RUN_REF accession="ERR4918394"/></ANALYSIS></ANALYSIS_SET>',
            content_type="application/xml",
        )
        # 2. study query (called by get_project_description)
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[{"study_accession": "PRJEB71644", "study_description": "Test metagenome study"}],
        )
        # 3. sample query (called by get_sample_metadata)
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[{"sample_accession": "SAMEA114545946", "collection_date": "2021-01-01", "country": "USA", "location": "40.7128 N 74.0060 W"}],
        )

        args = {
            "bins": True,
            "live": False,
            "private": False,
            "tpa": False,
            "centre_name": "EMG",
            "force": False,
            "out": str(tmp_path),
            "upload_study": "ERP000000",
            "genome_info": str(tmp_path) + "genome_info.tsv",
            "test_suffix": None,
        }
        gu = GenomeUpload(args)
        gu.extract_ena_info(genome_info)

        assert genome_info["MAG1"]["study"] == "PRJEB71644"
        assert genome_info["MAG1"]["sequencingMethod"] == "ILLUMINA"
        assert genome_info["MAG1"]["description"] == "Test metagenome study"
        assert genome_info["MAG1"]["sample_accessions"] == "SAMEA114545946"
        assert genome_info["MAG1"]["collectionDate"] == "2021-01-01"
        assert genome_info["MAG1"]["country"] == "USA"
        assert genome_info["MAG1"]["accessions"] == "ERZ23498047"
        assert genome_info["MAG1"]["run_ref"] == ["ERR4918394"]

    @responses_lib.activate
    def test_genomeuploader_extract_ena_info_run(self, tmp_path):
        genome_info = {
            "MAG1": {
                "accessions": ["SRR12059190"],
                "accessionType": "run",
                "co-assembly": False,
            }
        }

        # 1. run query
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[
                {
                    "run_accession": "SRR12059190",
                    "secondary_study_accession": "SRP272267",
                    "sample_accession": "SAMN15965141",
                    "instrument_model": "Illumina NovaSeq 6000",
                }
            ],
        )
        # 2. study query (called by get_project_description)
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[{"study_accession": "SRP272267", "study_description": "Test run study"}],
        )
        # 3. sample query (called by get_sample_metadata)
        responses_lib.add(
            responses_lib.POST,
            "https://www.ebi.ac.uk/ena/portal/api/search",
            json=[{"sample_accession": "SAMN15965141", "collection_date": "2020-06-15", "country": "Germany", "location": "52.5200 N 13.4050 E"}],
        )

        args = {
            "bins": True,
            "live": False,
            "private": False,
            "tpa": False,
            "centre_name": "EMG",
            "force": False,
            "out": str(tmp_path),
            "upload_study": "ERP000000",
            "genome_info": str(tmp_path) + "genome_info.tsv",
            "test_suffix": None,
        }
        gu = GenomeUpload(args)
        gu.extract_ena_info(genome_info)

        assert genome_info["MAG1"]["study"] == "SRP272267"
        # the run query must ask ENA for the platform (regression: it was dropped and PLATFORM became "None")
        assert "instrument_model" in requests_body_fields(responses_lib.calls[0].request.body)
        assert genome_info["MAG1"]["sequencingMethod"] == "Illumina NovaSeq 6000"
        assert genome_info["MAG1"]["description"] == "Test run study"
        assert genome_info["MAG1"]["sample_accessions"] == "SAMN15965141"
        assert genome_info["MAG1"]["collectionDate"] == "2020-06-15"
        assert genome_info["MAG1"]["country"] == "Germany"
        assert genome_info["MAG1"]["accessions"] == "SRR12059190"
        assert genome_info["MAG1"]["run_ref"] == "SRR12059190"

    @staticmethod
    def _manifest_test_setup(tmp_path, text_manifest=False, run_ref=None):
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
            "text_manifest": text_manifest,
        }
        gu = GenomeUpload(args)
        genome_info = {
            "genome_name": "MAG1",
            "alias": "MAG1",
            "coverageDepth": 10.0,
            "assembler": "megahit_v1.0.0",
            "sequencingMethod": "ILLUMINA",
            "study": "PRJEB000000",
            "accessionType": "assembly",
            "accessions": "ERZ0000001",
            "genome_path": str(tmp_path / "MAG1.fa.gz"),
            "co-assembly": False,
            "chromosome_level": False,
            "run_ref": run_ref,
        }
        gu.generate_genome_manifest(genome_info, {"MAG1": "ERS0000001"})
        return gu

    def test_generate_genome_manifest_excludes_run_ref_when_missing(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path)
        manifest = json.loads((gu.manifest_dir / "MAG1.json").read_text())
        assert "run_ref" not in manifest

    def test_generate_genome_text_manifest_excludes_run_ref_when_missing(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path, text_manifest=True)
        manifest_text = (gu.manifest_dir / "MAG1.manifest").read_text()
        assert "RUN_REF\t" not in manifest_text

    def test_generate_genome_manifest_json_only_by_default(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path, run_ref="ERR0000001")

        assert not (gu.manifest_dir / "MAG1.manifest").exists()
        manifest = json.loads((gu.manifest_dir / "MAG1.json").read_text())
        assert manifest["study"] == "ERP000000"
        assert manifest["sample"] == "ERS0000001"
        assert manifest["assemblyname"] == "MAG1"
        assert manifest["assembly_type"] == "binned metagenome"
        assert manifest["coverage"] == 10.0
        assert manifest["program"] == "megahit_v1.0.0"
        assert manifest["platform"] == "ILLUMINA"
        assert manifest["moleculetype"] == "genomic DNA"
        assert manifest["run_ref"] == "ERR0000001"
        assert manifest["fasta"] == {"value": str((tmp_path / "MAG1.fa.gz").resolve())}
        assert "files" not in manifest

    def test_generate_genome_manifest_text_only_with_flag(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path, text_manifest=True, run_ref="ERR0000001")

        assert not (gu.manifest_dir / "MAG1.json").exists()
        lines = (gu.manifest_dir / "MAG1.manifest").read_text().splitlines()
        assert "STUDY\tERP000000" in lines
        assert "RUN_REF\tERR0000001" in lines
        assert f"FASTA\t{(tmp_path / 'MAG1.fa.gz').resolve()}" in lines

    def test_genomeuploader_coassembly_end_to_end(self, tmp_path):
        timestamp = str(int(dt.timestamp(dt.now())))
        with open("tests/fixtures/input_coassembly_fixture.tsv", "r") as f:
            lines = f.readlines()
        number_of_bins = len(lines) - 1
        command = [
            "python",
            "genomeuploader/genome_upload.py",
            "-u",
            "ERP159782",
            "--genome_info",
            "tests/fixtures/input_coassembly_fixture.tsv",
            "--out",
            "tests/fixtures/",
            "--bins",
            "--test-suffix",
            f"end-to-end-coassembly-{timestamp}",
            "--centre_name",
            "EMG",
        ]

        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, f"Run with coassembly submission failed: {result.stderr}"

        # Check required output files
        expected_files = [
            "tests/fixtures/bin_upload/manifests_test/",
            "tests/fixtures/bin_upload/genome_samples.xml",
            "tests/fixtures/bin_upload/submission_receipt.xml",
            "tests/fixtures/bin_upload/registered_bins_test.tsv",
        ]
        for path in expected_files:
            assert Path(path).exists(), f"Missing expected output: {path}"

        # check registered samples tsv
        filepath = "tests/fixtures/bin_upload/registered_bins_test.tsv"
        with open(filepath, "r") as f:
            lines = f.readlines()
        # should have the same number of genomes (including header)
        assert len(lines) == number_of_bins + 1
        # should have sample id (ERS) and suffix from --test-suffix command
        assert "ERS" in "".join(lines) and "end-to-end" in "".join(lines)


GENOME_INFO_HEADER = [
    "genome_name",
    "genome_path",
    "accessions",
    "assembly_software",
    "binning_software",
    "binning_parameters",
    "stats_generation_software",
    "completeness",
    "contamination",
    "genome_coverage",
    "metagenome",
    "co-assembly",
    "broad_environment",
    "local_environment",
    "environmental_medium",
    "rRNA_presence",
    "NCBI_lineage",
]


def make_offline_uploader(tmp_path, accessions="ERR6769700", co_assembly="False", live=False):
    """Builds a GenomeUpload for one bin; only validate_metadata_tsv() is used, so nothing is sent to ENA."""
    genome_path = Path("tests/fixtures/ERR6769700_bin.1.fa.gz").resolve()
    row = [
        "ERR6769700_bin.1",
        str(genome_path),
        accessions,
        "megahit_v1.2.9",
        "MGnify-genomes-generation-pipeline_v1.0.0",
        "default",
        "CheckM2_v1.0.1",
        "90.81314",
        "0.59",
        "14.2",
        "chicken gut metagenome",
        co_assembly,
        "chicken",
        "gut",
        "mucosa",
        "True",
        "d__Bacteria;p__Firmicutes;c__Bacilli;o__Lactobacillales;f__Lactobacillaceae;g__Lactobacillus;s__Lactobacillus crispatus",
    ]
    genome_info = tmp_path / "genome_info.tsv"
    genome_info.write_text("\t".join(GENOME_INFO_HEADER) + "\n" + "\t".join(row) + "\n")
    args = {
        "upload_study": "ERP159782",
        "genome_info": str(genome_info),
        "chromosome_info": None,
        "mags": False,
        "bins": True,
        "out": str(tmp_path / "out"),
        "force": False,
        "live": live,
        "test_suffix": None if live else "offline",
        "tpa": False,
        "centre_name": "EMG",
        "private": False,
        "verbose": False,
    }
    return GenomeUpload(args)


@pytest.mark.parametrize("live", [True, False])
def test_validate_metadata_tsv_keeps_genome_name(tmp_path, live):
    genome_info = make_offline_uploader(tmp_path, live=live).validate_metadata_tsv()
    for gen in genome_info:
        assert genome_info[gen][GENOME_NAME_FIELD] == "ERR6769700_bin.1"


@pytest.mark.parametrize("accessions", ["ERR12", "XYZ6769700", "ERR6769700,ERR6769701,ERR12"])
def test_validate_metadata_tsv_rejects_bad_accessions(tmp_path, accessions):
    uploader = make_offline_uploader(tmp_path, accessions=accessions, co_assembly="True" if "," in accessions else "False")
    with pytest.raises(ValueError, match="ERR6769700_bin.1"):
        uploader.validate_metadata_tsv()


def test_validate_metadata_tsv_coassembly_discrepancy_message(tmp_path):
    uploader = make_offline_uploader(tmp_path, accessions="ERR6769700", co_assembly="True")
    with pytest.raises(ValueError, match="discrepancy.*co-assembly status: ERR6769700_bin.1$"):
        uploader.validate_metadata_tsv()


class FakeTaxonFinder:
    """Replaces TaxonFinder so that extract_genomes_info() does not query ENA."""

    def __init__(self, lineage):
        self.taxid = "1"
        self.scientific_name = "fake"


@pytest.mark.parametrize("live", [True, False])
@pytest.mark.parametrize("accessions, accession_type", [("ERR6769700", "run"), ("ERZ6769700", "assembly")])
def test_extract_genomes_info_offline(tmp_path, monkeypatch, live, accessions, accession_type):
    monkeypatch.setattr("genomeuploader.genome_upload.TaxonFinder", FakeTaxonFinder)
    genome_info = make_offline_uploader(tmp_path, accessions=accessions, live=live).extract_genomes_info()
    for gen in genome_info:
        assert genome_info[gen][GENOME_NAME_FIELD] == "ERR6769700_bin.1"
        assert genome_info[gen]["accessionType"] == accession_type


def test_combine_ena_info_coassembly_lists_each_value_once():
    def run_info(instrument, sample):
        return {
            "instrumentModel": instrument,
            "collectionDate": "2021-01-01",
            "country": "Norway",
            "study": "ERP1",
            "projectDescription": "description",
            "sampleAccession": sample,
            "latitude": "66.07",
            "longitude": "12.58",
            "run_ref": None,
        }

    ena_dict = {
        "ERR1": run_info("Illumina NovaSeq 6000", "SAMEA1"),
        "ERR2": run_info("Illumina NovaSeq 6000", "SAMEA1"),
        "ERR3": run_info("DNBSEQ-G400", "SAMEA2"),
        "ERR4": run_info("Illumina NovaSeq 6000", "SAMEA2"),
    }
    genome_info = {"MAG1": {"co-assembly": True, "accessions": list(ena_dict)}}

    combine_ena_info(genome_info, ena_dict)

    assert genome_info["MAG1"]["sequencingMethod"] == "Illumina NovaSeq 6000,DNBSEQ-G400"
    assert genome_info["MAG1"]["sample_accessions"] == "SAMEA1,SAMEA2"
    assert genome_info["MAG1"]["accessions"] == "ERR1,ERR2,ERR3,ERR4"
