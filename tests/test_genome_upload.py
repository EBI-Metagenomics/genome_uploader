import json
import re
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
from genomeuploader.constants import HQ, MQ
from genomeuploader.exceptions import SampleRegistrationError
from factories import make_ena_metadata, make_genome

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
        genome_info = {"MAG1": make_genome(accessions=["ERZ23498047"], accession_type="assembly")}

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

        ena = genome_info["MAG1"].ena
        assert ena.study == "PRJEB71644"
        assert ena.sequencing_methods == ["ILLUMINA"]
        assert ena.project_description == "Test metagenome study"
        assert ena.sample_accessions == ["SAMEA114545946"]
        assert ena.collection_date == "2021-01-01"
        assert ena.country == "USA"
        assert ena.run_accessions == ["ERR4918394"]

    @responses_lib.activate
    def test_genomeuploader_extract_ena_info_run(self, tmp_path):
        genome_info = {"MAG1": make_genome(accessions=["SRR12059190"], accession_type="run")}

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

        ena = genome_info["MAG1"].ena
        assert ena.study == "SRP272267"
        # the run query must ask ENA for the platform (regression: it was dropped and PLATFORM became "None")
        assert "instrument_model" in requests_body_fields(responses_lib.calls[0].request.body)
        assert ena.sequencing_methods == ["Illumina NovaSeq 6000"]
        assert ena.project_description == "Test run study"
        assert ena.sample_accessions == ["SAMN15965141"]
        assert ena.collection_date == "2020-06-15"
        assert ena.country == "Germany"
        assert ena.run_accessions == ["SRR12059190"]

    @staticmethod
    def _manifest_test_setup(tmp_path, text_manifest=False, run_accessions=(), alias="MAG1"):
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
        genome = make_genome(
            alias=alias,
            genome_coverage=10.0,
            assembly_software="megahit_v1.0.0",
            accession_type="assembly",
            accessions=["ERZ0000001"],
            genome_path=str(tmp_path / "MAG1.fa.gz"),
        )
        genome.ena = make_ena_metadata(study="PRJEB000000", sequencing_methods=["ILLUMINA"], run_accessions=list(run_accessions))
        gu.generate_genome_manifest(genome, "ERS0000001")
        return gu

    @pytest.mark.parametrize("text_manifest, extension", [(False, "json"), (True, "manifest")])
    def test_manifest_file_is_named_after_genome_name(self, tmp_path, text_manifest, extension):
        # with --test-suffix the alias differs from genome_name; scripts look for <genome_name>.<extension>
        gu = self._manifest_test_setup(tmp_path, text_manifest=text_manifest, alias="MAG1_end-to-end-1")
        assert [path.name for path in gu.manifest_dir.iterdir()] == [f"MAG1.{extension}"]

    def test_generate_genome_manifest_excludes_run_ref_when_missing(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path)
        manifest = json.loads((gu.manifest_dir / "MAG1.json").read_text())
        assert "run_ref" not in manifest

    def test_generate_genome_text_manifest_excludes_run_ref_when_missing(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path, text_manifest=True)
        manifest_text = (gu.manifest_dir / "MAG1.manifest").read_text()
        assert "RUN_REF\t" not in manifest_text

    def test_generate_genome_manifest_json_only_by_default(self, tmp_path):
        gu = self._manifest_test_setup(tmp_path, run_accessions=["ERR0000001"])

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
        gu = self._manifest_test_setup(tmp_path, text_manifest=True, run_accessions=["ERR0000001"])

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


def make_offline_uploader(
    tmp_path,
    accessions="ERR6769700",
    co_assembly="False",
    live=False,
    completeness="90.81314",
    contamination="0.59",
):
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
        completeness,
        contamination,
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


@pytest.mark.parametrize(
    "accessions, co_assembly, message",
    [
        ("ERR6769700,ERZ6769700", "True", "Run and assembly accessions can't be mixed"),
        ("ERZ6769700,ERR6769700,ERR6769701", "True", "Run and assembly accessions can't be mixed"),
        ("ERZ6769700,ERZ6769701", "False", "Only one assembly accession is allowed per genome"),
        ("ERZ6769700,ERZ6769701", "True", "Only one assembly accession is allowed per genome"),
    ],
)
def test_validate_metadata_tsv_rejects_mixed_or_several_assemblies(tmp_path, accessions, co_assembly, message):
    uploader = make_offline_uploader(tmp_path, accessions=accessions, co_assembly=co_assembly)
    with pytest.raises(ValueError, match=f"^{message} for the following genomes: ERR6769700_bin.1$"):
        uploader.validate_metadata_tsv()


@pytest.mark.parametrize("co_assembly", ["True", "False"])
def test_validate_metadata_tsv_accepts_one_assembly(tmp_path, co_assembly):
    make_offline_uploader(tmp_path, accessions="ERZ6769700", co_assembly=co_assembly).validate_metadata_tsv()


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
    for genome in genome_info.values():
        assert genome.genome_name == "ERR6769700_bin.1"
        assert genome.accession_type == accession_type


def test_combine_ena_info_coassembly_lists_each_value_once():
    def run_info(instrument, sample):
        return make_ena_metadata(sequencing_methods=[instrument], sample_accessions=[sample], run_accessions=[])

    ena_info = {
        "ERR1": run_info("Illumina NovaSeq 6000", "SAMEA1"),
        "ERR2": run_info("Illumina NovaSeq 6000", "SAMEA1"),
        "ERR3": run_info("DNBSEQ-G400", "SAMEA2"),
        "ERR4": run_info("Illumina NovaSeq 6000", "SAMEA2"),
    }
    genomes = {"MAG1": make_genome(co_assembly=True, accessions=list(ena_info))}

    combine_ena_info(genomes, ena_info)

    assert genomes["MAG1"].ena.sequencing_methods == ["DNBSEQ-G400", "Illumina NovaSeq 6000"]
    assert genomes["MAG1"].ena.sample_accessions == ["SAMEA1", "SAMEA2"]
    assert genomes["MAG1"].ena.run_accessions == []


@pytest.mark.parametrize("field", ["collection_date", "country", "latitude", "longitude"])
@pytest.mark.parametrize(
    "values, expected",
    [
        # values are already normalised, so shared ones are kept as they are, missing-value terms too
        (["2021-01-01"], "2021-01-01"),
        (["not applicable"], "not applicable"),
        (["missing: third party data", "missing: third party data"], "missing: third party data"),
        (["2021-01-01", "2021-01-01"], "2021-01-01"),
        (["2021-01-01", "2022-01-01"], "not applicable"),
        (["2021-01-01", "not provided"], "not applicable"),
    ],
)
def test_combine_ena_info_sample_values(field, values, expected):
    ena_info = {f"ERR{i}": make_ena_metadata(**{field: value}) for i, value in enumerate(values)}
    genome = make_genome(co_assembly=len(values) > 1, accessions=list(ena_info))
    combine_ena_info({"MAG1": genome}, ena_info)
    assert getattr(genome.ena, field) == expected


def _offline_ena_uploader(tmp_path, monkeypatch):
    """GenomeUpload whose ENA queries return one public run with its study and sample."""
    answers = {
        "run": {"secondary_study_accession": "ERP1", "sample_accession": "SAMEA1", "instrument_model": "ILLUMINA"},
        "study": {"study_accession": "ERP1", "study_description": "run study"},
        "sample": {"sample_accession": "SAMEA1", "collection_date": "2021-01-01", "country": "Norway", "location": "66.07 N 12.58 E"},
    }
    calls = []

    class FakeEnaQuery:
        def __init__(self, accession, query_type, private=False):
            self.query_type = query_type

        def build_query(self):
            calls.append(self.query_type)
            return dict(answers[self.query_type])

    monkeypatch.setattr("genomeuploader.genome_upload.EnaQuery", FakeEnaQuery)
    return make_offline_uploader(tmp_path), calls


def test_extract_ena_info_reuses_backup(tmp_path, monkeypatch):
    uploader, calls = _offline_ena_uploader(tmp_path, monkeypatch)
    uploader.extract_ena_info({"MAG1": make_genome(accessions=["ERR1"])})
    assert calls == ["run", "study", "sample"]

    backup = [json.loads(line) for line in uploader.backup_file.read_text().splitlines()]
    assert backup == [{"ERR1": {
        "study": "ERP1",
        "project_description": "run study",
        "sample_accessions": ["SAMEA1"],
        "sequencing_methods": ["ILLUMINA"],
        "collection_date": "2021-01-01",
        "country": "Norway",
        "latitude": "66.07000000",
        "longitude": "12.58000000",
        "run_accessions": ["ERR1"],
    }}]

    calls.clear()
    genomes = {"MAG1": make_genome(accessions=["ERR1"])}
    uploader.extract_ena_info(genomes)
    assert calls == []
    assert genomes["MAG1"].ena.sequencing_methods == ["ILLUMINA"]


def test_extract_ena_info_refetches_backup_from_older_version(tmp_path, monkeypatch):
    uploader, calls = _offline_ena_uploader(tmp_path, monkeypatch)
    # keys written before the genome dataclasses
    uploader.backup_file.write_text(json.dumps({"ERR1": {"instrumentModel": "ILLUMINA", "study": "ERP1"}}) + "\n")

    genomes = {"MAG1": make_genome(accessions=["ERR1"])}
    uploader.extract_ena_info(genomes)

    assert calls == ["run", "study", "sample"]
    assert genomes["MAG1"].ena.project_description == "run study"
    # the old backup is replaced, so the next run can reuse it
    assert list(json.loads(uploader.backup_file.read_text())["ERR1"]) == [
        "study", "project_description", "sample_accessions", "sequencing_methods",
        "run_accessions", "collection_date", "country", "latitude", "longitude",
    ]


def test_write_genome_samples_xml(tmp_path):
    uploader = make_offline_uploader(tmp_path)
    genome = make_genome(alias="MAG1_x", accessions=["ERR1", "ERR2"], co_assembly=True)
    genome.ena = make_ena_metadata(study="ERP1", sample_accessions=["SAMEA1", "SAMEA2"])

    sample = et.parse(uploader.write_genome_samples_xml({"MAG1_x": genome})).find(".//SAMPLE")

    assert sample.get("alias") == "MAG1_x"
    assert sample.findtext("TITLE") == "binned_metagenome: MAG1_x"
    assert sample.findtext("SAMPLE_NAME/TAXON_ID") == "1"
    assert sample.findtext("DESCRIPTION") == (
        "This sample represents a binned_metagenome generated from the metagenomic runs ERR1,ERR2 of study ERP1."
    )
    attributes = {
        attr.findtext("TAG"): (attr.findtext("VALUE"), attr.findtext("UNITS"))
        for attr in sample.iter("SAMPLE_ATTRIBUTE")
    }
    assert attributes["project name"] == ("description", None)
    assert attributes["sequencing method"] == ("ILLUMINA", None)
    assert attributes["completeness score"] == ("90.81", "%")
    assert attributes["geographic location (latitude)"] == ("66.07", "DD")
    assert attributes["sample derived from"] == ("SAMEA1,SAMEA2", None)
    assert attributes["isolation_source"] == ("chicken gut metagenome", None)
    assert attributes["ENA-CHECKLIST"] == ("ERC000050", None)
    assert list(attributes) == [
        "project name",
        "sequencing method",
        "assembly software",
        "assembly quality",
        "binning software",
        "binning parameters",
        "completeness software",
        "completeness score",
        "contamination score",
        "isolation_source",
        "collection date",
        "geographic location (country and/or sea)",
        "geographic location (latitude)",
        "geographic location (longitude)",
        "broad-scale environmental context",
        "local environmental context",
        "environmental medium",
        "sample derived from",
        "metagenomic source",
        "taxonomic identity marker",
        "investigation type",
        "ENA-CHECKLIST",
    ]


@pytest.mark.parametrize(
    "completeness, contamination, expected_completeness, expected_contamination",
    [
        ("90.81314", "0.59", 90.81314, 0.59),
        ("90.81314", "", 90.81314, None),
        ("", "", None, None),
    ],
)
def test_bin_without_stats_leaves_them_out(
    tmp_path, monkeypatch, completeness, contamination, expected_completeness, expected_contamination
):
    monkeypatch.setattr("genomeuploader.genome_upload.TaxonFinder", FakeTaxonFinder)
    uploader = make_offline_uploader(tmp_path, completeness=completeness, contamination=contamination)
    genomes = uploader.extract_genomes_info()
    (genome,) = genomes.values()

    assert genome.completeness == expected_completeness
    assert genome.contamination == expected_contamination
    both = expected_completeness is not None and expected_contamination is not None
    # quality is only computed from both stats
    assert (genome.quality is not None) == both

    genome.ena = make_ena_metadata()
    samples_xml = uploader.write_genome_samples_xml(genomes)
    tags = [attr.findtext("TAG") for attr in et.parse(samples_xml).iter("SAMPLE_ATTRIBUTE")]
    values = [attr.findtext("VALUE") for attr in et.parse(samples_xml).iter("SAMPLE_ATTRIBUTE")]
    assert "nan" not in values and "None" not in values
    assert ("completeness score" in tags) == (expected_completeness is not None)
    assert ("contamination score" in tags) == (expected_contamination is not None)
    assert ("assembly quality" in tags) == both


# completeness/contamination score regex of ENA checklists ERC000047 (MAG) and ERC000050 (bin)
CHECKLIST_PERCENTAGE_RE = re.compile(r"^(\d|[1-9]\d|\d\.\d{1,2}|[1-9]\d\.\d{1,2}|100)$")


@pytest.mark.parametrize(
    "value, expected",
    [
        (90.81314, "90.81"),
        (5.0, "5.0"),
        (0.59, "0.59"),
        (0.0, "0.0"),
        (99.999, "100"),
        (100.0, "100"),
        (0.004, "0.0"),
    ],
)
def test_format_percentage_matches_checklist(value, expected):
    formatted = format_percentage(value)
    assert formatted == expected
    assert CHECKLIST_PERCENTAGE_RE.match(formatted)


@pytest.mark.parametrize(
    "completeness, contamination, bad_column",
    [("-1", "0.59", "completeness"), ("100.5", "0.59", "completeness"), ("90", "-0.1", "contamination"), ("90", "101", "contamination")],
)
def test_validate_metadata_tsv_rejects_scores_out_of_range(tmp_path, completeness, contamination, bad_column):
    uploader = make_offline_uploader(tmp_path, completeness=completeness, contamination=contamination)
    with pytest.raises(ValueError, match=f"^{bad_column} must be between 0 and 100 for the following genomes: ERR6769700_bin.1$"):
        uploader.validate_metadata_tsv()


@pytest.mark.parametrize("completeness, contamination", [("0", "0"), ("100", "100"), ("", "")])
def test_validate_metadata_tsv_accepts_scores_in_range(tmp_path, completeness, contamination):
    make_offline_uploader(tmp_path, completeness=completeness, contamination=contamination).validate_metadata_tsv()


@pytest.mark.parametrize(
    "study, expected",
    [
        ({"study_accession": "ERP1", "study_title": "Title", "study_description": "Description"}, "Description"),
        ({"study_accession": "ERP1", "study_title": "Title", "study_description": ""}, "Title"),
    ],
)
def test_get_project_description_falls_back_to_title(tmp_path, monkeypatch, study, expected):
    class FakeEnaQuery:
        def __init__(self, accession, query_type, private=False):
            pass

        def build_query(self):
            return study

    monkeypatch.setattr("genomeuploader.genome_upload.EnaQuery", FakeEnaQuery)
    assert make_offline_uploader(tmp_path).get_project_description("ERP1") == expected


@pytest.mark.parametrize(
    "registrations",
    [
        [{}],  # nothing registered
        [{"MAG1": "ERS1"}, {}],  # MAG2 still not registered on retry
    ],
)
def test_handle_genome_samples_registration_raises_registration_error(tmp_path, monkeypatch, registrations):
    registrations = iter(registrations)

    class FakeEnaSubmit:
        def __init__(self, *args):
            pass

        def register_genome_samples_in_ena(self):
            return next(registrations)

    monkeypatch.setattr("genomeuploader.genome_upload.EnaSubmit", FakeEnaSubmit)
    uploader = make_offline_uploader(tmp_path)
    genome1, genome2 = make_genome(alias="MAG1"), make_genome(alias="MAG2")
    genome1.ena = genome2.ena = make_ena_metadata()
    with pytest.raises(SampleRegistrationError):
        uploader.handle_genome_samples_registration({"MAG1": genome1, "MAG2": genome2})


@pytest.mark.parametrize(
    "completeness, contamination, rrna_presence, expected",
    [
        (89.996, 1.0, True, HQ),
        (95.0, 5.004, True, HQ),
        (89.994, 1.0, True, MQ),
        (95.0, 5.006, True, MQ),
        (95.0, 1.0, False, MQ),
    ],
)
def test_genome_quality_uses_scores_as_written(completeness, contamination, rrna_presence, expected):
    genome = make_genome(completeness=completeness, contamination=contamination, rrna_presence=rrna_presence)
    assert genome.quality == expected


def test_extract_ena_info_assembly_without_platform_raises(tmp_path, monkeypatch):
    answers = {
        "assembly": {"study_accession": "PRJEB1", "sample_accession": "SAMEA1", "sampling_platform": None},
        "run_assembly": ["ERR1"],
    }

    class FakeEnaQuery:
        def __init__(self, accession, query_type, private=False):
            self.query_type = query_type

        def build_query(self):
            return answers[self.query_type]

    monkeypatch.setattr("genomeuploader.genome_upload.EnaQuery", FakeEnaQuery)
    uploader = make_offline_uploader(tmp_path)
    with pytest.raises(ValueError, match="No sequencing platform found in ENA for assembly ERZ1."):
        uploader.extract_ena_info({"MAG1": make_genome(accessions=["ERZ1"], accession_type="assembly")})
