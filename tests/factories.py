"""Builders for the genome dataclasses, so tests only spell out the fields they care about."""

from genomeuploader.genome import EnaMetadata, Genome


def make_genome(**overrides) -> Genome:
    values = {
        "alias": "MAG1",
        "genome_name": "MAG1",
        "genome_path": "MAG1.fa.gz",
        "accessions": ["ERR0000001"],
        "accession_type": "run",
        "assembly_software": "megahit_v1.0.0",
        "binning_software": "MGnify-genomes-generation-pipeline_v1.0.0",
        "binning_parameters": "default",
        "stats_generation_software": "CheckM2_v1.0.1",
        "completeness": 90.81,
        "contamination": 0.59,
        "genome_coverage": 10.0,
        "metagenome": "chicken gut metagenome",
        "co_assembly": False,
        "broad_environment": "chicken",
        "local_environment": "gut",
        "environmental_medium": "mucosa",
        "rrna_presence": True,
        "ncbi_lineage": "d__Bacteria",
        "chromosome_level": False,
        "chromosome_records": [],
        "tax_id": "1",
        "scientific_name": "fake",
    }
    values.update(overrides)
    return Genome(**values)


def make_ena_metadata(**overrides) -> EnaMetadata:
    values = {
        "study": "ERP000000",
        "project_description": "description",
        "sample_accessions": ["SAMEA1"],
        "sequencing_methods": ["ILLUMINA"],
        "run_accessions": ["ERR0000001"],
        "collection_date": "2021-01-01",
        "country": "Norway",
        "latitude": "66.07",
        "longitude": "12.58",
    }
    values.update(overrides)
    return EnaMetadata(**values)
