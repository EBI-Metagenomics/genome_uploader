#!/usr/bin/env python
# -*- coding: utf-8 -*-

# Copyright 2017-2025 EMBL - European Bioinformatics Institute
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import importlib.metadata
import json
import logging
import xml.dom.minidom as minidom
import xml.etree.ElementTree as et
from datetime import datetime as dt
from pathlib import Path
from typing import Optional
from xml.dom.minidom import Element

import click
import pandas as pd

from genomeuploader.constants import (
    BIN_CHECKLIST,
    BIN_CHECKLIST_TYPE,
    BIN_MANDATORY_FIELDS,
    COLLECTION_DATE_REGEX,
    DATE_FORMATS,
    GEOGRAPHY_DIGIT_COORDS,
    HQ,
    MAG_CHECKLIST,
    MAG_CHECKLIST_TYPE,
    MAG_MANDATORY_FIELDS,
    METAGENOMES,
    MQ,
    MISSING_LOCATION_DATA,
    MISSING_COLLECTION_DATE,
    GENOME_NAME_FIELD,
    CHROMOSOME_LEVEL_FIELD,
    CO_ASSEMBLY_FIELD,
    RRNA_PRESENCE_FIELD,
    TRUE_VALUES,
    FALSE_VALUES,
    ASSEMBLY_ACCESSION_RE,
    RUN_ACCESSION_RE,
)
from genomeuploader import chromosome_file
from genomeuploader.ena import EnaQuery, get_checklist_countries
from genomeuploader.ena_submit import EnaSubmit
from genomeuploader.taxon_finder import TaxonFinder

logging.basicConfig(level=logging.DEBUG)
logger = logging.getLogger(__name__)


def round_stats(stats: float) -> float:
    """
    Rounds a float value to two decimal places for genome statistics to respect ENA's checklists.
    Args:
        stats (float): The input statistic value to round.
    Returns:
        float: Rounded statistic.
    """
    new_stat = round(float(stats), 2)
    if new_stat == 100.0:
        new_stat = 100
    if new_stat == 0:
        new_stat = 0.0

    return new_stat


def parse_bool_column(metadata: pd.DataFrame, column: str) -> pd.Series:
    """
    Converts a True/False column of the genome metadata table to booleans.

    Values are matched case insensitively, ignoring surrounding whitespace, against
    TRUE_VALUES (e.g. "True", "yes", "Y") and FALSE_VALUES (e.g. "False", "no", "N");
    empty cells become False.
    Args:
        metadata (pd.DataFrame): Genome metadata table; must have a genome_name column,
            used in the error message.
        column (str): Name of the column to convert.
    Returns:
        pd.Series: Boolean series aligned with metadata.
    Raises:
        ValueError: If any value is neither in TRUE_VALUES nor in FALSE_VALUES.
    """
    values = metadata[column].map(lambda v: "" if pd.isna(v) else str(v).strip().lower())
    invalid = values.map(lambda v: bool(v) and v not in TRUE_VALUES + FALSE_VALUES)
    if invalid.any():
        raise ValueError(
            f"{column} must be one of {TRUE_VALUES + FALSE_VALUES} (case insensitive) for the following "
            f"genomes: {', '.join(metadata.loc[invalid, 'genome_name'].astype(str))}"
        )
    return values.isin(TRUE_VALUES)


def compute_mag_quality(completeness: float, contamination: float, rna_presence: bool) -> tuple[str, float, float]:
    """
    Computes the quality of a genome based on MIMAGs criteria.
    Args:
        completeness (float): Genome completeness percentage.
        contamination (float): Genome contamination percentage.
        rna_presence (bool): Whether rRNA genes are present (5S, 16S, 23S).
    Returns:
        tuple[str, float, float]: (quality string, completeness, contamination)
    """
    rna_presence = str(rna_presence).strip().lower() in TRUE_VALUES
    quality = MQ
    if float(completeness) >= 90 and float(contamination) <= 5 and rna_presence:
        quality = HQ

    return quality, completeness, contamination


def normalise_country(value: str, allowed: frozenset) -> str:
    """
    Returns the checklist country for a sample's country value.
    Drops a ':region' suffix (e.g. 'Norway:Bodo' -> 'Norway'). Values
    the checklist doesn't accept become 'missing: third party data'.
    Args:
        value (str): Country value from the source sample.
        allowed (frozenset): Country values the ENA checklist accepts.
    Returns:
        str: A value from allowed.
    """
    # checked before splitting: ENA's missing terms contain ':' as well
    if value in allowed:
        return value
    country = value.split(":")[0].strip()
    if country in allowed:
        return country
    return "missing: third party data"


def unique_join(values: list) -> str:
    """
    Joins values with commas, keeping each value once in first-seen order.
    """
    return ",".join(dict.fromkeys(values))


def multiple_element_set(metadata_list: list) -> bool:
    """
    Checks if a list contains more than one unique element.
    Args:
        metadata_list (list): List of metadata values.
    Returns:
        bool: True if more than one unique element exists, else False.
    """
    return len(set(metadata_list)) > 1


def combine_ena_info(genome_info: dict, ena_dict: dict):
    """
    Combines ENA metadata into genome information dictionary.
    For each genome, this function merges ENA run metadata into
    the genome_info dictionary. It handles both co-assembly and
    single-run genomes, resolving cases where multiple runs have
    differing metadata by joining or marking fields as 'not provided'
    or 'not applicable'. This ensures that co-assembly metadata are
    applied to the newly registered sample only if they match in all
    samples used to generate the co-assembly.
    The function also rounds geographic coordinates and ensures
    all accessions are stored as a comma-separated string.
    Needs optimisation.
    Args:
        genome_info (dict): Dictionary of genome metadata.
        ena_dict (dict): Dictionary of ENA metadata for runs.
    Returns:
        None. Modifies genome_info in place.
    """
    for g in genome_info:
        # TODO: optimise all the part below
        if genome_info[g]["co-assembly"]:
            instrument_list, collection_list, country_list = [], [], []
            study_list, description_list, samples_list = [], [], []
            long_list, latit_list = [], []
            run_ref_list = []
            for run in genome_info[g]["accessions"]:
                instrument_list.append(ena_dict[run]["instrumentModel"])
                collection_list.append(ena_dict[run]["collectionDate"])
                country_list.append(ena_dict[run]["country"])
                study_list.append(ena_dict[run]["study"])
                description_list.append(ena_dict[run]["projectDescription"])
                samples_list.append(ena_dict[run]["sampleAccession"])
                long_list.append(ena_dict[run]["longitude"])
                latit_list.append(ena_dict[run]["latitude"])
                run_ref = ena_dict[run]["run_ref"]
                if run_ref:
                    if isinstance(run_ref, list):
                        run_ref_list.extend(run_ref)
                    else:
                        run_ref_list.append(run_ref)

            genome_info[g]["study"] = study_list[0]
            genome_info[g]["description"] = description_list[0]

            genome_info[g]["sequencingMethod"] = unique_join(instrument_list)

            collection_date = collection_list[0]
            if multiple_element_set(collection_list):
                collection_date = "not provided"
            if collection_date.lower() in ["not available", "na"]:
                collection_date = "missing: third party data"
            genome_info[g]["collectionDate"] = collection_date

            country = country_list[0]
            if multiple_element_set(country_list):
                country = "not applicable"
            genome_info[g]["country"] = country

            latitude = latit_list[0]
            if multiple_element_set(latit_list):
                latitude = "not provided"
            try:
                genome_info[g]["latitude"] = str(round(float(latitude), GEOGRAPHY_DIGIT_COORDS))
            except ValueError:
                genome_info[g]["latitude"] = "not provided"

            longitude = long_list[0]
            if multiple_element_set(long_list):
                longitude = "not provided"
            try:
                genome_info[g]["longitude"] = str(round(float(longitude), GEOGRAPHY_DIGIT_COORDS))
            except ValueError:
                genome_info[g]["longitude"] = "not provided"

            genome_info[g]["sample_accessions"] = unique_join(samples_list)
            if run_ref_list:
                genome_info[g]["run_ref"] = unique_join(run_ref_list)
            else:
                genome_info[g]["run_ref"] = None
        else:
            accession = genome_info[g]["accessions"][0]
            genome_info[g]["sequencingMethod"] = ena_dict[accession]["instrumentModel"]
            if ena_dict[accession]["collectionDate"].lower() in ["not applicable", "not available", "na"]:
                genome_info[g]["collectionDate"] = "not provided"
            else:
                genome_info[g]["collectionDate"] = ena_dict[accession]["collectionDate"]
            genome_info[g]["study"] = ena_dict[accession]["study"]
            genome_info[g]["description"] = ena_dict[accession]["projectDescription"]
            genome_info[g]["sample_accessions"] = ena_dict[accession]["sampleAccession"]
            genome_info[g]["country"] = ena_dict[accession]["country"]
            genome_info[g]["longitude"] = ena_dict[accession]["longitude"]
            genome_info[g]["latitude"] = ena_dict[accession]["latitude"]
            genome_info[g]["run_ref"] = ena_dict[accession]["run_ref"]
        genome_info[g]["accessions"] = ",".join(genome_info[g]["accessions"])


def save_accessions(alias_accession_dict: dict, accessions_file: Path):
    """
    Saves alias-accession mappings to a file.
    Args:
        alias_accession_dict (dict): Mapping of alias to accession.
        accessions_file (Path): Output file path.
    Returns:
        None
    """
    with open(accessions_file, 'w') as f:
        f.write('alias\tsample\n')
        for elem in alias_accession_dict:
            f.write(f"{elem}\t{alias_accession_dict[elem]}\n")


def _apply_retry_suffix(base: Path) -> Path:
    """
    Returns a retry-suffixed Path.
    """
    return base.with_name(f"{base.stem}_retry{base.suffix}")


def create_manifest_dictionary(
    run: str,
    run_ref: Optional[str],
    alias: str,
    assembly_software: str,
    sequencing_method: str,
    mag_path: str,
    gen: str,
    study: str,
    coverage: float,
    is_coassembly: bool,
    chromosome_level: bool,
    chromosome_records: list,
) -> dict:
    """
    Creates a manifest dictionary for a genome.
    Args:
        run (str): Run accession(s).
        run_ref (str): Run accession(s) to be used in RUN_REF.
        alias (str): Genome alias.
        assembly_software (str): Assembler name/version.
        sequencing_method (str): Sequencing method.
        mag_path (str): Path to genome file.
        gen (str): Genome name.
        study (str): Study accession.
        coverage (float): Genome coverage depth.
        is_coassembly (bool): Whether the genome comes from a co-assembly.
        chromosome_level (bool): Whether the genome has one or more chromosome records.
        chromosome_records (list): The genome's chromosome records (one
            chromosome_file.ChromosomeRecord per contig submitted as a chromosome),
            empty when chromosome_level is False.
    Returns:
        dict: Manifest dictionary for the genome.
    """
    manifest_dict = {
        "accessions": run,
        "run_ref": run_ref,
        "alias": alias,
        "assembler": assembly_software,
        "sequencingMethod": sequencing_method,
        "genome_path": mag_path,
        "genome_name": gen,
        "study": study,
        "coverageDepth": coverage,
        "co-assembly": is_coassembly,
        "chromosome_level": chromosome_level,
        "chromosome_records": chromosome_records,
    }

    return manifest_dict


def compute_manifests(genomes: dict) -> dict:
    """
    Computes manifest dictionaries for all genomes.
    Args:
        genomes (dict): Dictionary of genome metadata.
    Returns:
        dict: Dictionary of manifest information for each genome.
    """
    manifest_info = {}
    for g in genomes:
        manifest_info[g] = create_manifest_dictionary(
            genomes[g]["accessions"],
            genomes[g]["run_ref"],
            genomes[g]["alias"],
            genomes[g]["assembly_software"],
            genomes[g]["sequencingMethod"],
            genomes[g]["genome_path"],
            g,
            genomes[g]["study"],
            genomes[g]["genome_coverage"],
            genomes[g]["co-assembly"],
            genomes[g]["chromosome_level"],
            genomes[g]["chromosome_records"],
        )
        manifest_info[g]["accessionType"] = genomes[g]["accessionType"]

    return manifest_info


def create_sample_attribute(sample_attributes: Element, data_list: list, mag_data: bool = None):
    """
    Creates and appends a SAMPLE_ATTRIBUTE XML element.
    Args:
        sample_attributes (Element): Parent XML element for sample attributes.
        data_list (list): List containing tag, value, and optionally units.
        mag_data (bool, optional): If provided, value is extracted from mag_data dict.
    Returns:
        None
    """
    tag = data_list[0]
    value = data_list[1]
    if mag_data:
        value = str(mag_data[value])
    units = None
    if len(data_list) == 3:
        units = data_list[2]

    new_sample_attr = et.SubElement(sample_attributes, "SAMPLE_ATTRIBUTE")
    et.SubElement(new_sample_attr, "TAG").text = tag
    et.SubElement(new_sample_attr, "VALUE").text = value

    if units:
        et.SubElement(new_sample_attr, "UNITS").text = units


class GenomeUpload:
    def __init__(self, args):
        """
        Initialises the GenomeUpload class with user arguments.
        Args:
            args (dict): Dictionary of user arguments and options.
        Raises:
            ValueError: If args["chromosome_info"] is given but the file is invalid
                (see chromosome_file.load_chromosome_metadata()).
        """
        self.genome_type = "bins" if args["bins"] else "MAGs"
        self.live = args["live"]
        self.private = args["private"]

        self.tpa = args["tpa"]
        self.centre_name = args["centre_name"]
        if not self.centre_name:
            logger.warning(
                "--centre_name is not set: ENA will use the centre name registered for your Webin account. "
                "If you are submitting through a broker account, --centre_name is required."
            )
        self.force = args["force"]
        # JSON manifests are written by default; --text-manifest writes tab-separated .manifest files instead
        self.text_manifest = args.get("text_manifest", False)

        self.work_dir = Path(args["out"])
        (
            self.upload_dir,
            self.backup_file,
            self.samples_xml,
            self.submission_receipt,
            self.manifest_dir,
            self.accessions_file,
        ) = self.generate_files_and_folders()
        self.upload_study = args["upload_study"]
        self.genome_metadata = Path(args["genome_info"])
        self.test_suffix = args["test_suffix"]

        # optional TSV listing genomes to submit as chromosomes; loaded and fully
        # validated up front so a broken --chromosome_info file fails immediately,
        # before any other processing (see chromosome_file.load_chromosome_metadata())
        chromosome_info = args.get("chromosome_info")
        self.chromosome_metadata = chromosome_file.load_chromosome_metadata(
            Path(chromosome_info) if chromosome_info else None
        )

    def generate_files_and_folders(self):
        """
        Generates required directories and file paths for upload.
        Returns:
            tuple: Paths for upload_dir, backup_file, samples_xml, submission_receipt, manifest_dir, accessions_file
        """
        upload_name = "MAG_upload"
        if self.genome_type == "bins":
            upload_name = upload_name.replace("MAG", "bin")
        upload_dir = self.work_dir / upload_name
        upload_dir.mkdir(parents=True, exist_ok=True)

        backup_file = upload_dir / "ENA_backup.json"
        samples_xml = upload_dir / "genome_samples.xml"
        submission_receipt = upload_dir / "submission_receipt.xml"
        if not self.live:
            manifest_dir = upload_dir / "manifests_test"
        else:
            manifest_dir = upload_dir / "manifests"
        manifest_dir.mkdir(parents=True, exist_ok=True)

        accessions_filename = "registered_MAGs.tsv"
        if self.genome_type == "bins":
            accessions_filename = accessions_filename.replace("MAG", "bin")
        if not self.live:
            accessions_filename = accessions_filename.replace(".tsv", "_test.tsv")
        accessions_file = upload_dir / accessions_filename

        return upload_dir, backup_file, samples_xml, submission_receipt, manifest_dir, accessions_file

    def validate_metadata_tsv(self) -> dict:
        """
        Validates the input metadata TSV file and returns genome info.
        The input table expects the following parameters:
            genome_name: genome file name
            accessions: run(s) or assembly(ies) the genome was generated from
            assembly_software: assembler_vX.X
            binning_software: binner_vX.X
            binning_parameters: binning parameters
            stats_generation_software: software_vX.X
            completeness: float
            contamination: float
            rRNA_presence: True/False if 5S, 16S, and 23S genes have been detected in the genome
                (optional for bins; an empty cell means False)
            NCBI_lineage: full NCBI lineage, either in tax id or strings
            broad_environment: string
            local_environment: string
            environmental_medium: string
            metagenome: string
            co-assembly: True/False, whether the genome was generated from a co-assembly
            genome_coverage : genome coverage
            genome_path: path to genome to upload
            chromosome_level (optional): True/False, whether to submit the genome as chromosome-level assembly;
                a missing column or an empty cell means False. Genomes set to True
                must have their chromosome records in the separate --chromosome_info TSV (see
                load_chromosome_metadata()); the two are cross-checked in extract_genomes_info().
        True/False columns (co-assembly, rRNA_presence, chromosome_level) accept any value of
        TRUE_VALUES/FALSE_VALUES case insensitively and are converted to bool here
        (see parse_bool_column()).
        Returns:
            dict: Dictionary of validated genome metadata.
        Raises:
            ValueError: If mandatory fields are missing, formats are incorrect, or duplicates exist.
        """
        logger.info("Retrieving info for genomes to submit...")

        # copy, so appending optional columns doesn't modify the MAG_MANDATORY_FIELDS constant
        columns_to_read = list(MAG_MANDATORY_FIELDS)

        header_columns = pd.read_csv(self.genome_metadata, sep="\t", nrows=0).columns
        if CHROMOSOME_LEVEL_FIELD in header_columns:
            columns_to_read.append(CHROMOSOME_LEVEL_FIELD)

        metadata = pd.read_csv(self.genome_metadata, sep="\t", usecols=columns_to_read)

        # chromosome_level is optional: a missing column means False for every genome
        if CHROMOSOME_LEVEL_FIELD not in metadata.columns:
            metadata[CHROMOSOME_LEVEL_FIELD] = False

        # make sure there are no empty cells
        clean_columns = list(metadata.dropna(axis=1))
        if self.genome_type == "MAGs":
            missing_values = [item for item in MAG_MANDATORY_FIELDS if item not in clean_columns]
        else:
            missing_values = [item for item in BIN_MANDATORY_FIELDS if item not in clean_columns]

        if missing_values:
            raise ValueError(f"The following mandatory fields have missing values in the input file: {', '.join(missing_values)}")

        # True/False columns, converted after the empty-cell check so missing mandatory values
        # are reported as such; an empty cell left at this point (rRNA_presence for bins,
        # chromosome_level) means False
        for column in (CO_ASSEMBLY_FIELD, RRNA_PRESENCE_FIELD, CHROMOSOME_LEVEL_FIELD):
            metadata[column] = parse_bool_column(metadata, column)

        # check amount of genomes to register at the same time
        if len(metadata) >= 5000:
            raise ValueError("Genomes need to be registered in batches of 5000 genomes or smaller.")

        # check whether accessions follow the right format
        # we compare the number of accessions from "accessions" column of the input file (input_accessions) 
        # with the number of the same accessions divided into run and assembly accessions based on the regexes (run_accession_count and assembly_accession_count)
        accession_comparison = pd.DataFrame(columns=["genome_name", "input_accessions", "run_accession_count", "assembly_accession_count", "mismatching", "co-assembly"])
        accession_comparison["genome_name"] = metadata["genome_name"]

        accession_comparison["input_accessions"] = metadata["accessions"].map(lambda a: len(a.split(",")))

        accession_comparison["run_accession_count"] = metadata["accessions"].map(lambda a: len(RUN_ACCESSION_RE.findall(a)))
        accession_comparison["assembly_accession_count"] = metadata["accessions"].map(lambda a: len(ASSEMBLY_ACCESSION_RE.findall(a)))

        accession_comparison["mismatching"] = accession_comparison.apply(
            lambda row: (row["run_accession_count"] + row["assembly_accession_count"]) != row["input_accessions"],
            axis=1
        )

        mismatching_accessions = accession_comparison[accession_comparison["mismatching"]]["genome_name"]
        if not mismatching_accessions.empty:
            raise ValueError(
                f"Run accessions are not correctly formatted for the following genomes: {', '.join(mismatching_accessions.values)}"
            )

        # check whether completeness and contamination are floats
        try:
            pd.to_numeric(metadata["completeness"])
            pd.to_numeric(metadata["contamination"])
            pd.to_numeric(metadata["genome_coverage"])
        except ValueError:
            raise ValueError("Completeness, contamination and coverage values should be formatted as floats")

        # check whether all co-assemblies have more than one run or one assembly associated and vice versa
        accession_comparison["co-assembly"] = metadata["co-assembly"]
        coassembly_discrepancy = accession_comparison[
            (
                (accession_comparison["run_accession_count"] < 2)
                & (accession_comparison["co-assembly"])
                & (accession_comparison["assembly_accession_count"] == 0)
            )
            | (
                (accession_comparison["run_accession_count"] > 1)
                & (~accession_comparison["co-assembly"])
            )
        ]["genome_name"]
        if not coassembly_discrepancy.empty:
            raise ValueError(
                "The following genomes show discrepancy between number of runs involved and co-assembly status: "
                + ",".join(coassembly_discrepancy.values)
            )

        # are provided metagenomes part of the accepted metagenome list?
        invalid_metagenomes = set(metadata["metagenome"][metadata["metagenome"].map(lambda m: m not in METAGENOMES)])
        if invalid_metagenomes:
            logging.info(f"Invalid metagenomes: {', '.join(invalid_metagenomes)}")
            raise ValueError("Metagenomes associated with each genome need to belong to ENA's approved metagenomes list.")

        # do provided file paths exist?
        missing_paths = metadata["genome_path"].map(lambda p: not Path(p).exists())
        missing_path_set = set(metadata.loc[missing_paths, "genome_path"])
        if missing_path_set:
            logging.info(f"Missing genome paths: {', '.join(missing_path_set)}")
            raise ValueError("Some genome paths do not exist.")

        # create dictionary while checking genome name uniqueness
        uniqueness = metadata["genome_name"].nunique() == metadata["genome_name"].size
        if uniqueness:
            # for test submissions we add a timestamp to allow for more than one submission a day (ENA would block them otherwise)
            if not self.live:
                if self.test_suffix:
                    unique_test_identifier = self.test_suffix
                else:
                    timestamp = str(int(dt.timestamp(dt.now())))
                    unique_test_identifier = timestamp
                unique_names = [row["genome_name"] + "_" + unique_test_identifier for index, row in metadata.iterrows()]
                metadata["unique_genome_name"] = unique_names
                genome_info = metadata.set_index("unique_genome_name").transpose().to_dict()
            else:
                genome_info = metadata.set_index(GENOME_NAME_FIELD, drop=False).transpose().to_dict()
        else:
            raise ValueError("Duplicate names found in genome names")

        return genome_info

    def extract_genomes_info(self) -> dict:
        """
        Extracts and processes genome information from validated metadata.

        A genome has one or more chromosome records when its genome_name appears in
        self.chromosome_metadata (loaded and validated up front from --chromosome_info
        in __init__); each record's contig_name identifies one of that genome's fasta
        sequences. Every contig_name is checked against the genome's actual fasta
        headers before any genome is otherwise processed - a reference to a contig that
        doesn't exist fails the whole run. The chromosome_level column of --genome_info must
        be True exactly for the genomes that have records in --chromosome_info. Genomes
        not listed in --chromosome_info are submitted normally. Every genome_name in
        --chromosome_info must match a genome in --genome_info, or the whole run fails.
        Returns:
            dict: Dictionary of processed genome information.
        Raises:
            ValueError: If any contig_name in --chromosome_info doesn't exist in its
                genome's fasta file, a genome has chromosome_level True but no chromosome
                records (or records but chromosome_level not True), or if any genome_name in
                --chromosome_info doesn't match a genome in --genome_info.
        """
        genome_info = self.validate_metadata_tsv()

        genome_paths = {genome_info[gen][GENOME_NAME_FIELD]: Path(genome_info[gen]["genome_path"]) for gen in genome_info}
        chromosome_file.validate_contig_names(self.chromosome_metadata, genome_paths)

        # chromosome_level in --genome_info must agree with --chromosome_info in both directions
        flagged_without_records = sorted(
            genome_info[gen][GENOME_NAME_FIELD]
            for gen in genome_info
            if genome_info[gen][CHROMOSOME_LEVEL_FIELD] and genome_info[gen][GENOME_NAME_FIELD] not in self.chromosome_metadata
        )
        records_without_flag = sorted(
            genome_info[gen][GENOME_NAME_FIELD]
            for gen in genome_info
            if not genome_info[gen][CHROMOSOME_LEVEL_FIELD] and genome_info[gen][GENOME_NAME_FIELD] in self.chromosome_metadata
        )
        mismatch_errors = []
        if flagged_without_records:
            mismatch_errors.append(
                f"{CHROMOSOME_LEVEL_FIELD} is True in --genome_info but no chromosome records were found in "
                f"--chromosome_info for: {', '.join(flagged_without_records)}"
            )
        if records_without_flag:
            mismatch_errors.append(
                f"chromosome records were found in --chromosome_info but {CHROMOSOME_LEVEL_FIELD} is not True "
                f"in --genome_info for: {', '.join(records_without_flag)}"
            )
        if mismatch_errors:
            raise ValueError("\n".join(mismatch_errors))

        matched_chromosome_genomes = set()
        for gen in list(genome_info):
            genome_info[gen]["accessions"] = genome_info[gen]["accessions"].split(",")
            accession_type = "run"
            if ASSEMBLY_ACCESSION_RE.findall(genome_info[gen]["accessions"][0]):
                accession_type = "assembly"
            genome_info[gen]["accessionType"] = accession_type

            genome_info[gen]["isolationSource"] = genome_info[gen]["metagenome"]

            try:
                (
                    genome_info[gen]["MAG_quality"],
                    genome_info[gen]["completeness"],
                    genome_info[gen]["contamination"],
                ) = compute_mag_quality(
                    round_stats(genome_info[gen]["completeness"]),
                    round_stats(genome_info[gen]["contamination"]),
                    genome_info[gen]["rRNA_presence"],
                )
            except IndexError:
                pass

            genome_info[gen]["alias"] = gen

            # chromosome_level already comes from --genome_info and was cross-checked above
            chromosome_records = self.chromosome_metadata.get(genome_info[gen][GENOME_NAME_FIELD], [])
            genome_info[gen]["chromosome_records"] = chromosome_records
            if chromosome_records:
                matched_chromosome_genomes.add(genome_info[gen][GENOME_NAME_FIELD])
                contig_names = ", ".join(record.contig_name for record in chromosome_records)
                logger.warning(
                    f"Genome '{gen}' will be submitted with {len(chromosome_records)} chromosome record(s) "
                    f"({contig_names}). Make sure it is highly complete before submission."
                )

            submittable_taxonomy = TaxonFinder(genome_info[gen]["NCBI_lineage"])
            genome_info[gen]["taxID"] = submittable_taxonomy.taxid
            genome_info[gen]["scientific_name"] = submittable_taxonomy.scientific_name

        unmatched_chromosome_genomes = sorted(set(self.chromosome_metadata) - matched_chromosome_genomes)
        if unmatched_chromosome_genomes:
            raise ValueError(
                f"{len(unmatched_chromosome_genomes)} genome_name value(s) in --chromosome_info "
                "do not match any genome in --genome_info: "
                f"{', '.join(unmatched_chromosome_genomes)}."
            )

        return genome_info

    def reformat_collection_date(self, date):
        for format in DATE_FORMATS:
            try:
                new_date = dt.strptime(date, format)
                return new_date.strftime("%Y-%m-%d")
            except ValueError:
                continue
        return None

    def get_collection_date(self, collection_date):
        # check if given collection date respects the required ENA format
        if COLLECTION_DATE_REGEX.match(collection_date):
            return collection_date
        elif collection_date.lower() in MISSING_COLLECTION_DATE:
            return collection_date.lower()
        elif collection_date == "" or collection_date.lower() in ["not available", "na"]:
            return "missing: third party data"
        else:
            # try to reformat the date
            new_collection_date = self.reformat_collection_date(collection_date)
            if not new_collection_date:
                raise IOError(f"Collection date {collection_date} could not be parsed.")
            return new_collection_date

    def get_location_metadata(self, sample_info):
        latitude = "missing: third party data"
        longitude = "missing: third party data"
        country = "missing: third party data"

        try:
            latitude = sample_info["latitude"]
            longitude = sample_info["longitude"]
            country = sample_info["country"]
        except KeyError:
            # trying other fields, as a different checklist might have 
            # been used, or metadata might be missing
            try:
                country = sample_info["country"]
                location = sample_info["location"]
                if location:
                    if "N" in location:
                        latitude = location.split("N")[0].strip()
                        longitude = location.split("N")[1].strip()
                    elif "S" in location:
                        latitude = "-" + location.split("S")[0].strip()
                        longitude = location.split("S")[1].strip()

                    if "W" in longitude:
                        longitude = "-" + longitude.split("W")[0].strip()
                    elif longitude.endswith("E"):
                        longitude = longitude.split("E")[0].strip()
            except KeyError as e:
                pass
        except TypeError:
            # if the dictionary is empty, the sample wasn't found in the private/public api
            return None

        if latitude not in MISSING_LOCATION_DATA:
            try:
                latitude = "{:.{}f}".format(round(float(latitude), GEOGRAPHY_DIGIT_COORDS), GEOGRAPHY_DIGIT_COORDS)
            except ValueError:
                raise IOError(f"Latitude could not be parsed. Check metadata for sample {sample_info['sample_accession']}.")

        if longitude not in MISSING_LOCATION_DATA:
            try:
                longitude = "{:.{}f}".format(
                    round(float(longitude), GEOGRAPHY_DIGIT_COORDS), GEOGRAPHY_DIGIT_COORDS
                )
            except ValueError:
                raise IOError(f"Longitude could not be parsed. Check metadata for sample {sample_info['sample_accession']}.")

        checklist = BIN_CHECKLIST if self.genome_type == "bins" else MAG_CHECKLIST
        country = normalise_country(country, get_checklist_countries(checklist))

        metadata_dict = {
            "latitude": latitude,
            "longitude": longitude,
            "country": country
        }
        return metadata_dict

    def get_project_description(self, s):
        ena_query = EnaQuery(s, "study", self.private)
        study_info = ena_query.build_query()
        project_description = study_info["study_description"]
        if not project_description:
            project_description = study_info["study_title"]
        return project_description

    def get_metadata_with_privacy(self, sample_accession, privacy_status):
        ena_query = EnaQuery(sample_accession, "sample", privacy_status)
        sample_info = ena_query.build_query()
        metadata_dict = self.get_location_metadata(sample_info)
        if metadata_dict:
            metadata_dict["collection_date"] = self.get_collection_date(sample_info["collection_date"])
            return metadata_dict
        else:
            return None

    def get_sample_metadata(self, sample_accession):
        metadata_dict = self.get_metadata_with_privacy(sample_accession, self.private)
        # it may happen that the status of registered samples is different
        # than runs/assemblies referenced in the input metadata
        if not metadata_dict:
            metadata_dict = self.get_metadata_with_privacy(sample_accession, not self.private)
        return metadata_dict

    def extract_ena_info(self, genome_info: dict):
        """
        Retrieves ENA metadata for genomes and updates genome_info in place.
        For each genome, this method queries ENA for run, study, and sample
        metadata, handling both run and assembly accessions. It builds a
        backup of ENA metadata, parses and normalises geographic and 
        collection information, and merges all relevant ENA fields into
        the genome_info dictionary. The method ensures that all runs are
        mapped to their studies and samples, and handles empty or restricted
        metadata by labelling them as missing. The final genome_info is
        enriched with ENA metadata for downstream registration and manifest
        generation.
        Args:
            genome_info (dict): Dictionary of genome metadata to update.
        Returns:
            None
        Raises:
            ValueError, IOError: If ENA queries fail or no study is found.
        """
        logger.info("Retrieving project and run info from ENA (this might take a while)...")

        study_descriptions = {}  # that dictionary is needed to not call study API for each run/assembly
        temp_dict = {}

        # Load previously saved entries from backup (JSONL format)
        if self.backup_file.exists() and not self.force:
            try:
                with self.backup_file.open("r") as f:
                    for line in f:
                        line = line.strip()
                        if line:
                            temp_dict.update(json.loads(line))
                logger.info(f"Loaded {len(temp_dict)} entries from backup {self.backup_file}")
            except (json.decoder.JSONDecodeError, IOError) as e:
                logger.warning(f"Could not read backup file {self.backup_file}: {e}")

        backup_mode = "w" if (self.force or not self.backup_file.exists()) else "a"
        with self.backup_file.open(backup_mode) as backup_f:
            for g in genome_info:
                for acc in genome_info[g]["accessions"]:
                    if acc in temp_dict:
                        continue
                    accession_type = genome_info[g]["accessionType"]
                    general_info = EnaQuery(acc, accession_type, self.private).build_query()
                    if not general_info:
                        raise ValueError(f"No {accession_type} metadata found in ENA for {acc}.")
                    if accession_type == "assembly":
                        # format {'study_accession': 'PRJ', 'sample_accession': 'SAMN', 'sampling_platform': '..'}
                        study_accession = general_info["study_accession"]
                        instrument_model = general_info["sampling_platform"]
                        run_ref = EnaQuery(acc, "run_assembly", self.private).build_query()
                    elif accession_type == "run":
                        study_accession = general_info["secondary_study_accession"]
                        instrument_model = general_info["instrument_model"]
                        run_ref = acc
                    else:
                        raise ValueError(f"Unsupported accession type '{accession_type}' for {acc}: expected 'run' or 'assembly'.")

                    if study_accession not in study_descriptions:
                        study_descriptions[study_accession] = self.get_project_description(study_accession)

                    sample_accession = general_info["sample_accession"]
                    metadata_dict = self.get_sample_metadata(sample_accession)

                    temp_dict[acc] = {
                        "instrumentModel": instrument_model,
                        "collectionDate": metadata_dict["collection_date"],
                        "country": metadata_dict["country"],
                        "latitude": metadata_dict["latitude"],
                        "longitude": metadata_dict["longitude"],
                        "projectDescription": study_descriptions[study_accession],
                        "study": study_accession,
                        "sampleAccession": sample_accession,
                        "run_ref": run_ref,
                    }
                    backup_f.write(json.dumps({acc: temp_dict[acc]}) + "\n")
                    backup_f.flush()

        combine_ena_info(genome_info, temp_dict)

    def create_genome_dictionary(self) -> dict:
        """
        Orchestrates parsing of input metadata and retrieval of additional ENA metadata.
        Returns:
            dict: Final genome information dictionary.
        """
        logger.info("Retrieving data for MAG submission...")

        genome_info = self.extract_genomes_info()

        self.extract_ena_info(genome_info)
        logger.info("Genome registration metadata prepared.")

        return genome_info

    def write_genome_samples_xml(self, genomes: dict) -> Path:
        """
        Writes the genome samples XML file for ENA registration.
        Args:
            genomes (dict): Dictionary of genome metadata.
        Returns:
            Path: Path of written XML file.
        """
        map_sample_attributes = [
            # tag - value - unit (optional)
            ["project name", "description"],
            ["sequencing method", "sequencingMethod"],
            ["assembly software", "assembly_software"],
            ["assembly quality", "MAG_quality"],
            ["binning software", "binning_software"],
            ["binning parameters", "binning_parameters"],
            ["completeness software", "stats_generation_software"],
            ["completeness score", "completeness", "%"],
            ["contamination score", "contamination", "%"],
            ["isolation_source", "isolationSource"],
            ["collection date", "collectionDate"],
            ["geographic location (country and/or sea)", "country"],
            ["geographic location (latitude)", "latitude", "DD"],
            ["geographic location (longitude)", "longitude", "DD"],
            ["broad-scale environmental context", "broad_environment"],
            ["local environmental context", "local_environment"],
            ["environmental medium", "environmental_medium"],
            ["sample derived from", "sample_accessions"],
            ["metagenomic source", "metagenome"],
        ]

        checklist, assembly_type = MAG_CHECKLIST, MAG_CHECKLIST_TYPE
        if self.genome_type == "bins":
            checklist, assembly_type = BIN_CHECKLIST, BIN_CHECKLIST_TYPE

        constant_sample_attributes = [
            # tag - value
            ["taxonomic identity marker", "multi-marker approach"],
            ["investigation type", "metagenome-assembled genome"],
            ["ENA-CHECKLIST", checklist],
        ]

        tpa_description = ""
        if self.tpa:
            tpa_description = "Third Party Annotation (TPA) "

        submission = et.Element("SUBMISSION")
        if self.centre_name:
            submission.set("center_name", self.centre_name)
        actions = et.SubElement(submission, "ACTIONS")
        action_sub = et.SubElement(actions, "ACTION")
        et.SubElement(action_sub, "ADD")

        sample_set = et.Element("SAMPLE_SET")

        for g in genomes:
            plural = ""
            if genomes[g]["co-assembly"] and genomes[g]['accessionType'] == "run":
                plural = "s"
            description = f"This sample represents a {tpa_description}{assembly_type} generated from the metagenomic {genomes[g]['accessionType']}{plural} {genomes[g]['accessions']} of study {genomes[g]['study']}."

            sample = et.SubElement(sample_set, "SAMPLE")
            sample.set("alias", genomes[g]["alias"])
            if self.centre_name:
                sample.set("center_name", self.centre_name)

            et.SubElement(sample, "TITLE").text = f"{assembly_type}: {genomes[g]['alias']}"
            sample_name = et.SubElement(sample, "SAMPLE_NAME")
            et.SubElement(sample_name, "TAXON_ID").text = genomes[g]["taxID"]
            et.SubElement(sample_name, "SCIENTIFIC_NAME").text = genomes[g]["scientific_name"]
            et.SubElement(sample_name, "COMMON_NAME")

            et.SubElement(sample, "DESCRIPTION").text = description

            sample_attributes = et.SubElement(sample, "SAMPLE_ATTRIBUTES")

            for mapping in map_sample_attributes:
                create_sample_attribute(sample_attributes, mapping, genomes[g])

            for constant in constant_sample_attributes:
                create_sample_attribute(sample_attributes, constant)

        webin = et.Element("WEBIN")
        submission_set = et.SubElement(webin, "SUBMISSION_SET")
        submission_set.append(submission)
        webin.append(sample_set)

        dom = minidom.parseString(et.tostring(webin, encoding="utf-8"))
        xml_bytes = dom.toprettyxml().encode("utf-8")

        with self.samples_xml.open("wb") as f:
            f.write(xml_bytes)

        return self.samples_xml

    def handle_genome_samples_registration(self, genome_batch: dict) -> dict:
        """
        Submits genome registration XML and handles retries for partially registered genomes.
        Args:
            genome_batch (dict): Genome metadata included in the submitted XML.
        Returns:
            dict: Mapping of alias to ENA sample accession.
        """
        ena_submit = EnaSubmit(self.samples_xml, self.submission_receipt, len(genome_batch), self.live)

        alias_accession_map = ena_submit.register_genome_samples_in_ena()

        if len(alias_accession_map) == len(genome_batch):
            # all genomes were registered
            return alias_accession_map

        if len(alias_accession_map) > 0:
            filtered_genome_batch = {k: v for k, v in genome_batch.items() if k not in alias_accession_map}
            logger.info("Re-writing genome registration XML...")
            # Update self paths for retry
            self.samples_xml = _apply_retry_suffix(self.samples_xml)
            self.submission_receipt = _apply_retry_suffix(self.submission_receipt)
            self.write_genome_samples_xml(filtered_genome_batch)
            logger.info("Registering new genome samples XMLs...")
            ena_submit_new = EnaSubmit(self.samples_xml, self.submission_receipt, len(filtered_genome_batch), self.live)
            new_alias_accession_map = ena_submit_new.register_genome_samples_in_ena()
            if len(new_alias_accession_map) == len(filtered_genome_batch):
                # all genomes from the filtered XML were registered
                alias_accession_map.update(new_alias_accession_map)
                return alias_accession_map

            raise Exception(
                "An error occurred during the registration step. "
                f"Please, check {self.submission_receipt.name} file for details."
            )

        raise Exception(
            "Some genomes could not be submitted to ENA. "
            f"Please, check the errors above and {self.submission_receipt.name} file."
        )

    def generate_genome_manifest(self, genome_info: dict, alias_to_sample: dict):
        """
        Generates manifest file(s) for a genome.
        A webin-cli JSON manifest (<genome_name>.json) is written by default.
        The legacy tab-separated manifest (<genome_name>.manifest) is written when
        text manifests were requested (--text-manifest).
        Args:
            genome_info (dict): Dictionary of genome metadata.
            alias_to_sample (dict): Mapping of genome alias to sample accession.
        Returns:
            None
        """
        tpa_addition, multiple_runs = "", ""
        if self.tpa:
            tpa_addition = "Third Party Annotation (TPA) "
        if genome_info["co-assembly"] and genome_info['accessionType'] == "run":
            multiple_runs = "s"
        assembly_type = "Metagenome-Assembled Genome (MAG)"
        if self.genome_type == "bins":
            assembly_type = "binned metagenome"

        fields = [
            ("STUDY", self.upload_study),
            ("SAMPLE", alias_to_sample[genome_info["alias"]]),
            ("ASSEMBLYNAME", genome_info["alias"]),
            ("ASSEMBLY_TYPE", assembly_type),
            ("COVERAGE", genome_info["coverageDepth"]),
            ("PROGRAM", genome_info["assembler"]),
            ("PLATFORM", genome_info["sequencingMethod"]),
            ("MOLECULETYPE", "genomic DNA"),
            (
                "DESCRIPTION",
                (
                    f"This is a {tpa_addition}bin derived from "
                    f"{genome_info['study']}. This sample represents a {assembly_type} from the metagenomic {genome_info['accessionType']}{multiple_runs} "
                    f"{genome_info['accessions']}."
                ),
            ),
        ]
        if genome_info["run_ref"]:
            fields.append(("RUN_REF", genome_info["run_ref"]))
        if self.tpa:
            fields.append(("TPA", "true"))

        files = [("FASTA", str(Path(genome_info["genome_path"]).resolve()))]
        if genome_info[CHROMOSOME_LEVEL_FIELD]:
            chromosome_list_path = chromosome_file.write_chromosome_list(
                self.manifest_dir,
                genome_info["alias"],
                genome_info["chromosome_records"],
            )
            files.append(("CHROMOSOME_LIST", str(chromosome_list_path.resolve())))

        if self.text_manifest:
            self.write_text_manifest(genome_info, fields, files)
        else:
            self.write_json_manifest(genome_info, fields, files)

    def write_json_manifest(self, genome_info: dict, fields: list, files: list):
        """
        Writes a webin-cli JSON manifest (<genome_name>.json) for a genome.
        Args:
            genome_info (dict): Dictionary of genome metadata.
            fields (list): (FIELD, value) pairs of manifest fields.
            files (list): (FILE_TYPE, path) pairs of files referenced by the manifest.
        Returns:
            None
        """
        manifest_path = self.manifest_dir / f'{genome_info["genome_name"]}.json'
        # all fields should be lowercase
        manifest = {k.lower(): v for k, v in fields}
        # files are keyed by lowercase file type, e.g. "fasta": {"value": "<path>"}
        manifest.update({file_type.lower(): {"value": file_name} for file_type, file_name in files})
        logger.info(f"Writing manifest file (.json) for {genome_info['alias']}.")
        with manifest_path.open("w") as outfile:
            json.dump(manifest, outfile, indent=2)
            outfile.write("\n")

    def write_text_manifest(self, genome_info: dict, fields: list, files: list):
        """
        Writes a tab-separated webin-cli manifest (<genome_name>.manifest) for a genome.
        Args:
            genome_info (dict): Dictionary of genome metadata.
            fields (list): (FIELD, value) pairs of manifest fields.
            files (list): (FILE_TYPE, path) pairs of files referenced by the manifest.
        Returns:
            None
        """
        manifest_path = self.manifest_dir / f'{genome_info["genome_name"]}.manifest'
        logger.info(f"Writing manifest file (.manifest) for {genome_info['alias']}.")
        with manifest_path.open("w") as outfile:
            for k, v in fields + files:
                outfile.write(f"{k}\t{v}\n")

    def genome_upload(self):
        """
        Main workflow for genome upload: validates input metadata, gathers required information from ENA,
        builds genome samples XML, registers genome samples in ENA, and writes manifests for genome assembly submission. 
        Returns:
            None
        Raises:
            Exception: If registration fails for any genome.
        """
        # XML generation
        genome_info = self.create_genome_dictionary()

        logger.info(f"Registering genomes using one XML containing {len(genome_info)} genome(s)...")

        self.write_genome_samples_xml(genome_info)
        alias_accession_map = self.handle_genome_samples_registration(genome_info)

        # Write all accessions at once
        save_accessions(alias_accession_map, self.accessions_file)

        logger.info(f"Submitted sample XML files have been written to {self.upload_dir}")

        logger.info("Generating manifest files...")

        manifest_info = compute_manifests(genome_info)

        for m in manifest_info:
            self.generate_genome_manifest(manifest_info[m], alias_accession_map)


__version__ = importlib.metadata.version("genome_uploader")


@click.command()
@click.version_option(__version__, message="genome_uploader %(version)s")
@click.option("-u", "--upload_study", required=True, help="Study accession for genomes upload")
@click.option("--genome_info", type=click.Path(exists=True), required=True, help="Genomes metadata file")
@click.option(
    "--chromosome_info",
    type=click.Path(exists=True),
    required=False,
    help="Optional TSV listing contigs to submit as chromosomes, one row per contig. Columns: "
    "genome_name (must match a genome_name in --genome_info; a genome can have several rows, "
    "one per contig), contig_name (must match a sequence header in that genome's fasta; unique "
    "per genome_name), chromosome_name, chromosome_type, chromosome_topology, and "
    "chromosome_location (optional). Genomes listed here must have chromosome_level set to True "
    "in --genome_info.",
)
@click.option("-m", "--mags", is_flag=True, help="Select for MAG upload")
@click.option("-b", "--bins", is_flag=True, help="Select for bin upload")
@click.option("--out", type=click.Path(), default=Path.cwd(), help="Output folder. Default: working directory")
@click.option("--force", is_flag=True, help="Forces file reset")
@click.option("--live", is_flag=True, help="Uploads on ENA. Omitting this allows validation only")
@click.option(
    "--test-suffix",
    type=str,
    required=False,
    help="Add suffix (for example, date or time) to generate unique submissions to test server. "
    "Use only for test mode (without --live)! Default: script execution timestamp.",
)
@click.option("--tpa", is_flag=True, help="Select if uploading TPA-generated genomes")
@click.option("--centre_name", type=str, help="Centre name for broker submission", required=False)
@click.option(
    "--private",
    is_flag=True,
    required=False,
    default=False,
    help="If data is private",
)
@click.option(
    "--text-manifest",
    is_flag=True,
    default=False,
    help="Write tab-separated <genome_name>.manifest files instead of JSON manifests (<genome_name>.json)",
)
@click.option("--verbose", is_flag=True, help="Enable debug logging")
def main(
    upload_study, genome_info, chromosome_info, mags, bins, out, force, live, test_suffix, tpa, centre_name, private, text_manifest, verbose
):
    if verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    if mags == bins:
        raise click.UsageError("Must specify only one of --mags or --bins (not both)")

    if test_suffix and live:
        raise click.UsageError("--test-suffix cannot be used with --live")

    if bins and chromosome_info:
        raise click.UsageError("bins can not be submitted as chromosome-level genome assembly")

    args = {
        "upload_study": upload_study,
        "genome_info": genome_info,
        "chromosome_info": chromosome_info,
        "mags": mags,
        "bins": bins,
        "out": out,
        "force": force,
        "live": live,
        "test_suffix": test_suffix,
        "tpa": tpa,
        "centre_name": centre_name,
        "private": private,
        "text_manifest": text_manifest,
        "verbose": verbose,
    }

    ena_upload = GenomeUpload(args)

    if not ena_upload.live:
        logger.warning("Warning: genome submission is not in live mode, files will be validated, but not uploaded.")

    ena_upload.genome_upload()


if __name__ == "__main__":
    main()
    logger.info("Completed")
