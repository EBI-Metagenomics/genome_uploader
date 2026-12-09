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

from dataclasses import dataclass, field
from typing import Optional

from genomeuploader.chromosome_file import ChromosomeRecord
from genomeuploader.constants import HQ, MQ


@dataclass
class EnaMetadata:
    """
    ENA metadata of a run or assembly, or of a genome merged from all its runs
    or assemblies (see combine_ena_info()).
    One line of the ENA backup file (ENA_backup.json) holds the metadata of one run or assembly.
    """

    study: str
    project_description: str
    # one value per run or assembly, merged lists hold each value once
    sample_accessions: list[str]
    sequencing_methods: list[str]
    # referenced in the manifest's RUN_REF: the run itself, or the runs an assembly was built from;
    # empty if ENA knows no run
    run_accessions: list[str]
    collection_date: str
    country: str
    latitude: str
    longitude: str


@dataclass
class Genome:
    """
    One genome to register and submit: a validated row of --genome_info, its taxonomy,
    and, once fetched, its ENA metadata.
    """

    # unique name used as sample alias and assembly name; genome_name plus a suffix in test mode
    alias: str
    genome_name: str
    genome_path: str
    # run or assembly accessions the genome was generated from
    accessions: list[str]
    accession_type: str
    assembly_software: str
    binning_software: str
    binning_parameters: str
    stats_generation_software: str
    # as given in --genome_info (rounded when written to the sample XML);
    # None only for bins with an empty cell: the bin checklist doesn't require them
    completeness: Optional[float]
    contamination: Optional[float]
    genome_coverage: float
    metagenome: str
    co_assembly: bool
    broad_environment: str
    local_environment: str
    environmental_medium: str
    rrna_presence: bool
    ncbi_lineage: str
    chromosome_level: bool
    chromosome_records: list[ChromosomeRecord]
    tax_id: str
    scientific_name: str
    # set by GenomeUpload.extract_ena_info()
    ena: Optional[EnaMetadata] = field(default=None)

    @property
    def quality(self) -> Optional[str]:
        """
        MIMAG quality description: HQ or MQ, or None if completeness or contamination
        is missing (bins only).
        """
        if self.completeness is None or self.contamination is None:
            return None
        # rounded as written to the sample XML (format_percentage), so quality matches the shown scores
        completeness, contamination = round(self.completeness, 2), round(self.contamination, 2)
        if completeness >= 90 and contamination <= 5 and self.rrna_presence:
            return HQ
        return MQ
