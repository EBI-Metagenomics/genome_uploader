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

import re

HQ = "Multiple fragments where gaps span repetitive regions. Presence of the 23S, 16S, and 5S rRNA genes and at least 18 tRNAs"
MQ = "Many fragments with little to no review of assembly other than reporting of standard assembly statistics"

METAGENOMES = [
    "activated carbon metagenome",
    "activated sludge metagenome",
    "aerosol metagenome",
    "air metagenome",
    "algae metagenome",
    "alkali sediment metagenome",
    "amphibian metagenome",
    "anaerobic digester metagenome",
    "anchialine metagenome",
    "annelid metagenome",
    "ant fungus garden metagenome",
    "ant metagenome",
    "aquaculture metagenome",
    "aquatic eukaryotic metagenome",
    "aquatic metagenome",
    "aquatic viral metagenome",
    "aquifer metagenome",
    "ballast water metagenome",
    "bat gut metagenome",
    "bat metagenome",
    "beach sand metagenome",
    "beetle metagenome",
    "bentonite metagenome",
    "bioanode metagenome",
    "biocathode metagenome",
    "biofilm metagenome",
    "biofilter metagenome",
    "biofloc metagenome",
    "biogas fermenter metagenome",
    "bioleaching metagenome",
    "bioreactor metagenome",
    "bioreactor sludge metagenome",
    "bioretention column metagenome",
    "biosolids metagenome",
    "bird metagenome",
    "blood metagenome",
    "bog metagenome",
    "book metagenome",
    "bovine gut metagenome",
    "bovine metagenome",
    "brine metagenome",
    "canine metagenome",
    "cave metagenome",
    "cetacean metagenome",
    "chemical production metagenome",
    "chicken gut metagenome",
    "ciliate metagenome",
    "clay metagenome",
    "clinical metagenome",
    "cloud metagenome",
    "coal metagenome",
    "cold seep metagenome",
    "cold spring metagenome",
    "compost metagenome",
    "concrete metagenome",
    "coral metagenome",
    "coral reef metagenome",
    "cow dung metagenome",
    "crab metagenome",
    "crude oil metagenome",
    "Crustacea gut metagenome",
    "crustacean metagenome",
    "ctenophore metagenome",
    "decomposition metagenome",
    "desalination cell metagenome",
    "dietary supplements metagenome",
    "dinoflagellate metagenome",
    "drinking water metagenome",
    "dust metagenome",
    "ear metagenome",
    "echinoderm metagenome",
    "egg metagenome",
    "electrolysis cell metagenome",
    "endophyte metagenome",
    "epibiont metagenome",
    "estuary metagenome",
    "eukaryotic metagenome",
    "eukaryotic plankton metagenome",
    "eye metagenome",
    "factory metagenome",
    "feces metagenome",
    "feline metagenome",
    "fermentation metagenome",
    "fertilizer metagenome",
    "fish gut metagenome",
    "fishing equipment metagenome",
    "fish metagenome",
    "floral nectar metagenome",
    "flotsam metagenome",
    "flower metagenome",
    "food contamination metagenome",
    "food fermentation metagenome",
    "food metagenome",
    "food production metagenome",
    "fossil metagenome",
    "freshwater metagenome",
    "freshwater sediment metagenome",
    "frog metagenome",
    "fuel tank metagenome",
    "fungus metagenome",
    "gas well metagenome",
    "gill metagenome",
    "glacier lake metagenome",
    "glacier metagenome",
    "gonad metagenome",
    "grain metagenome",
    "granuloma metagenome",
    "groundwater metagenome",
    "gut metagenome",
    "halite metagenome",
    "herbal medicine metagenome",
    "honeybee metagenome",
    "honey metagenome",
    "horse metagenome",
    "hospital metagenome",
    "hot springs metagenome",
    "human bile metagenome",
    "human blood metagenome",
    "human brain metagenome",
    "human eye metagenome",
    "human feces metagenome",
    "human gut metagenome",
    "human hair metagenome",
    "human lung metagenome",
    "human metagenome",
    "human milk metagenome",
    "human nasopharyngeal metagenome",
    "human oral metagenome",
    "human reproductive system metagenome",
    "human saliva metagenome",
    "human semen metagenome",
    "human skeleton metagenome",
    "human skin metagenome",
    "human sputum metagenome",
    "human tracheal metagenome",
    "human urinary tract metagenome",
    "human vaginal metagenome",
    "human viral metagenome",
    "HVAC metagenome",
    "hydrocarbon metagenome",
    "hydrothermal vent metagenome",
    "hydrozoan metagenome",
    "hypersaline lake metagenome",
    "hyphosphere metagenome",
    "hypolithon metagenome",
    "ice metagenome",
    "indoor metagenome",
    "industrial waste metagenome",
    "insect gut metagenome",
    "insect metagenome",
    "insect nest metagenome",
    "internal organ metagenome",
    "interstitial water metagenome",
    "invertebrate gut metagenome",
    "invertebrate metagenome",
    "jellyfish metagenome",
    "karst metagenome",
    "koala metagenome",
    "lagoon metagenome",
    "lake water metagenome",
    "landfill metagenome",
    "leaf litter metagenome",
    "leaf metagenome",
    "lichen crust metagenome",
    "lichen metagenome",
    "liver metagenome",
    "lung metagenome",
    "macroalgae metagenome",
    "mangrove metagenome",
    "manure metagenome",
    "marine metagenome",
    "marine plankton metagenome",
    "marine sediment metagenome",
    "marsh metagenome",
    "marsupial metagenome",
    "medical device metagenome",
    "metagenome",
    "microbial eukaryotic metagenome",
    "microbial fuel cell metagenome",
    "microbial mat metagenome",
    "microeukaryotic metagenome",
    "milk metagenome",
    "mine drainage metagenome",
    "mine metagenome",
    "mine tailings metagenome",
    "mite metagenome",
    "mixed culture metagenome",
    "mollusc metagenome",
    "money metagenome",
    "moonmilk metagenome",
    "mosquito metagenome",
    "moss metagenome",
    "mouse gut metagenome",
    "mouse metagenome",
    "mouse skin metagenome",
    "mud metagenome",
    "museum specimen metagenome",
    "musk metagenome",
    "nematode metagenome",
    "neuston metagenome",
    "nutrient bag metagenome",
    "oasis metagenome",
    "oil field metagenome",
    "oil metagenome",
    "oil production facility metagenome",
    "oil sands metagenome",
    "oral metagenome",
    "oral-nasopharyngeal metagenome",
    "oral viral metagenome",
    "outdoor metagenome",
    "ovine metagenome",
    "oyster metagenome",
    "painting metagenome",
    "paper pulp metagenome",
    "parasite metagenome",
    "parchment metagenome",
    "peat metagenome",
    "periphyton metagenome",
    "permafrost metagenome",
    "photosynthetic picoeukaryotic metagenome",
    "phycosphere metagenome",
    "phyllosphere metagenome",
    "phytotelma metagenome",
    "pig gut metagenome",
    "pig metagenome",
    "pipeline metagenome",
    "pitcher plant inquiline metagenome",
    "placenta metagenome",
    "plant metagenome",
    "plastic metagenome",
    "plastisphere metagenome",
    "pollen metagenome",
    "pond metagenome",
    "poultry litter metagenome",
    "power plant metagenome",
    "primate metagenome",
    "probiotic metagenome",
    "protist metagenome",
    "psyllid metagenome",
    "rat gut metagenome",
    "rat metagenome",
    "reproductive system metagenome",
    "respiratory tract metagenome",
    "retting metagenome",
    "rhizoplane metagenome",
    "rhizosphere metagenome",
    "rice paddy metagenome",
    "riverine metagenome",
    "rock metagenome",
    "rock porewater metagenome",
    "rodent metagenome",
    "root associated fungus metagenome",
    "root metagenome",
    "runoff metagenome",
    "saline spring metagenome",
    "saltern metagenome",
    "salt lake metagenome",
    "salt marsh metagenome",
    "salt mine metagenome",
    "salt pan metagenome",
    "sand metagenome",
    "scorpion gut metagenome",
    "sea anemone metagenome",
    "seagrass metagenome",
    "sea squirt metagenome",
    "sea urchin metagenome",
    "seawater metagenome",
    "sediment metagenome",
    "seed metagenome",
    "semen metagenome",
    "shale gas metagenome",
    "sheep gut metagenome",
    "sheep metagenome",
    "shoot metagenome",
    "shrew metagenome",
    "shrimp gut metagenome",
    "silage metagenome",
    "skin metagenome",
    "slag metagenome",
    "sludge metagenome",
    "snake metagenome",
    "snow metagenome",
    "soda lake metagenome",
    "soda lime metagenome",
    "soil crust metagenome",
    "soil metagenome",
    "solid waste metagenome",
    "spider metagenome",
    "sponge metagenome",
    "starfish metagenome",
    "steel metagenome",
    "stomach metagenome",
    "stromatolite metagenome",
    "subsurface metagenome",
    "surface metagenome",
    "symbiont metagenome",
    "synthetic metagenome",
    "tannin metagenome",
    "tar pit metagenome",
    "termitarium metagenome",
    "termite fungus garden metagenome",
    "termite gut metagenome",
    "termite metagenome",
    "terrestrial metagenome",
    "tick metagenome",
    "tidal flat metagenome",
    "tin mine metagenome",
    "tobacco metagenome",
    "tomb wall metagenome",
    "tree metagenome",
    "upper respiratory tract metagenome",
    "urban metagenome",
    "urinary tract metagenome",
    "urine metagenome",
    "urogenital metagenome",
    "vaginal metagenome",
    "viral metagenome",
    "volcano metagenome",
    "wallaby gut metagenome",
    "wasp metagenome",
    "wastewater metagenome",
    "wetland metagenome",
    "whale fall metagenome",
    "whole organism metagenome",
    "wine metagenome",
    "Winogradsky column metagenome",
    "wood decay metagenome",
    "zebrafish metagenome",
]

# compressed fasta formats ENA accepts for genome files
COMPRESSED_FASTA_SUFFIXES = [".gz", ".bz2"]

GENOME_NAME_FIELD = "genome_name"
GENOME_CONTIG_FIELD = "contig_name"
CHROMOSOME_NAME_FIELD = "chromosome_name"
CHROMOSOME_TYPE_FIELD = "chromosome_type"
CHROMOSOME_TOPOLOGY_FIELD = "chromosome_topology"
CHROMOSOME_LOCATION_FIELD = "chromosome_location"

# chromosome_name (CHROMOSOME_NAME in the chromosome list file) has no fixed vocabulary; it
# appears as the /chromosome, /plasmid or /segment qualifier in the EMBL-Bank flat files.
# ENA rules (https://ena-docs.readthedocs.io/en/latest/submit/fileprep/assembly.html#chromosome-list-file):
# match the pattern below, be shorter than 33 characters, be unique within an assembly and
# not contain any of CHROMOSOME_NAME_FORBIDDEN_SUBSTRINGS (case insensitive).
# The hyphen is escaped so the class means the literal characters _ # - . (ENA's
# "_#-." would otherwise be read as the range '#' to '.').
CHROMOSOME_NAME_REGEX = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_#\-.]*$")
CHROMOSOME_NAME_MAX_LENGTH = 32
CHROMOSOME_NAME_FORBIDDEN_SUBSTRINGS = [
    "chr",
    "chrm",
    "chrom",
    "chromosome",
    "linkage group",
    "linkage-group",
    "linkage_group",
    "plasmid",
]

CHROMOSOME_TOPOLOGIES = [
    "circular",
    "linear"
]
CHROMOSOME_TYPES = {
    "chromosome",
    "plasmid",
    "linkage_group",
    "monopartite",
    "segmented",
    "multipartite"
}
CHROMOSOME_LOCATIONS_LIST = [
    "Macronuclear",
    "Nucleomorph",
    "Mitochondrion",
    "Kinetoplast",
    "Chloroplast",
    "Chromoplast",
    "Plastid",
    "Virion",
    "Phage",
    "Proviral",
    "Prophage",
    "Viroid",
    "Cyanelle",
    "Apicoplast",
    "Leucoplast",
    "Proplastid",
    "Hydrogenosome",
    "Chromatophore",
]

# --genome_info columns (GENOME_NAME_FIELD is defined above, shared with --chromosome-info)
ACCESSIONS_FIELD = "accessions"
ASSEMBLY_SOFTWARE_FIELD = "assembly_software"
BINNING_SOFTWARE_FIELD = "binning_software"
BINNING_PARAMETERS_FIELD = "binning_parameters"
STATS_GENERATION_SOFTWARE_FIELD = "stats_generation_software"
NCBI_LINEAGE_FIELD = "NCBI_lineage"
BROAD_ENVIRONMENT_FIELD = "broad_environment"
LOCAL_ENVIRONMENT_FIELD = "local_environment"
ENVIRONMENTAL_MEDIUM_FIELD = "environmental_medium"
METAGENOME_FIELD = "metagenome"
CO_ASSEMBLY_FIELD = "co-assembly"
GENOME_COVERAGE_FIELD = "genome_coverage"
GENOME_PATH_FIELD = "genome_path"
RRNA_PRESENCE_FIELD = "rRNA_presence"
COMPLETENESS_FIELD = "completeness"
CONTAMINATION_FIELD = "contamination"
# optional --genome_info column: True when the genome has records in --chromosome-info;
# a missing column or an empty cell means False
CHROMOSOME_LEVEL_FIELD = "chromosome_level"

BIN_MANDATORY_FIELDS = [
    GENOME_NAME_FIELD,
    ACCESSIONS_FIELD,
    ASSEMBLY_SOFTWARE_FIELD,
    BINNING_SOFTWARE_FIELD,
    BINNING_PARAMETERS_FIELD,
    STATS_GENERATION_SOFTWARE_FIELD,
    NCBI_LINEAGE_FIELD,
    BROAD_ENVIRONMENT_FIELD,
    LOCAL_ENVIRONMENT_FIELD,
    ENVIRONMENTAL_MEDIUM_FIELD,
    METAGENOME_FIELD,
    CO_ASSEMBLY_FIELD,
    GENOME_COVERAGE_FIELD,
    GENOME_PATH_FIELD,
]

MAG_MANDATORY_FIELDS = BIN_MANDATORY_FIELDS + [RRNA_PRESENCE_FIELD, COMPLETENESS_FIELD, CONTAMINATION_FIELD]

# sample XML attributes the bin checklist only recommends
BIN_SAMPLE_OPTIONAL_ATTRIBUTES = {"assembly quality", "completeness score", "contamination score"}

TRUE_VALUES = ["true", "yes", "y"]
FALSE_VALUES = ["false", "no", "n"]

GEOGRAPHY_DIGIT_COORDS = 8

BIN_CHECKLIST = "ERC000050"
BIN_CHECKLIST_TYPE = "binned_metagenome"
MAG_CHECKLIST = "ERC000047"
MAG_CHECKLIST_TYPE = "Metagenome-assembled genome"

# collection_date regex currently supported by ENA (last reviewed 27.04.2026)
COLLECTION_DATE_REGEX = re.compile(r"(^[12][0-9]{3}(-(0[1-9]|1[0-2])(-(0[1-9]|[12][0-9]|3[01])(T[0-9]{2}:[0-9]{2}(:[0-9]{2})?Z?([+-][0-9]{1,2})?)?)?)?(/[0-9]{4}(-[0-9]{2}(-[0-9]{2}(T[0-9]{2}:[0-9]{2}(:[0-9]{2})?Z?([+-][0-9]{1,2})?)?)?)?)?$)")

RUN_ACCESSION_RE = re.compile(r"\b[ESD]RR\d{6,}\b")
ASSEMBLY_ACCESSION_RE = re.compile(r"\b[ESD]RZ\d{6,}\b")

DATE_FORMATS = [
    "%Y/%m/%d",      # 2009/7/17
    "%d/%m/%Y",      # 17/7/2009
    "%m/%d/%Y",      # 7/17/2009
    "%d/%b/%Y",      # 21/Sep/2015
    "%d/%B/%Y",      # 21/September/2015
    "%d-%m-%Y",      # 17-7-2009
    "%m-%d-%Y",      # 7-17-2009
    "%d-%b-%Y",      # 21-Sep-2015
    "%d-%B-%Y",      # 21-September-2015
]

# INSDC missing-value terms that ENA's checklists accept for collection date, latitude,
# longitude and country (https://ena-docs.readthedocs.io/en/latest/submit/samples/missing-values.html)
ENA_MISSING_VALUES = [
    "not applicable",
    "not collected",
    "not provided",
    "restricted access",
    "missing: control sample",
    "missing: sample group",
    "missing: synthetic construct",
    "missing: lab stock",
    "missing: third party data",
    "missing: data agreement established pre-2023",
    "missing: endangered species",
    "missing: human-identifiable",
    "missing",
]

# missing-value spellings found in samples that ENA doesn't accept (compared in lowercase)
NOT_ACCEPTED_MISSING_VALUES = ["", "not available", "na", "nan"]

# replaces a missing or unusable value: private data belongs to the submitter, who can
# provide the metadata, while public data may belong to someone else
MISSING_VALUE_PRIVATE = "not provided"
MISSING_VALUE_PUBLIC = "missing: third party data"