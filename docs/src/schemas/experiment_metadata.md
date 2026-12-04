(readmeexp)=
# Experiment metadata

**Global metadata table**

|             key           | description |
|---------------------------|-----------------------------------------|
| ARTICLE_DOI | DOI of the original publication of the experimental data. Becomes the citation when no DATA_DOI is given, and the parent work either way |
| DATA_DOI | DOI of the dataset deposition with raw NMR data. When present, this is the DOI that becomes the citation |
| DATA_REF | Reference to a deposited dataset that has no DOI. Free text, not resolved and not a substitute for a DOI |
| DOI | **Deprecated** — the original single DOI field. Use ARTICLE_DOI or DATA_DOI instead; see [below](deprecateddoi) |
| DATE | Date when the data was recorded or published |
| TEMPERATURE | Temperature (K) of the experiment |
| MEMBRANE_COMPOSITION | Dictionary of molar fractions of membrane phase |
| SOLUTION_COMPOSITION | Dictionary of ion concentration in the water phase (in mass %) |
| ADDITIONAL_MOLECULES| Dictionary of molecules which are not in the databank |
| TOTAL_HYDRATION | Total hydration of the system (water mass %) |
| PH | pH of the system |
| PH_METHOD | Method of pH setting or measurement (buffer / measurement) |
| REAGENT_SOURCES | Description of lipid reagents. Source, purity, etc. |
| SAMPLE_PROTOCOL | Protocol for sample preparation (in free format, references are welcome). |
| bioschema_properties | Generated Bioschemas Dataset block, see [below](bioschemaexp) |

**NMR specific metadata**

|             key           | description                             |
|---------------------------|-----------------------------------------|
| T_RF_HEATING | Correction of the temperature according to RF heating |
| INSTRUMENT | Instrument name (including field) |
| METHOD | Method of OP measurement "abbr1:abbr2" (see detailed explaining below) |
| SIGN_MEASURED | NONE or S-DROSS |
| DETAILS | Description of NMR experiment type |

**X-ray specific metadata**

|             key           | description                             |
|---------------------------|-----------------------------------------|
| SOURCE | Source name |
| LAMBDA | Source wavelength or range |
| QRANGE | Scattering detection range (Q-range) |
| DETECTOR | Detector type |
| DISTANCE | Distance to detector (m) |
| DATATYPE | Data type (batch or SEC) |
| EXPOSURE | Exposure time per frame (s) |
| FRAMES | Number of frames |
| SAMPLE_TYPE | 'MLV', 'SUV', 'GUV', 'OS' (oriented sample), 'BIC' |

## General fields

### The two DOI fields

**Validation requires at least one of `ARTICLE_DOI` and `DATA_DOI`.** An entry with neither is
rejected by [the schema](https://github.com/NMRLipids/FAIRMD_lipids/blob/main/src/fairmd/lipids/schema_validation/schema/experiment_schema.json);
`DATA_REF` does not satisfy the requirement, because it is free text rather than a resolvable
identifier.

Both are given as bare DOIs — `10.1016/j.bbamem.2011.07.022`, not `doi:10.1016/...` and not
`https://doi.org/10.1016/...`.

Which of the two is given decides what the generated `bioschema_properties` block says, and the
rule is **data first**: cite the data, not the paper describing it.

| given | `citation` and `sameAs` | `isPartOf` |
|-------|-------------------------|------------|
| `ARTICLE_DOI` only | the article | the article, with its journal nested inside |
| `DATA_DOI` only | the deposition | the deposition |
| both | the **deposition** | the article, with its journal nested inside |

The last row is the one worth reading twice: with both fields given, the record **cites** the
deposition and is **part of** the article. Those are different relations, not a contradiction —
the values were digitised from a paper, so the paper is the parent work, while the raw data is
what a reuser should cite. Nothing is dropped; the block states both. A block generated before
this rule existed, which cited the article, has the article removed from `citation` on the next
run of the enrichment tooling, since `isPartOf` already records it.

The article DOI is also the one *looked up* in the registries when both are given: CrossRef
carries the authors, the journal and the publication date that a raw-data deposition record
usually lacks, and those become `creator`, `datePublished` and `publisher`.

A handful of entries under `experiments/*/unpublished/` predate this requirement and have no
DOI to give: they carry a `DOI: unpublished/<slug>` placeholder, which is not a DOI and is not
resolved. The enrichment tooling still describes them — their `description` ends *"Unpublished
data contributed to the NMRlipids Databank"* and they get no `citation`, `sameAs` or `isPartOf` —
but they do not validate against the schema, and new entries must give a DOI.

(deprecateddoi)=
**The deprecated `DOI` field.** `DOI` was the original single DOI field, and it is **deprecated
in favour of `ARTICLE_DOI` and `DATA_DOI`**. It says only that the entry has a DOI, not whether
that DOI is the paper or the data — which is exactly the distinction the two fields above are
there to make. The schema does not declare `DOI` and sets `additionalProperties: false`, so an
entry still carrying it does not validate. Rename it:

| what the `DOI` value names | rename it to |
|----------------------------|--------------|
| the publication the values were digitised from | `ARTICLE_DOI` |
| a deposition of the raw data (Zenodo, nmrXiv, DataverseNO, …) | `DATA_DOI` |

Until an entry is renamed the enrichment tooling goes on reading `DOI` as `ARTICLE_DOI`, so the
entry keeps its citation in the meantime; both an enrichment run and `--check` name the key when
they read it, so the entries still to be migrated are listed rather than searched for. Do not use
it in a new entry.

This deprecation is experiment-only. A simulation `README.yaml` uses `DOI` for the Zenodo
deposition holding its trajectory, and that remains the correct key there — see
[Simulation metadata](readmesimu).

1. **ARTICLE_DOI**  
DOI of the original publication where the experimental data originates.

2. **DATA_DOI**  
DOI of the dataset deposition with raw NMR data (e.g., nmrXiv).

3. **DATA_REF**  
Reference to the deposited dataset for data that has **no DOI at all** — a persistent identifier
where one exists, otherwise a URL. It is a plain string that the enrichment tooling does not
resolve, so it neither becomes a citation nor satisfies the DOI requirement above: an entry whose
raw data has no DOI still needs an `ARTICLE_DOI`.

4. **DATE**
Date in the standard format YYYY-MM-DD (e.g., 2023-08-24). A lot of date values have been automatically synchronized from the paper dates. If the data wasn't published, the date of recording should be used.

5. **TEMPERATURE**  
Temperature (K) of the experiment, so strictly positive. For NMR experiment, if `NMR:T_RF_HEATING` is 'unknown' (or not given), the temperature reported by the probe is the value to give here. Otherwise, please insert RF-corrected temperature.

6. **MEMBRANE_COMPOSITION**  
Dictionary of molar fractions of bilayer components, each within (0, 1]. For example:
```
MEMBRANE_COMPOSITION:
  POPC: 0.93
  CHOL: 0.07
```
All the molecules should be registered in the [molecular inventory](molecule_record) in the ``membrane`` subfolder.

7. **SOLUTION_COMPOSITION**  
Dictionary of solution composition of the system (mass %, **not mM!**), main solvent is not listed:
```
SOLUTION_COMPOSITION:
  SOD: 0.5
  CLA: 0.24
  GLUCOSE: 0.1
```
All the molecules should be registered in the [molecular inventory](molecule_record) in the
``solution`` subfolder. Do not provide whole salts! Only separated ions. Remember that the
counterions of charged lipids are also part of the solution.

8. **ADDITIONAL_MOLECULES**
Dictionary of additional molecules in the format:
```
ADDITIONAL_MOLECULES:
    TFA: trifluoroacetic acid, 0.1%
    DMSO: dimethylsulfoxide, 0.1%
    DSS: sodium trimethylsilylpropanesulfonate, 0.01%
    EDTA: ethylenediaminetetraacetic acid, 0.1 mM
```
we can use INCHI-key, CAS number or just IUPAC name. If molecule is important for
the composition, it should get the metadata inside the databank and be mentioned under
`SOLUTION_COMPOSITION` instead.

9. **TOTAL_HYDRATION**  
Mass \% of water in the sample, so within (0, 100]. For NMR experiment, it is better if measured by <sup>1</sup>H MAS NMR.

10. **PH**  
pH of the system (number or UNKNOWN)

11. **PH_METHOD**  
How the pH value is got: measured by pH electrode or indicator paper, measured by NMR, set by buffer.

(reagentsources)=
12. **REAGENT_SOURCES**  
Which reagents are used for lipids -- should be specified for every lipid.

13. **SAMPLE_PROTOCOL**
Protocol of liposome (or OS) preparation. A description of the preparation steps and
conditions used to obtain the sample, such as lipid composition, hydration method, extrusion,
alignment procedures, and any buffers used.
For NMR sample, it is important to mention how the targeted hydration level is reached:
lyophilised powder is hydrated, liposome suspension is dehydrated, or liposome suspension
is ultracentrifugated to get lipid-rich phase.

(bioschemaexp)=
## The `bioschema_properties` block

Enriched entries carry an extra top-level `bioschema_properties:` block, a machine-readable
description of the entry following the
[Bioschemas Dataset profile 1.0-RELEASE](https://bioschemas.org/profiles/Dataset/1.0-RELEASE),
from which schema.org JSON-LD is published. It is **written by the metadata enrichment tooling**
from the deposition record (CrossRef or DataCite) — contributors do not fill it in, and it is
optional as far as the schema is concerned.

Only properties of that Bioschemas profile are accepted (`name`, `description`, `identifier`,
`keywords`, `license`, `url`, `citation`, `creator`, `datePublished`, `distribution`,
`isBasedOn`, `measurementTechnique`, `publisher`, `variableMeasured`, `isPartOf`, `sameAs`, …),
plus `dct:`-prefixed DCMI terms. Anything else is rejected, so a typo in a property name is
caught rather than silently published. Two extras are tolerated for now and will be remapped:
`accessRights` (properly DCMI `dct:accessRights`) and `articleLicense` (belongs on
`isPartOf.license`).

The block also carries `_source`, local bookkeeping recording which API the record came from
and when it was retrieved. It is not a schema.org term and is stripped before serialising
JSON-LD.

Dates (`datePublished`) are `YYYY`, `YYYY-MM` or `YYYY-MM-DD` and **must stay quoted** in the
YAML — an unquoted `YYYY-MM-DD` is parsed as a date object and then fails validation as a
non-string.

`name` and `description` are **composed from the entry's own fields** — composition,
temperature, hydration, ions, technique — and never taken from the registry. A fetched title
names the paper, not the one measurement this entry holds, so it describes the wrong thing and
does not tell sibling entries apart. The fetched title is kept where it is true, as
`isPartOf.name`. Every composed title ends in a bracketed tag (first author and year) that keeps
near-identical entries apart.

The block a README stores leaves out everything its kind shares: the databank's licence, the EDAM
keywords and technique term, and the measured variable are
[inherited](bioschemainherit) from the template in `experiments/OrderParameters/` or
`experiments/FormFactors/`. Its own `measurementTechnique` adds the CHMO term for the method. The
example is such a stored block:

```yaml
bioschema_properties:
  name: X-ray scattering form factor of a POPC bilayer at 303 K, 99% water (SAXS, ULV) [Kucerka
    2011]
  description: Experimental X-ray scattering form factor for a lipid bilayer of POPC
    (1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine) at 303 K, hydrated to 99% water. Measured
    by small-angle X-ray scattering on ULV samples at Cornell High Energy Synchrotron Source.
    Values digitised into the NMRlipids Databank from https://doi.org/10.1016/j.bbamem.2011.07.022.
  sameAs: https://doi.org/10.1016/j.bbamem.2011.07.022
  datePublished: '2011-11'
  articleLicense:
    url: http://www.elsevier.com/open-access/userlicense/1.0/
    spdx: null
  publisher: Elsevier BV
  creator:
  - name: Norbert Kucerka
  citation:
  - 10.1016/j.bbamem.2011.07.022
  keywords:
  - POPC
  measurementTechnique:
  - '@type': DefinedTerm
    name: small-angle X-ray scattering
    termCode: CHMO_0000204
    inDefinedTermSet: http://purl.obolibrary.org/obo/chmo.owl
    url: http://purl.obolibrary.org/obo/CHMO_0000204
  - X-ray scattering (SUV)
  distribution:
  - '@type': DataDownload
    name: POPC_ULV_20Cin0D_FormFactor.json
    encodingFormat: application/json
  isPartOf:
    '@type': ScholarlyArticle
    '@id': https://doi.org/10.1016/j.bbamem.2011.07.022
    identifier: 10.1016/j.bbamem.2011.07.022
    url: https://doi.org/10.1016/j.bbamem.2011.07.022
    name: Fluid phase lipid areas and bilayer thicknesses of commonly used phosphatidylcholines
    isPartOf:
      '@type': Periodical
      name: Biochimica et Biophysica Acta (BBA) - Biomembranes
  _source:
    api: crossref
    doi: 10.1016/j.bbamem.2011.07.022
    retrieved: '2026-09-08'
```

## NMR-specific fields

All the following fields are subfields of `NMR:` block. **INSTRUMENT**, **METHOD**,
**SIGN_MEASURED** and **T_RF_HEATING** are all required whenever the block is given;
**DETAILS** is required on top of those when **METHOD** uses `see_comments`.

1. **INSTRUMENT**  
Name of the instrument and field strength.

2. **METHOD**  
A field identifying the NMR method used (string formed as METHOD:SUBMETHOD, e.g., "2H:QE").
    - Variants for METHOD: *"2H", "CDLF", "PDLF"*  
      Two main methods are <sup>2</sup>H-NMR and <sup>1</sup>H-<sup>13</sup>C SLF (separate local field)
      NMR experiments which can be either CDLF (Carbon-detected local field) or PDLF (Proton-DLF).  
    - Sub-Method for "2H": *"SP" | "QE" | "see_comments"*  
      For <sup>2</sup>H NMR, the submethod used is either "single pulse" or "quadrupolar echo".
    - Sub-Method for "CDLF": *"REDOR" | "DIPSHIFT" | "recDIPSHIFT" | "see_comments"*  
      For CDLF method, the variants could be Rotational-Echo Double-Resonance (REDOR),
      Dipolar-Coupling chemical shift correlation (DIPSHIFT), or recoupled DIPSHIFT (recDIPSHIFT).
    - Sub-Method for "PDLF": *"DROSS" | "R18_1^7" (or other numbers characterizing R-type sequence) | "see_comments"*  
      For PDLF method, subvariants could use dipolar recoupling on-axis with scaling and shape preservation (DROSS),
      or R-type recoupling (recoupling using symmetry-based pulse sequences)

3. **SIGN_MEASURED**  
Method name  (e.g. S-DROSS) if order parameter sign was measured, NONE otherwise.

4. **T_RF_HEATING**  
How RF heating is dealt (UNKNOWN / measured / guessed)

5. **DETAILS**  
Links to the pulse sequence, corresponding paper and precise parameters if important.
Obligatory explanation if **NMR:METHOD** uses "see_comments" for SUBMETHOD.

## Scattering-specific fields

All the following fields are subfields of `XRAY:` block. **SOURCE**, **LAMBDA** and
**SAMPLE_TYPE** are required whenever the block is given.

1. **SOURCE**
X-ray source description. Name of the core facilities or instrument name if laboratory source was used. Name of beamline and source if synchrotron data (e.g. EMBL P12, PETRA III).

2. **LAMBDA**
Source wavelength or range. Wavelength (and/or range) of the X-ray beam used, with units (e.g., Ångstroms).

3. **QRANGE**
Scattering detection range (Q-range). The accessible scattering vector range, typically given in 1/Å.

4. **DETECTOR**
Detector type (e.g., CCD camera, PILATUS, or other detector model).

5. **DISTANCE**
Distance to detector (m). The separation between the sample and the detector, in meters.

6. **DATATYPE**
Measurement data type. Batch mode or size-exclusion chromatography (SEC) mode.

7. **EXPOSURE**
Exposure time per frame. The total data acquisition time per measurement frame, usually given in seconds.

8. **FRAMES**
Number of frames collected for dataset.

9. **SAMPLE_TYPE**
'MLV', 'SUV', 'GUV', 'OS' (oriented sample), 'BIC'. The type of sample used, with definitions: MLV (multilamellar vesicles), SUV (small unilamellar vesicles), GUV (giant unilamellar vesicles), OS (oriented sample), BIC (bicelles).
