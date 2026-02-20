# Batch Local BLASTP Analysis (Docker)


## Installation

**[⬇️ Click here to install in Cauldron](http://localhost:50060/install?repo=https%3A%2F%2Fgithub.com%2Fnoatgnu%2Fbatch-local-blastp-docker-plugin)** _(requires Cauldron to be running)_

> **Repository**: `https://github.com/noatgnu/batch-local-blastp-docker-plugin`

**Manual installation:**

1. Open Cauldron
2. Go to **Plugins** → **Install from Repository**
3. Paste: `https://github.com/noatgnu/batch-local-blastp-docker-plugin`
4. Click **Install**

**ID**: `batch-local-blastp-docker`  
**Version**: 1.0.0  
**Category**: proteomics  
**Author**: Toan Phung

## Description

Performs batch BLASTP analysis on peptide sequences against user-provided protein databases. Containerized version with NCBI BLAST+ included. Supports FASTA files or URLs, creates BLAST databases automatically, and aggregates results.

## Runtime

- **Environments**: `docker`

- **Entrypoint**: `blastp_runner.py`

## Inputs

| Name | Label | Type | Required | Default | Visibility |
|------|-------|------|----------|---------|------------|
| `peptide_file` | Peptide Sequences File | file | Yes | - | Always visible |
| `sequence_column` | Sequence Column | text | No | Stripped.Sequence | Always visible |
| `database_fasta` | Database FASTA File | file | No | - | Always visible |
| `database_url` | Database URL | text | No | - | Always visible |
| `database_name` | Database Name | text | No | custom_db | Always visible |
| `evalue` | E-value Threshold | number (min: 0, max: 10, step: 0) | No | 0.001 | Always visible |
| `max_hits` | Max Hits per Query | number (min: 1, max: 100, step: 1) | No | 10 | Always visible |
| `min_identity` | Minimum Identity (%) | number (min: 0, max: 100, step: 1) | No | 0 | Always visible |
| `num_threads` | Number of Threads | number (min: 1, max: 32, step: 1) | No | 4 | Always visible |

### Input Details

#### Peptide Sequences File (`peptide_file`)

File containing peptide sequences to search


#### Sequence Column (`sequence_column`)

Column name containing peptide sequences


#### Database FASTA File (`database_fasta`)

Local FASTA file to use as BLAST database. Supports uncompressed (.fasta, .fa, .faa) or gzip-compressed (.gz) files. Either this or Database URL must be provided.


#### Database URL (`database_url`)

URL to download FASTA file (supports .gz compressed files). Either this or Database FASTA File must be provided.

- **Placeholder**: `https://ftp.uniprot.org/pub/databases/uniprot/...`

#### Database Name (`database_name`)

Name for the created BLAST database


#### E-value Threshold (`evalue`)

Maximum E-value for reported hits


#### Max Hits per Query (`max_hits`)

Maximum number of hits to report per query sequence


#### Minimum Identity (%) (`min_identity`)

Filter out hits below this percent identity


#### Number of Threads (`num_threads`)

Number of threads for BLASTP execution


## Outputs

| Name | File | Type | Format | Description |
|------|------|------|--------|-------------|
| `aggregated_results` | `aggregated_results.tsv` | data | tsv | All BLAST hits with parsed annotations |
| `top_hits` | `top_hits.tsv` | data | tsv | Best hit per query sequence (by bit score) |
| `high_confidence` | `high_identity_hits.tsv` | data | tsv | Hits with 70% or higher identity |
| `summary_report` | `summary_report.txt` | report | txt | Summary statistics and analysis report |
| `gene_summary` | `gene_summary.tsv` | data | tsv | Top genes ranked by hit count |

## Usage

### Via UI

1. Navigate to **proteomics** → **Batch Local BLASTP Analysis (Docker)**
2. Fill in the required inputs
3. Click **Run Analysis**

### Via Plugin System

```typescript
const jobId = await pluginService.executePlugin('batch-local-blastp-docker', {
  // Add parameters here
});
```
