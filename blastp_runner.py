#!/usr/bin/env python3
"""Entry point for batch local BLASTP analysis plugin."""

import sys
from pathlib import Path

import click

from blastp_workflow import BatchBlastpWorkflow


@click.command()
@click.option("--peptide_file", required=True, help="File containing peptide sequences (CSV/TSV)")
@click.option("--sequence_column", default="Stripped.Sequence", help="Column name containing peptide sequences")
@click.option("--database_fasta", default=None, help="Local FASTA file to use as BLAST database")
@click.option("--database_url", default=None, help="URL to download FASTA file (supports .gz)")
@click.option("--database_name", default="custom_db", help="Name for the created BLAST database")
@click.option("--evalue", type=float, default=0.001, help="Maximum E-value for reported hits")
@click.option("--max_hits", type=int, default=10, help="Maximum number of hits per query sequence")
@click.option("--min_identity", type=float, default=0, help="Filter hits below this percent identity")
@click.option("--num_threads", type=int, default=4, help="Number of threads for BLASTP")
@click.option("--output_dir", required=True, help="Output directory for results")
def main(
    peptide_file: str,
    sequence_column: str,
    database_fasta: str,
    database_url: str,
    database_name: str,
    evalue: float,
    max_hits: int,
    min_identity: float,
    num_threads: int,
    output_dir: str
) -> None:
    """Batch Local BLASTP Analysis - Search peptide sequences against protein databases."""
    print("Parsing arguments...")

    if database_fasta is None and database_url is None:
        click.echo("Error: Either --database_fasta or --database_url must be provided", err=True)
        sys.exit(1)

    peptide_path = Path(peptide_file)
    if not peptide_path.exists():
        click.echo(f"Error: Peptide file not found: {peptide_path}", err=True)
        sys.exit(1)

    database_fasta_path = Path(database_fasta) if database_fasta else None
    if database_fasta_path and not database_fasta_path.exists():
        click.echo(f"Error: Database FASTA not found: {database_fasta_path}", err=True)
        sys.exit(1)

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    try:
        workflow = BatchBlastpWorkflow(output_dir=output_path)

        workflow.run(
            peptide_file=peptide_path,
            sequence_column=sequence_column,
            database_fasta=database_fasta_path,
            database_url=database_url,
            database_name=database_name,
            evalue=evalue,
            max_hits=max_hits,
            min_identity=min_identity,
            num_threads=num_threads
        )

        print("\nAnalysis completed successfully!")

    except Exception as e:
        click.echo(f"\nError during analysis: {e}", err=True)
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
