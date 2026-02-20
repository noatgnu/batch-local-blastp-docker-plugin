"""Main workflow for batch local BLASTP analysis."""

import hashlib
import subprocess
from pathlib import Path

import pandas as pd

from database_manager import BlastDatabaseManager
from result_aggregator import BlastResultAggregator


class BatchBlastpWorkflow:
    """Main workflow for batch BLASTP analysis."""

    def __init__(self, output_dir: Path, cache_dir: Path = None):
        """
        Initialize the workflow.

        Args:
            output_dir: Directory for output files
            cache_dir: Directory for caching (databases, temp files)
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

        self.cache_dir = Path(cache_dir) if cache_dir else self.output_dir / ".blast_cache"
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self.temp_dir = self.cache_dir / "temp"
        self.temp_dir.mkdir(exist_ok=True)

        self.results_dir = self.cache_dir / "results"
        self.results_dir.mkdir(exist_ok=True)

        self.db_manager = BlastDatabaseManager(self.cache_dir)
        self.sequences = []
        self.sequence_map = {}
        self.db_path = None

    def load_sequences(self, file_path: Path, seq_column: str) -> list[str]:
        """
        Load peptide sequences from input file.

        Args:
            file_path: Path to input file (CSV/TSV)
            seq_column: Column name containing sequences

        Returns:
            List of unique sequences
        """
        file_path = Path(file_path)
        print(f"Loading sequences from {file_path}...")

        sep = "\t" if file_path.suffix in [".tsv", ".txt"] else ","
        df = pd.read_csv(file_path, sep=sep)

        if seq_column not in df.columns:
            available = ", ".join(df.columns[:10])
            raise ValueError(
                f"Column '{seq_column}' not found. Available columns: {available}"
            )

        sequences = df[seq_column].dropna().unique().tolist()
        print(f"Found {len(sequences)} unique sequences")

        self.sequences = []
        self.sequence_map = {}

        for seq in sequences:
            cleaned = seq.strip().replace("\n", "").replace(" ", "")
            if cleaned:
                seq_hash = hashlib.md5(cleaned.encode()).hexdigest()
                self.sequences.append(cleaned)
                self.sequence_map[seq_hash] = cleaned

        print(f"Loaded {len(self.sequences)} valid sequences")
        return self.sequences

    def setup_database(
        self,
        fasta_file: Path = None,
        url: str = None,
        db_name: str = "custom_db"
    ) -> Path:
        """
        Set up the BLAST database.

        Args:
            fasta_file: Path to local FASTA file
            url: URL to download FASTA from
            db_name: Name for the database

        Returns:
            Path to the BLAST database
        """
        if not self.db_manager.check_blast_installation():
            raise RuntimeError(
                "BLAST+ not found. Please install NCBI BLAST+ and ensure "
                "'blastp' and 'makeblastdb' are in your PATH."
            )

        self.db_path = self.db_manager.setup_database(
            fasta_file=fasta_file,
            url=url,
            db_name=db_name
        )
        return self.db_path

    def run_blastp_single(
        self,
        sequence: str,
        evalue: float = 0.001,
        max_hits: int = 10,
        num_threads: int = 4
    ) -> Path:
        """
        Run BLASTP for a single sequence.

        Args:
            sequence: Peptide sequence to search
            evalue: E-value threshold
            max_hits: Maximum hits to report
            num_threads: Number of threads

        Returns:
            Path to results file
        """
        if self.db_path is None:
            raise RuntimeError("Database not set up. Call setup_database first.")

        seq_hash = hashlib.md5(sequence.encode()).hexdigest()

        query_file = self.temp_dir / f"query_{seq_hash}.fasta"
        with open(query_file, "w") as f:
            f.write(f">query\n{sequence}\n")

        output_file = self.results_dir / f"blast_result_query_{seq_hash}.txt"

        cmd = [
            "blastp",
            "-query", str(query_file),
            "-db", str(self.db_path),
            "-out", str(output_file),
            "-evalue", str(evalue),
            "-max_target_seqs", str(max_hits),
            "-num_threads", str(num_threads),
            "-outfmt", "6 qseqid sseqid pident length mismatch gapopen "
                       "qstart qend sstart send evalue bitscore stitle qseq sseq"
        ]

        result = subprocess.run(cmd, capture_output=True, text=True, check=False)

        query_file.unlink()

        if result.returncode != 0:
            print(f"Warning: BLASTP failed for sequence {seq_hash[:8]}...: {result.stderr}")
            return None

        return output_file

    def run_batch_blastp(
        self,
        evalue: float = 0.001,
        max_hits: int = 10,
        num_threads: int = 4
    ) -> list[Path]:
        """
        Run BLASTP for all loaded sequences.

        Args:
            evalue: E-value threshold
            max_hits: Maximum hits per query
            num_threads: Number of threads

        Returns:
            List of result file paths
        """
        if not self.sequences:
            raise RuntimeError("No sequences loaded. Call load_sequences first.")

        print(f"\nRunning BLASTP for {len(self.sequences)} sequences...")
        print(f"  E-value: {evalue}")
        print(f"  Max hits: {max_hits}")
        print(f"  Threads: {num_threads}")

        result_files = []
        for i, seq in enumerate(self.sequences):
            if (i + 1) % 10 == 0 or i == 0:
                print(f"  Processing sequence {i + 1}/{len(self.sequences)}...")

            result_file = self.run_blastp_single(
                sequence=seq,
                evalue=evalue,
                max_hits=max_hits,
                num_threads=num_threads
            )
            if result_file:
                result_files.append(result_file)

        print(f"Completed BLASTP for {len(result_files)} sequences")
        return result_files

    def aggregate_results(self, result_files: list[Path], min_identity: float = 0) -> None:
        """
        Aggregate all BLAST results.

        Args:
            result_files: List of BLAST result file paths
            min_identity: Minimum identity filter
        """
        print("\nAggregating results...")

        aggregator = BlastResultAggregator(sequence_map=self.sequence_map)
        df = aggregator.aggregate_all_results(result_files)

        if df.empty:
            print("No hits found!")
            self._create_empty_outputs()
            return

        aggregator.save_results(df, self.output_dir, min_identity=min_identity)

    def _create_empty_outputs(self) -> None:
        """Create empty output files when no results found."""
        empty_df = pd.DataFrame()

        (self.output_dir / "aggregated_results.tsv").write_text("")
        (self.output_dir / "top_hits.tsv").write_text("")
        (self.output_dir / "high_identity_hits.tsv").write_text("")
        (self.output_dir / "gene_summary.tsv").write_text("")

        summary_file = self.output_dir / "summary_report.txt"
        with open(summary_file, "w") as f:
            f.write("BLASTP Results Summary\n")
            f.write("=" * 60 + "\n\n")
            f.write("No hits found.\n")

    def generate_report(self) -> None:
        """Generate final summary report."""
        print("\n" + "=" * 60)
        print("BLASTP Analysis Complete")
        print("=" * 60)
        print(f"\nOutput directory: {self.output_dir}")
        print("\nGenerated files:")
        for f in sorted(self.output_dir.glob("*")):
            if f.is_file():
                size = f.stat().st_size
                if size > 1024 * 1024:
                    size_str = f"{size / (1024 * 1024):.1f} MB"
                elif size > 1024:
                    size_str = f"{size / 1024:.1f} KB"
                else:
                    size_str = f"{size} bytes"
                print(f"  - {f.name} ({size_str})")

    def run(
        self,
        peptide_file: Path,
        sequence_column: str,
        database_fasta: Path = None,
        database_url: str = None,
        database_name: str = "custom_db",
        evalue: float = 0.001,
        max_hits: int = 10,
        min_identity: float = 0,
        num_threads: int = 4
    ) -> None:
        """
        Run the complete BLASTP workflow.

        Args:
            peptide_file: Path to peptide sequences file
            sequence_column: Column containing sequences
            database_fasta: Path to local FASTA file
            database_url: URL to download FASTA
            database_name: Name for the database
            evalue: E-value threshold
            max_hits: Maximum hits per query
            min_identity: Minimum identity filter
            num_threads: Number of threads
        """
        print("=" * 60)
        print("Batch Local BLASTP Analysis")
        print("=" * 60)

        print("\n[Step 1/5] Loading sequences...")
        self.load_sequences(peptide_file, sequence_column)

        print("\n[Step 2/5] Setting up database...")
        self.setup_database(
            fasta_file=database_fasta,
            url=database_url,
            db_name=database_name
        )

        print("\n[Step 3/5] Running BLASTP...")
        result_files = self.run_batch_blastp(
            evalue=evalue,
            max_hits=max_hits,
            num_threads=num_threads
        )

        print("\n[Step 4/5] Aggregating results...")
        self.aggregate_results(result_files, min_identity=min_identity)

        print("\n[Step 5/5] Generating report...")
        self.generate_report()
