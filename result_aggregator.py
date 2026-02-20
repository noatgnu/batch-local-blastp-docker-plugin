"""Result aggregation for batch local BLASTP analysis."""

import hashlib
from datetime import datetime
from pathlib import Path

import pandas as pd


class BlastResultAggregator:
    """Aggregates and summarizes BLAST results."""

    BLAST_COLUMNS = [
        "query_id",
        "subject_id",
        "percent_identity",
        "alignment_length",
        "mismatches",
        "gap_opens",
        "query_start",
        "query_end",
        "subject_start",
        "subject_end",
        "evalue",
        "bit_score",
        "subject_title",
        "query_aligned_sequence",
        "subject_aligned_sequence"
    ]

    def __init__(self, sequence_map: dict[str, str] = None):
        """
        Initialize the result aggregator.

        Args:
            sequence_map: Mapping from query hash to original sequence
        """
        self.sequence_map = sequence_map or {}

    @staticmethod
    def compute_sequence_hash(sequence: str) -> str:
        """
        Compute MD5 hash for a sequence.

        Args:
            sequence: Peptide sequence

        Returns:
            MD5 hash string
        """
        cleaned = sequence.strip().replace("\n", "").replace(" ", "")
        return hashlib.md5(cleaned.encode()).hexdigest()

    def parse_uniprot_id(self, subject_id: str) -> dict:
        """
        Parse UniProt/SwissProt ID to extract accession and entry name.

        Args:
            subject_id: Subject ID from BLAST (e.g., sp|P12345|PROTNAME_HUMAN)

        Returns:
            Dictionary with accession and entry_name
        """
        if subject_id.startswith("sp|") or subject_id.startswith("tr|"):
            parts = subject_id.split("|")
            if len(parts) >= 3:
                return {
                    "db_type": parts[0],
                    "accession": parts[1],
                    "entry_name": parts[2]
                }
        return {"db_type": None, "accession": subject_id, "entry_name": None}

    def extract_organism(self, title: str) -> str:
        """
        Extract organism from subject title (OS=...).

        Args:
            title: Subject title from BLAST

        Returns:
            Organism name or None
        """
        if "OS=" in title:
            start = title.find("OS=") + 3
            end = title.find("OX=", start) if "OX=" in title else len(title)
            return title[start:end].strip()
        return None

    def extract_gene_name(self, title: str) -> str:
        """
        Extract gene name from subject title (GN=...).

        Args:
            title: Subject title from BLAST

        Returns:
            Gene name or None
        """
        if "GN=" in title:
            start = title.find("GN=") + 3
            end_markers = ["PE=", "SV=", " "]
            end = len(title)
            for marker in end_markers:
                pos = title.find(marker, start)
                if pos > 0 and pos < end:
                    end = pos
            return title[start:end].strip()
        return None

    def extract_protein_name(self, title: str) -> str:
        """
        Extract protein name from subject title.

        Args:
            title: Subject title from BLAST

        Returns:
            Protein name or None
        """
        if "OS=" in title:
            parts = title.split(maxsplit=1)
            if len(parts) > 1:
                desc = parts[1]
                end = desc.find("OS=")
                if end > 0:
                    return desc[:end].strip()
        return None

    def read_blast_result(self, file_path: Path) -> pd.DataFrame:
        """
        Read a single BLAST result file.

        Args:
            file_path: Path to BLAST tabular output file

        Returns:
            DataFrame with parsed results or None if empty
        """
        file_path = Path(file_path)

        if not file_path.exists() or file_path.stat().st_size == 0:
            return None

        df = pd.read_csv(
            file_path,
            sep="\t",
            names=self.BLAST_COLUMNS,
            header=None
        )

        if df.empty:
            return None

        parsed = df["subject_id"].apply(self.parse_uniprot_id)
        df["db_type"] = parsed.apply(lambda x: x["db_type"])
        df["accession"] = parsed.apply(lambda x: x["accession"])
        df["entry_name"] = parsed.apply(lambda x: x["entry_name"])

        df["organism"] = df["subject_title"].apply(self.extract_organism)
        df["gene_name"] = df["subject_title"].apply(self.extract_gene_name)
        df["protein_name"] = df["subject_title"].apply(self.extract_protein_name)

        filename = file_path.stem
        if "_query_" in filename:
            query_hash = filename.split("_query_")[-1]
        else:
            query_hash = filename

        df["query_hash"] = query_hash
        df["source_file"] = file_path.name

        if self.sequence_map:
            df["peptide_sequence"] = df["query_hash"].map(self.sequence_map)
            df["peptide_length"] = df["peptide_sequence"].apply(
                lambda x: len(x) if pd.notna(x) else None
            )

        return df

    def aggregate_all_results(self, result_files: list[Path]) -> pd.DataFrame:
        """
        Aggregate all BLAST results from multiple files.

        Args:
            result_files: List of BLAST result file paths

        Returns:
            Combined DataFrame with all results
        """
        print(f"Aggregating {len(result_files)} result files...")

        all_results = []
        processed = 0
        skipped = 0

        for i, file_path in enumerate(result_files):
            if (i + 1) % 100 == 0:
                print(f"  Processing file {i + 1}/{len(result_files)}...")

            df = self.read_blast_result(file_path)
            if df is not None and not df.empty:
                all_results.append(df)
                processed += 1
            else:
                skipped += 1

        print(f"Processed {processed} files with hits")
        print(f"Skipped {skipped} files (empty or no hits)")

        if not all_results:
            print("No results found!")
            return pd.DataFrame()

        combined_df = pd.concat(all_results, ignore_index=True)
        print(f"Total hits: {len(combined_df)}")

        column_order = [
            "peptide_sequence", "peptide_length", "query_aligned_sequence",
            "subject_aligned_sequence", "accession", "entry_name",
            "protein_name", "gene_name", "organism",
            "percent_identity", "alignment_length", "evalue", "bit_score",
            "query_start", "query_end", "subject_start", "subject_end",
            "mismatches", "gap_opens", "db_type", "query_hash",
            "subject_id", "subject_title", "query_id", "source_file"
        ]
        column_order = [col for col in column_order if col in combined_df.columns]
        combined_df = combined_df[column_order]

        return combined_df

    def create_summary(self, df: pd.DataFrame) -> dict:
        """
        Create summary statistics from aggregated results.

        Args:
            df: Aggregated results DataFrame

        Returns:
            Dictionary with summary statistics
        """
        if df is None or df.empty:
            return {}

        summary = {
            "total_hits": len(df),
            "unique_queries": df["query_hash"].nunique(),
            "unique_proteins": df["accession"].nunique(),
            "unique_genes": df["gene_name"].nunique() if "gene_name" in df.columns else 0,
            "avg_identity": df["percent_identity"].mean(),
            "avg_evalue": df["evalue"].mean(),
            "avg_bit_score": df["bit_score"].mean(),
            "min_identity": df["percent_identity"].min(),
            "max_identity": df["percent_identity"].max(),
        }

        if "organism" in df.columns:
            summary["organisms"] = df["organism"].value_counts().head(10).to_dict()

        if "protein_name" in df.columns:
            summary["top_proteins"] = df["protein_name"].value_counts().head(10).to_dict()

        return summary

    def save_results(
        self,
        df: pd.DataFrame,
        output_dir: Path,
        min_identity: float = 0
    ) -> None:
        """
        Save aggregated results to multiple output files.

        Args:
            df: Aggregated results DataFrame
            output_dir: Directory for output files
            min_identity: Minimum identity filter applied
        """
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        if df is None or df.empty:
            print("No results to save!")
            return

        if min_identity > 0:
            df = df[df["percent_identity"] >= min_identity]
            print(f"Filtered to {len(df)} hits with >= {min_identity}% identity")

        output_file = output_dir / "aggregated_results.tsv"
        df.to_csv(output_file, index=False, sep="\t")
        print(f"Saved aggregated results: {output_file}")

        if "query_hash" in df.columns and "bit_score" in df.columns:
            top_hits = df.loc[df.groupby("query_hash")["bit_score"].idxmax()]
            top_hits_file = output_dir / "top_hits.tsv"
            top_hits.to_csv(top_hits_file, index=False, sep="\t")
            print(f"Saved top hits: {top_hits_file}")

        high_conf = df[df["percent_identity"] >= 70]
        if not high_conf.empty:
            high_conf_file = output_dir / "high_identity_hits.tsv"
            high_conf.to_csv(high_conf_file, index=False, sep="\t")
            print(f"Saved high identity hits: {high_conf_file}")
        else:
            empty_df = pd.DataFrame(columns=df.columns)
            high_conf_file = output_dir / "high_identity_hits.tsv"
            empty_df.to_csv(high_conf_file, index=False, sep="\t")

        if "gene_name" in df.columns:
            gene_summary = df.groupby("gene_name").agg({
                "query_hash": "nunique",
                "percent_identity": "mean",
                "bit_score": "mean"
            }).reset_index()
            gene_summary = gene_summary.sort_values("query_hash", ascending=False).head(50)
            gene_summary.columns = ["Gene_Name", "Query_Count", "Avg_Identity", "Avg_BitScore"]
            gene_summary_file = output_dir / "gene_summary.tsv"
            gene_summary.to_csv(gene_summary_file, index=False, sep="\t")
            print(f"Saved gene summary: {gene_summary_file}")

        summary = self.create_summary(df)
        summary_file = output_dir / "summary_report.txt"
        with open(summary_file, "w") as f:
            f.write("BLASTP Results Summary\n")
            f.write("=" * 60 + "\n\n")
            f.write(f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n")

            f.write(f"Total Hits: {summary.get('total_hits', 0):,}\n")
            f.write(f"Unique Queries: {summary.get('unique_queries', 0):,}\n")
            f.write(f"Unique Proteins: {summary.get('unique_proteins', 0):,}\n")
            f.write(f"Unique Genes: {summary.get('unique_genes', 0):,}\n\n")

            f.write(f"Average Percent Identity: {summary.get('avg_identity', 0):.2f}%\n")
            f.write(f"Identity Range: {summary.get('min_identity', 0):.2f}% - {summary.get('max_identity', 0):.2f}%\n")
            f.write(f"Average E-value: {summary.get('avg_evalue', 0):.2e}\n")
            f.write(f"Average Bit Score: {summary.get('avg_bit_score', 0):.2f}\n\n")

            if "organisms" in summary:
                f.write("Top Organisms:\n")
                for org, count in summary["organisms"].items():
                    if org:
                        f.write(f"  {org}: {count:,} hits\n")

            if "top_proteins" in summary:
                f.write("\nTop Proteins:\n")
                for prot, count in summary["top_proteins"].items():
                    if prot:
                        f.write(f"  {prot}: {count:,} hits\n")

        print(f"Saved summary report: {summary_file}")
