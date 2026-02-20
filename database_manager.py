"""BLAST database management for batch local BLASTP analysis."""

import gzip
import shutil
import subprocess
from pathlib import Path
from urllib import request


class BlastDatabaseManager:
    """Manages BLAST database creation from user-provided sources."""

    def __init__(self, cache_dir: Path):
        """
        Initialize the database manager.

        Args:
            cache_dir: Directory for caching databases
        """
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.db_dir = self.cache_dir / "databases"
        self.db_dir.mkdir(exist_ok=True)

    def check_blast_installation(self) -> bool:
        """
        Check if BLAST+ tools are installed and accessible.

        Returns:
            True if BLAST+ is available, False otherwise
        """
        try:
            result = subprocess.run(
                ["blastp", "-version"],
                capture_output=True,
                text=True,
                check=False
            )
            if result.returncode == 0:
                version_line = result.stdout.split("\n")[0]
                print(f"BLAST+ detected: {version_line}")
                return True
            return False
        except FileNotFoundError:
            return False

    def download_fasta(self, url: str, db_name: str) -> Path:
        """
        Download FASTA file from URL.

        Args:
            url: URL to download from
            db_name: Name for the database

        Returns:
            Path to the downloaded/extracted FASTA file
        """
        is_gzipped = url.endswith(".gz")

        if is_gzipped:
            download_path = self.db_dir / f"{db_name}.fasta.gz"
            fasta_path = self.db_dir / f"{db_name}.fasta"
        else:
            download_path = self.db_dir / f"{db_name}.fasta"
            fasta_path = download_path

        if fasta_path.exists():
            print(f"FASTA file already exists: {fasta_path}")
            return fasta_path

        print(f"Downloading database from {url}...")
        request.urlretrieve(url, download_path)
        print(f"Download complete: {download_path}")

        if is_gzipped:
            print(f"Extracting {download_path}...")
            with gzip.open(download_path, "rb") as f_in:
                with open(fasta_path, "wb") as f_out:
                    shutil.copyfileobj(f_in, f_out)
            download_path.unlink()
            print(f"Extraction complete: {fasta_path}")

        return fasta_path

    def create_blast_db(self, fasta_file: Path, db_name: str) -> Path:
        """
        Create BLAST database from FASTA file.

        Args:
            fasta_file: Path to FASTA file
            db_name: Name for the database

        Returns:
            Path to the created database (base name)
        """
        db_path = self.db_dir / db_name

        db_files = list(self.db_dir.glob(f"{db_name}.p*"))
        if db_files:
            print(f"BLAST database already exists: {db_path}")
            return db_path

        print(f"Creating BLAST database: {db_name}...")
        cmd = [
            "makeblastdb",
            "-in", str(fasta_file),
            "-dbtype", "prot",
            "-out", str(db_path),
            "-title", db_name
        ]

        result = subprocess.run(cmd, capture_output=True, text=True, check=False)

        if result.returncode != 0:
            raise RuntimeError(f"makeblastdb failed: {result.stderr}")

        print(f"Database created: {db_path}")
        return db_path

    def setup_database(
        self,
        fasta_file: Path = None,
        url: str = None,
        db_name: str = "custom_db"
    ) -> Path:
        """
        Set up BLAST database from either local file or URL.

        Args:
            fasta_file: Path to local FASTA file (optional)
            url: URL to download FASTA from (optional)
            db_name: Name for the database

        Returns:
            Path to the BLAST database

        Raises:
            ValueError: If neither fasta_file nor url is provided
        """
        if fasta_file is None and url is None:
            raise ValueError("Either fasta_file or url must be provided")

        if fasta_file is not None:
            fasta_path = Path(fasta_file)
            if not fasta_path.exists():
                raise FileNotFoundError(f"FASTA file not found: {fasta_file}")

            if str(fasta_path).endswith(".gz"):
                extracted_path = self.db_dir / f"{db_name}.fasta"
                if not extracted_path.exists():
                    print(f"Extracting {fasta_path}...")
                    with gzip.open(fasta_path, "rb") as f_in:
                        with open(extracted_path, "wb") as f_out:
                            shutil.copyfileobj(f_in, f_out)
                fasta_path = extracted_path
        else:
            fasta_path = self.download_fasta(url, db_name)

        return self.create_blast_db(fasta_path, db_name)
