FROM python:3.12-slim

LABEL maintainer="Toan Phung"
LABEL description="Batch Local BLASTP Analysis with NCBI BLAST+ and Python"

RUN apt-get update && apt-get install -y --no-install-recommends \
    ncbi-blast+ \
    wget \
    && rm -rf /var/lib/apt/lists/*

RUN blastp -version && makeblastdb -version

COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir -r /app/requirements.txt

COPY *.py /app/
WORKDIR /app

ENTRYPOINT ["python", "blastp_runner.py"]
