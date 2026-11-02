# Data provenance and unit of analysis

| Dataset | Input file(s) | Sample/unit | Analytical subset | Processing |
|---|---|---|---|---|
| GSE135251 | NPZ counts + GEO metadata | 216 source samples | 206 staged disease-associated samples (10 source controls omitted) | sample-aligned target median-ratio normalization; stage Spearman |
| GSE162694 | compressed raw counts CSV + aligned metadata | 143 source samples | 112 F0–F4; 31 normal/un-staged excluded | median-ratio normalization and stage Spearman |
| GSE130970 | tximport TPM Entrez-ID matrix + aligned metadata | 78 samples | all 78 | log2(TPM+1), stage Spearman |
| GSE124395 | normal-liver atlas matrix + cluster partitions | 12,622 source expression cells | 10,372 annotated cluster cells; 2,250 unannotated excluded | C6orf223 positive expression, cell-level Fisher; historic clusters 4,7,24,39 |
| GSE136103 | 20 compressed gene x barcode MatrixMarket libraries + existing lineage metadata | 62,210 source barcodes | 58,358 matched annotated cells; 3,852 unannotated excluded | ENSG00000181577 UMI >0; donor-level permutation on cholangiocytes |

For GSE136103, 104 raw-library positive cells vs 100 positive among annotated cells: the difference consists of four excluded, unannotated cells. Among 3,369 cholangiocytes, 84 cells are positive (96 target UMI). There are 10 source donors but only 9 with evaluable cholangiocytes (5 healthy, 4 cirrhotic); do **not** replace missing cholangiocyte captures with zero.

`data/raw/GSE136103/test_healthy_genes.tsv.gz` is a stray gene file; **not** a 21st complete library.

Primary inference is from samples/donors, not independently sampled cells. Study cohorts and disease definitions follow original public metadata; avoid assuming historical NAFLD labels meet all modern MASLD diagnostic criteria.

### Data availability for a public release

Reference GEO accessions GSE135251, GSE162694, GSE130970, GSE124395, GSE136103. Supply exact landing/download links, source file checksums, acquisition/access dates, and licensing/consent details after source verification. The binary matrices are omitted here intentionally.
