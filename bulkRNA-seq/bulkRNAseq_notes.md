---
title: "bulkRNA-seq"
author: "Putri Ramadani"
date: "2026-11-23"
output: html_document
---


# Verifying FASTQ files against their MD5 checksums
An MD5 checksum is a 32 character hexadecimal number that is computed on a file. 
If two files have the same MD5 checksum value, it is highly probable that the two files are the same.
It is generally used to check data integrity.
For example: d41d8cd98f00b204e9800998ecf1000e.
Change even a single byte of the file and the checksum comes out completely different. 
That makes it useful for checking that a file arrived intact.

## for Mac users, use md5sum filename
```bash
# go to the data_release directory where fastq is at

cat MD5.txt        # prints the whole file
less MD5.txt       # scroll through it (best for big files)
md5sum MD5.txt     # calculate the checksum
md5sum -c MD5.txt

# if no MD5.txt available, do:
md5sum samplename.bam
cat samplename.bam.md5
# the two hashes must match
```
With -c, each file is reported as OK or FAILED.
One caveat: MD5 is fine for catching accidental corruption. 
It's no longer considered secure against deliberate tampering, because people can create two different files with the same MD5. 
For security-sensitive checks, use SHA-256 (sha256sum).

## check MD5 using sbatch
If you have many samples and no MD5.txt is available, it could be a hassle to check MD5 one by one using `md5sum` and `cat`
Check them using the `for` loop below:
```bash
#!/bin/bash
#SBATCH --partition=veryhimem
#SBATCH --job-name=md5check
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --mem=90G
#SBATCH --cpus-per-task=4
#SBATCH -N 1
#SBATCH --output=md5check_%j.out

DATADIR=/cluster/projects/labgroup/datasets        
OUT=$SLURM_SUBMIT_DIR/md5_check.tsv

echo -e "sample\texpected\tcomputed\tstatus" > "$OUT"

for bam in "$DATADIR"/*/*.bam; do
    sample=$(basename "$bam" .bam)
    md5file="$bam.md5"

    if [[ ! -f "$md5file" ]]; then
        echo -e "$sample\tNA\tNA\tMISSING_MD5" >> "$OUT"
        continue
    fi

    expected=$(awk '{print tolower($1)}' "$md5file" | tr -d '\r')
    computed=$(md5sum "$bam" | awk '{print $1}')

    if [[ "$expected" == "$computed" ]]; then
        status="OK"
    else
        status="MISMATCH"
    fi

    echo -e "$sample\t$expected\t$computed\t$status" >> "$OUT"
done

echo "Done. Summary:"
cut -f4 "$OUT" | tail -n +2 | sort | uniq -c
```

## for Windows users
- Double click "MD5-win.exe", click OK on the popped window
- Click "Verify sums" and choose "MD5.txt" in data_release folder, then click OK
- Wait until the task is done
Red indicates error
Yellow indicates processing
Green indicates checking pass

Source: Novogene MD5 manual

# Check available reference genome
First, better to check in /cluster/tools/data/ 
No need to rush to download the reference genome
Make sure the reference ver is compatible with the reference used by the seq tool
e.g. GRCh37 by Illumina vs other GRCh versions
```bash
samtools view -H samplename.bam | grep "^@SQ" | head -3

# output:
# @SQ     SN:chr1 LN:249250666
# @SQ     SN:chr2 LN:243199334
# @SQ     SN:chr3 LN:198022467
```
Chromosome names: GRCh37 usually uses 1, 2, X, Y, and MT, whereas hg19 typically adds a chr prefix (chr1, chr2, chrX, chrY, chrM)


# QC: TPM, detected genes, and MT fraction per sample
```{r}
library(ggplot2)

# Read featureCounts output, keeping the annotation columns for now
fc <- read.table("/cluster/projects/xxx/exonic/counts.unstranded.txt", header = TRUE, row.names = 1,
                 comment.char = "#", check.names = FALSE)

annot <- fc[, 1:5]     # Chr, Start, End, Strand, Length
cts   <- as.matrix(fc[, -(1:5)])
colnames(cts) <- sub("\\.sort\\.bam$", "", basename(colnames(cts)))
head(colnames(cts))     


# Mitochondrial genes: Chr column is "chrM" (or "MT"), repeated per exon, e.g. "chrM;chrM"
mito <- grepl("^(chrM|MT)(;|$)", annot$Chr)
sum(mito)                     
# [1] 13
# 13 mito genes found

# Clean count sample names
colnames(cts) <- sub("\\.sort(\\.bam)?$", "", basename(colnames(cts)))

# Set Excel row names
meta_dir <- "/cluster/projects/xxx/QC"
sample_info <- read_excel(file.path(meta_dir, "metadata.xlsx"))   
sample_info <- as.data.frame(sample_info)
head(sample_info)

rownames(sample_info) <- trimws(as.character(sample_info$Sample_name))
setdiff(colnames(cts), rownames(sample_info))  
#character(0)

# build the QC table with the clean names
qc <- data.frame(
  sample   = colnames(cts),
  total    = colSums(cts) / 1e6,
  detected = colSums(cts > 0),
  mito_pct = 100 * colSums(cts[mito, , drop = FALSE]) / colSums(cts)
)

# Add Celltype as the group
qc$group <- sample_info[qc$sample, "Celltype"]
table(qc$group)                


# Plots
p_total <- ggplot(qc, aes(sample, total, fill = group)) +
  geom_col() + labs(x = NULL, y = "total counts (million)", title = "total counts per sample") +
  theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8))
p_total

p_detected <- ggplot(qc, aes(sample, detected, fill = group)) +
  geom_col() + labs(x = NULL, y = "detected genes", title = "detected genes per sample") +
  theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8))
p_detected

p_mito <- ggplot(qc, aes(sample, mito_pct, fill = group)) +
  geom_col() + labs(x = NULL, y = "mitochondrial counts (%)", title = "mitochondrial fraction per sample") +
  theme_classic() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 8))
p_mito
```

# Check why some samples have significantly low detected genes
## Run FastQC on the raw reads
get a .html report for reads quality, possible contamination etc
```bash
module load fastqc
mkdir -p fastqc_out
fastqc -o fastqc_out \
  /cluster/projects/xxx/01.RawData/CAF2_10/*.fq.gz \ #lowreads
  /cluster/projects/xxx/01.RawData/HTSL_3/*.fq.gz #normal sample with high reads
```
If the sequencing depth from the FastQC result is fine but the detected genes are low, try check each unmapped reads and check if those unmapped reads could be match to some other reference.

## Check unmapped reads in the STAR output log file
Unmapped reads are sequencing reads that could not be aligned to the reference genome under the current alignment settings. STAR reports these in Log.final.out.

Categories of Unmapped Reads in STAR
- Unmapped: too short: The matched sequence length (or score) is shorter than your minimum alignment length threshold, so STAR filters the read out.
- Unmapped: too many mismatches: STAR finds potential alignment seeds, but the read has more base mismatches (or indels) than allowed by your mismatch filter.
- Unmapped: other: Reads that fail to map for reasons other than length or mismatch count, most commonly because no valid anchor seeds are found or seeds map too many times. 
```bash
grep -A 4 "UNMAPPED READS:" /cluster/projects/xxxx/processed_GRCh38_cellranger/RNA_aligned/CAF2_2_Log.final.out


# iCAF2_2_Log.final.out
                                  UNMAPPED READS:
  Number of reads unmapped: too many mismatches |       0
       % of reads unmapped: too many mismatches |       0.00%
            Number of reads unmapped: too short |       19339492
                 % of reads unmapped: too short |       92.08%

# CAF2_1_Log.final.out
                                  UNMAPPED READS:
  Number of reads unmapped: too many mismatches |       0
       % of reads unmapped: too many mismatches |       0.00%
            Number of reads unmapped: too short |       21246062
                 % of reads unmapped: too short |       92.59%

# CAF2_2_Log.final.out
                                  UNMAPPED READS:
  Number of reads unmapped: too many mismatches |       0
       % of reads unmapped: too many mismatches |       0.00%
            Number of reads unmapped: too short |       23002747
                 % of reads unmapped: too short |       92.99%


less /cluster/projects/xxxx/processed_GRCh38_cellranger/RNA_aligned/CAF2_2_Log.final.out
                          Number of input reads |       24736051
                      Average input read length |       300
                                    UNIQUE READS:
                   Uniquely mapped reads number |       1175393
                        Uniquely mapped reads % |       4.75%
                          Average mapped length |       255.51
                       Number of splices: Total |       1339875
            Number of splices: Annotated (sjdb) |       1325321
                       Number of splices: GT/AG |       1320122
                       Number of splices: GC/AG |       10347
                       Number of splices: AT/AC |       824
               Number of splices: Non-canonical |       8582
                      Mismatch rate per base, % |       3.57%
                         Deletion rate per base |       0.10%
                        Deletion average length |       1.89
                        Insertion rate per base |       0.08%
                       Insertion average length |       2.30
                             MULTI-MAPPING READS:
        Number of reads mapped to multiple loci |       539243
             % of reads mapped to multiple loci |       2.18%
        Number of reads mapped to too many loci |       10557
             % of reads mapped to too many loci |       0.04%
                                  UNMAPPED READS:
  Number of reads unmapped: too many mismatches |       0
       % of reads unmapped: too many mismatches |       0.00%
            Number of reads unmapped: too short |       23002747
                 % of reads unmapped: too short |       92.99%
                Number of reads unmapped: other |       8111
                     % of reads unmapped: other |       0.03%
                                  CHIMERIC READS:
                       Number of chimeric reads |       0
                            % of chimeric reads |       0.00%
```
Log Metric	
% of reads unmapped: too short	
Meaning the aligned portion of the read did not meet the minimum length threshold (default is two-thirds of the read length).	
Common causes are residual sequencing adapters, low-quality read ends, or wrong reference genome.

## Troubleshoot unmapped reads with BLAST
```{bash}
head -n 100 CAF2_1_Unmapped.out.mate1 | awk 'NR%4==1 {print ">"substr($0,2)} NR%4==2 {print $0}' > CAF2_1_blast.fasta
cat CAF2_1_blast.fasta
```
In a standard FASTQ file, every single read takes up 4 lines:
1. Line 1: Sequence header (starts with @)
2. Line 2: The actual DNA/RNA bases (A, T, C, G)
3. Line 3: A separator (+)
4. Line 4: Quality scores for each base

Changing the number of reads you want to subset must be a multiple 4
Example:
for 25 reads: use head -n 100
for 10 reads: use head -n 40
for 100 reads: use head -n 400


I pasted the 25 reads into NCBI BLAST, and it showed "Mus musculus". Question: Does the experiment involve co-culture or PDX? If yes, then consider adding a mouse genome reference.
Another solution to consider is submitting the CAF sample for troubleshooting re-prep. If it still comes out mouse, then it can be concluded that the samples were originally contaminated.


## Low total counts 
Notes:
bulkRNA-seq of a cell line sample treated with CAR can have a high % of dead cells, thus affecting the total counts per sample.






