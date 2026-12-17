# Source Code Collection

## Variable Convention

| Variable | Description |
|---|---|
| `${GENOME_FASTA}` | Reference genome FASTA file |
| `${TRANSCRIPT_FASTA}` | Transcript FASTA (cDNA) |
| `${STAR_INDEX}` | STAR reference genome index directory |
| `${FASTQ_R1}`, `${FASTQ_R2}` | Paired-end FASTQ files |
| `${GTF_FILE}` | Gene annotation GTF file |
| `${BAM_FILE}` | Sorted BAM file |
| `${BAM_LIST}` | List of BAM files (one absolute path per line) |
| `${TE_GFF}` | TE annotation file (RepeatMasker GFF format) |
| `${OUTPUT_DIR}` | Output directory |
| `${PREFIX}` | Output file prefix |
| `${THREAD}` | Number of threads |
| `${VCF_FILE}` | VCF genotype file |
| `${PLINK_PREFIX}` | PLINK binary genotype prefix (prefix.bed / prefix.bim / prefix.fam) |
| `${PHENO_BED}` | Phenotype BED file (OMIGA format, first 4 cols: chr start end pheno_id) |
| `${COVARIATES}` | Covariates file |

---

## 1. wgsim - Generate Simulated Data

Source: `260711_RevisionSection_Simulation.md` (most recent)

### Basic Usage

```sh
# Parameter notes:
#   -e 0         Base error rate
#   -r 0         Single-nucleotide polymorphism (SNP) rate
#   -R 0         Insertion/deletion (indel) rate
#   -1 150       R1 read length
#   -2 150       R2 read length
#   -N ${PAIRS}  Total read pair count
#   -S ${SEED}   Random seed

wgsim -e 0 -r 0 -R 0 -1 150 -2 150 \
    -N ${PAIRS} -S ${SEED} \
    ${TRANSCRIPT_FASTA} \
    ${OUTPUT_DIR}/${PREFIX}_1.fq \
    ${OUTPUT_DIR}/${PREFIX}_2.fq
```

### Remove Scaffold Sequences (FASTA Preprocessing)

```sh
# Remove scaffold entries from Ensembl cDNA FASTA
awk '{ if(/>/){print "\n"$0} else {printf $0} }' ${TRANSCRIPT_FASTA} | \
awk '/^>.*scaffold:/ {skip=2} skip>0 {skip--; next} {print}' | \
awk '{
    if(/^>/){
        split($3,bed,":"); gsub(/>/,"",$1);
        for (i=1;i<=NF;i++){
            if($i~/gene_symbol/){
                gene_symbol=$i; gsub(/gene_symbol:/,"",gene_symbol);
            }
        }
        print ">"bed[3]":"bed[4]":"bed[5]":"bed[6]":"gene_symbol":"$1
    } else { print $0 }
}' | awk 'NR!=1' > ${TRANSCRIPT_FASTA_NoScaffold}
```

### Tracing Real Genomic Coordinates via Read Names

wgsim-generated read names encode the original transcript and relative positions, e.g.:
```
ENST00000934934.2_1636_2138_0:0:0_0:0:0_2
  transcript_id   ↑R1  ↑R2
```
This information, combined with a GTF, allows recovery of the true genomic coordinate of each simulated read.

```sh
# Extract exons + UTRs
awk -F'\t' '$3~/exon|utr/' ${GTF_FILE} | \
awk -F'\t' -v OFS='\t' '{
    split($9, a, ";")
    for (i in a) {
        if (a[i] ~ /transcript_id/) {
            gsub(/.*transcript_id "|".*/, "", a[i])
            tid = a[i]
        }
        if (a[i] ~ /transcript_version/) {
            gsub(/.*transcript_version "|".*/, "", a[i])
            ver = a[i]
        }
    }
    print tid"."ver"__"$1, $4, $5, tid, $7
}' | sort -k1,1b -k2,2n > GTF_exons_per_transcript.tsv
```

* split bed file
1       15310   15361   9:14517:25004:-1:WASHC1:ENST00001095459.1_1127_1524_0:0:0_0:0:0_10/1    1       +
1       18912   18942   9:14517:25004:-1:WASHC1:ENST00001095451.1_27_501_0:0:0_0:0:0_12/2       3       +
1       18912   18961   9:14517:25004:-1:WASHC1:ENST00001095460.1_33_482_0:0:0_0:0:0_13/2       3       +
1       18912   18962   9:14517:25004:-1:WASHC1:ENST00001095460.1_47_481_0:0:0_0:0:0_10/1       3       +
```sh
python /share/home/zju_hjy/Z_TE_quantification/260715_Remake_Simulation/wgsim/trace_real_position_fixed.py \
    /share/home/zju_hjy/Z_TE_quantification/260715_Remake_Simulation/wgsim/GTF_exons_per_transcript.tsv \
    ${split_bed} \
    ${output_RealPos} \
    --read-length 150 \
    --r2-position end \
    --include-chrom
```

```py
#!/usr/bin/env python3
"""Map wgsim transcript-derived paired-end reads back to genomic exon blocks.
Input GTF_exons_per_transcript.tsv: transcript__chrom, GTF_start_1based, GTF_end_1based, transcript_id, strand.
Input BED: chrom, start, end, read_name, score, strand; read name has :TRANSCRIPT.VERSION_P1_P2_.../1 or /2.
Output: overlap_bp, read_name, genomic_start_0based, genomic_end_exclusive, original_read_name.
Chromosome included optionally (--include-chrom). One line per exon-overlap block.
"""
import argparse, collections, re, sys

def parse_args():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exons', help='5-column GTF_exons_per_transcript.tsv, GTF 1-based inclusive positions')
    p.add_argument('bed', help='6-column BED with wgsim read names in column 4')
    p.add_argument('output')
    p.add_argument('--read-length', type=int, default=150)
    p.add_argument('--r2-position', choices=['end','start'], default='end', help='Interpret P2 as right boundary (legacy) or left boundary; validate with wgsim')
    p.add_argument('--include-chrom', action='store_true', help='Add chromosome after read_name to avoid ambiguous genomic coordinates')
    return p.parse_args()

def load_exons(path):
    groups=collections.defaultdict(list)
    with open(path) as fh:
        for n,line in enumerate(fh,1):
            if not line.strip() or line.startswith('#'): continue
            f=line.rstrip('\n').split('\t')
            if len(f)<5: f=line.split()
            if len(f)<5: raise ValueError(f'{path}:{n}: expected 5 columns')
            key, st, en, tid, strand=f[:5]
            if strand not in ('+','-'): raise ValueError(f'{path}:{n}: invalid strand {strand}')
            if '__' not in key: raise ValueError(f'{path}:{n}: expected transcript__chrom in column 1')
            chrom=key.rsplit('__',1)[1]
            st,en=int(st)-1,int(en)
            if st>=en: raise ValueError(f'{path}:{n}: invalid exon interval')
            groups[key].append((st,en,chrom,strand))
    result={}
    for key, exons in groups.items():
        if len({x[2] for x in exons})!=1 or len({x[3] for x in exons})!=1:
            raise ValueError(f'Inconsistent chromosome or strand for {key}')
        ordered=sorted((s,e) for s,e,_,_ in exons)
        merged=[]
        for s,e in ordered:
            if merged and s<=merged[-1][1]: merged[-1]=(merged[-1][0],max(merged[-1][1],e))
            else: merged.append((s,e))
        strand=exons[0][3]
        if strand=='-': merged.reverse()
        offset=0; blocks=[]
        for s,e in merged:
            blocks.append((offset,offset+e-s,s,e))
            offset+=e-s
        result[key]=(exons[0][2],strand,blocks,offset)
    by_tx=collections.defaultdict(list)
    for key in result:
        by_tx[key.rsplit('__',1)[0]].append(key)
    return result,by_tx

# Regex isolates transcript ID and positions from the end, avoiding assumptions about preceding colon-delimited fields.
READ_RE=re.compile(r':(?P<tx>[^:_]+)_(?P<p1>\d+)_(?P<p2>\d+)(?:_[^/]*)?/(?P<mate>[12])$')

def main():
    a=parse_args()
    if a.read_length<=0: raise ValueError('read length must be positive')
    exons,by_tx=load_exons(a.exons)
    stats=collections.Counter(); seen=set()
    with open(a.bed) as inp, open(a.output,'w') as out:
        for lineno,line in enumerate(inp,1):
            if not line.strip() or line.startswith('#'): continue
            f=line.split()
            if len(f)<4: raise ValueError(f'{a.bed}:{lineno}: expected >=4 columns')
            name=f[3]
            if name in seen:
                stats['duplicate_bed_records']+=1
                continue
            seen.add(name)
            m=READ_RE.search(name)
            if not m:
                stats['invalid_read_names']+=1
                continue
            candidates=by_tx.get(m['tx'],[])
            if len(candidates)!=1:
                stats['missing_or_ambiguous_transcripts']+=1
                continue
            key=candidates[0]
            chrom,strand,blocks,total=exons[key]
            p1,p2=int(m['p1']),int(m['p2'])
            if m['mate']=='1': rs,re=p1,p1+a.read_length
            elif a.r2_position=='end': rs,re=p2-a.read_length,p2
            else: rs,re=p2,p2+a.read_length
            # wgsim position convention may be 1-based; caller must validate against exact wgsim version.
            if rs<0 or re>total or re<=rs:
                stats['out_of_bounds']+=1
                continue
            hits=0
            for ts,te,gs,ge in blocks:
                lo=max(rs,ts); hi=min(re,te)
                if hi<=lo: continue
                if strand=='+': g0=gs+(lo-ts); g1=gs+(hi-ts)
                else: g0=ge-(hi-ts); g1=ge-(lo-ts)
                values=[str(g1-g0),name]
                if a.include_chrom: values.append(chrom)
                values.extend((str(g0),str(g1),name))
                out.write('\t'.join(values)+'\n')
                hits+=1
            stats['mapped_reads']+=1
            stats['genomic_blocks']+=hits
    print('Transcripts:',len(exons),file=sys.stderr)
    for k,v in sorted(stats.items()): print(f'{k}: {v}',file=sys.stderr)
    if stats['invalid_read_names'] or stats['missing_or_ambiguous_transcripts'] or stats['out_of_bounds']:
        print('WARNING: Some reads were not mapped; review IDs and coordinate convention.',file=sys.stderr)

if __name__=='__main__': 
    main()
```

## 2. STAR - Build Reference Genome Index and Align FASTQ

Source: `STAR.md`, `260711_RevisionSection_Simulation.md` (most recent: 260711)

### Build Genome Index

```sh
# Basic version
STAR --runThreadN ${THREAD} \
    --runMode genomeGenerate \
    --genomeDir ${STAR_INDEX} \
    --genomeFastaFiles ${GENOME_FASTA} \
    --sjdbOverhang 100 \
    --limitGenomeGenerateRAM 4000000000

# Tuned version to fix Aborted (core dumped) error
STAR --runThreadN ${THREAD} \
    --runMode genomeGenerate \
    --genomeDir ${STAR_INDEX} \
    --genomeFastaFiles ${GENOME_FASTA} \
    --limitGenomeGenerateRAM 4000000000 \
    --genomeSAsparseD 4 \
    --limitSjdbInsertNsj 420000
```

### Single-Sample Alignment

```sh
# Basic version (fastq.gz input)
STAR --runThreadN ${THREAD} \
    --genomeDir ${STAR_INDEX} \
    --readFilesIn ${FASTQ_R1} ${FASTQ_R2} \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --outFileNamePrefix ${OUTPUT_DIR}/${PREFIX}

```

## 3. RepeatMasker - TE Annotation

```sh
./RepeatMasker -pa ${THREAD} -species ${SPEC}  -no_is -nolow -norna -poly -html -gff -dir ${OUTPUT_DIR} ${GENOME_FASTA}
```

## 4. AnnoVar - Variant Annotation

```sh
# build
perl /path/to/annovar/retrieve_seq_from_fasta.pl --format refGene --seqfile ${reference_fasta} ${genome_versions[$spec]}_refGene.txt --out ${genome_versions[$spec]}_refGeneMrna.fa  

# annotate variants with AnnoVar
perl /path/to/table_annovar.pl ${VCF_FILE} \
  ${ANNVAR_DIR} \
  -buildver ${BUILD_VERSION} \
  -out test_annovar \
  -protocol refGene \
  -operation g \
  -remove -polish -vcfinput -nastring .
```

## 5. StringTie - Gene Quantification

### Single-Sample Quantification (-e mode: estimate reference transcript abundances only)

```sh
# Parameter notes:
#   -e       Estimate abundances of reference transcripts only (specified by -G), no de novo assembly
#   -G ${GTF}  Reference annotation file
#   -o       Output GTF
#   -A       Gene abundance output file (FPKM/TPM)
#   -p       Number of threads
#   -B       Output Ballgown-format tables
#   -f       Minimum isoform fraction (default 0.01)

stringtie ${BAM_FILE} \
    -p ${THREAD} \
    -e \
    -G ${GTF_FILE} \
    -o ${OUTPUT_DIR}/${PREFIX}.gtf \
    -A ${OUTPUT_DIR}/${PREFIX}.tsv \
    -B
```

## 6. LATTE - TE Quantification

Source: `260711_RevisionSection_LATTE_Script.md` (most recent, full script)

### LATTE Usage and Parameters

### Single-Sample Run

```sh
LATTE -b ${BAM_FILE} \
    -g ${TE_GFF} \
    -o ${PREFIX}
```

### Multi-Sample Batch Run (Parallel)

```sh
# Generate BAM list
ls ${BAM_DIR}/*bam > ${BAM_LIST}

# Batch run with multi-thread parallelization
LATTE -l ${BAM_LIST} \
    -g ${TE_GFF} \
    -o ${OUTPUT_DIR}/ \
    -t ${THREAD}
```

### Enable Abnormal ERV Detection

```sh
LATTE -b ${BAM_FILE} \
    -g ${TE_GFF} \
    -o ${PREFIX} \
    -e
```


### TE_GFF Format Requirement

```
# Standard RepeatMasker GFF format, 9 columns:
# col1: seqname
# col2: RepeatMasker
# col3: similarity (or "match")
# col4: start
# col5: end
# col6: score
# col7: strand
# col8: .
# col9: "Motif:${family}" (contains 4 fields: family, consensus, subfamily, name)
```

---

## 7. LeafCutter - Detect Alternative Splicing

1. Step 1: BAM → Junction Files (bam2junc)

```sh
leafcutter/scripts/bam2junc.sh ${BAM_FILE} ${OUTPUT_DIR}/${SAMPLE_ID}.juncs
```

2. Step 2: Intron Clustering (leafcutter_cluster.py)

```sh
# Generate junction file list
ls ${JUNC_DIR}/*.juncs.filtered > TMP_juncfiles.txt

# Cluster: -m min supporting reads, -l max intron length
python leafcutter/clustering/leafcutter_cluster.py \
    -j TMP_juncfiles.txt \
    -m 50 \
    -o ${spec} \
    -l 500000

# Output: ${spec}_perind.counts.gz (per-individual counts)
```

3. Step 3: Annotate Intron Clusters to Genes

```sh
# Map clusters to GTF-annotated genes
python leafcutter/clustering/get_cluster_gene.py \
    ${GTF_FILE} \
    ${spec}_perind.counts.gz
```

4. Step 4: Low-Abundance Intron Filtering

```sh
# Filter: no expression in >50% samples OR unique values < max(10, 0.1*n)
zcat ${spec}_perind.counts.gz | awk '
    NR==1{sample_num=NF-1; print $0} 
    {
    delete seen
    for(i=1;i<=NF;i++) seen[$i]++
    uniq_num = length(seen);
    line=$0; gsub(/\/0/,"",line); zero_count=gsub(/0/, "&", line); 
        if((zero_count < sample_num/2) && (uniq_num >= sample_num*0.1)) {
            print $0
        }
    }' > ${spec}_perind.counts.filtered

# Keep only intron clusters located within genes
awk 'NR==FNR{if($5!="?"){gene[$2,$3,$4,$1]=$5}; next} 
    {split($1,a,":"); if($1=="chrom"){print}; 
    if((a[1],a[2],a[3],a[4]) in gene){$1=$1"_"gene[a[1],a[2],a[3],a[4]]; print}}' \
    ${spec}.clu2gene.txt ${spec}_perind.counts.filtered > tmp && mv tmp ${spec}_perind.counts.filtered

gzip ${spec}_perind.counts.filtered
```

5. Step 5: Generate Phenotype BED Files

```sh
# prepare_phenotype_table.py normalizes counts and converts to BED format
python leafcutter/scripts/prepare_phenotype_table.py \
    ${spec}_perind.counts.filtered.gz \
    -p 10    # -p: compute N PCs as covariates

# Output: ${spec}_perind.counts.filtered.gz.phen_${chr} (split by chromosome)

# Merge chromosomes and fix chr names
gene.bed="${OUTPUT_DIR}/gene.bed"   # Gene coordinate BED extracted from GTF
```


## 8. OMIGA - molQTL Mapping

### Prerequisite: VCF → PLINK Binary Format

```sh
# VCF → PLINK binary
plink2 \
    --vcf ${VCF_FILE} \
    --make-bed \
    --chr 1-22 \
    --allow-extra-chr \
    --out ${PLINK_PREFIX}
```

### Prerequisite: Phenotype BED Generation

```sh
source conda activate eQTL

# Extract TSS.bed from GTF (4 columns: chr start end gene_id)
awk -v FS="\t" -v OFS="\t" '$3~/gene/{split($9,a," "); gsub(/"|;/,"",a[2]); \
    print $1,$4,$5,a[2]}' ${GTF_FILE} | sort -k1,1 -k2,2n > TSS.bed
```

#### pheno.r — Normalize expression and generate phenotype BED

```sh
Rscript ./pheno.r ReadCount TPM TSS.bed ${PREFIX} --no-save
# Input:  Arg1=Count matrix, Arg2=TPM matrix, Arg3=TSS.bed, Arg4=prefix
# Output: ${PREFIX}.phenotype.bed  (columns: Chr Start End Name + per-sample TMM-INV values)
```

```r
# pheno.r
options(stringsAsFactors = FALSE)
library(edgeR)
library(preprocessCore)
library(RNOmni)
library(data.table)
library(R.utils)

"%&%" = function(a, b) { paste0(a, b) }
inverse_normal_transform = function(x) { qnorm(rank(x) / (length(x)+1)) }

ARGS <- commandArgs(trailingOnly = TRUE)
file_counts    = ARGS[1]   # Counts matrix: rows=genes, cols=samples
file_tpm       = ARGS[2]   # TPM matrix:  rows=genes, cols=samples
tss_annot_file = ARGS[3]   # TSS annotation BED (4 cols: chr start end gene_id)
tis            = ARGS[4]   # Output prefix

Counts = fread(file_counts, data.table=F)
TPM    = fread(file_tpm,    data.table=F)

# --- TMM normalization ---
expr_counts = Counts
samids = colnames(expr_counts)
expr   = DGEList(counts = expr_counts)
y      = calcNormFactors(expr, method = "TMM")
TMM    = cpm(y, normalized.lib.sizes = T)

# --- Filtering thresholds ---
count_threshold      = 1
tpm_threshold        = 0.1
sample_frac_threshold = 0.2

expr_tpm = TPM[rownames(expr_counts), samids]
tpm_th   = rowSums(expr_tpm >= tpm_threshold)
count_th = rowSums(expr_counts >= count_threshold)
mask     = (tpm_th   >= sample_frac_threshold * length(samids)) &
           (count_th >= sample_frac_threshold * length(samids))
TMM_pass = TMM[mask, ]

# --- Inverse normal transform per row (across samples) ---
TMM_inv = t(apply(TMM_pass, MARGIN = 1, FUN = inverse_normal_transform))
rownames(TMM_inv) = rownames(expr_tpm)[as.numeric(rownames(TMM_inv))]

# --- Merge with TSS annotation → BED ---
region_annot = fread(tss_annot_file, sep = "\t")
geneid       = region_annot$V4
expr_matrix  = TMM_inv[rownames(TMM_inv) %in% geneid, ]
expr_matrix  = expr_matrix[, order(colnames(expr_matrix))]

bed_annot = region_annot[region_annot$V4 %in% rownames(expr_matrix), ]
bed       = data.frame(bed_annot, expr_matrix[bed_annot$V4, ])
bed       = bed[order(bed[,1], bed[,2]), ]
colnames(bed)[1:4] = c("Chr", "Start", "End", "Name")

fwrite(bed, file = tis %&% ".phenotype.bed", sep = "\t")
```

#### geno.r — Genotype PCA

**Dependencies:** `SNPRelate`

Converts VCF → GDS, runs `snpgdsPCA`, and selects the top N genotype PCs based on sample size:
- N < 150 → 3 PCs
- 150 ≤ N < 250 → 5 PCs
- N ≥ 250 → 10 PCs

```sh
Rscript ./geno.r ${VCF_FILE} ${PREFIX} --no-save
# Input:  Arg1=VCF file
# Output: PCA_eigenvect.txt  (SampleID + genotypePC1..PCn)
#         PCA_var.txt        (variance explained per PC)
```

```r
# geno.r — Genotype PCA via SNPRelate
library(SNPRelate)

"%&%" = function(a, b) { paste0(a, b) }
ARGS    <- commandArgs(trailingOnly = TRUE)
vcf.fn  <- ARGS[1]

snpgdsVCF2GDS(vcf.fn, "ccm.gds", method = "biallelic.only")
genofile <- snpgdsOpen("ccm.gds")
ccm_pca  <- snpgdsPCA(genofile)

n_samples <- length(ccm_pca$sample.id)
if      (n_samples < 150)  { npc <- 3 }
else if (n_samples < 250)  { npc <- 5 }
else                        { npc <- 10 }

pca_genotype <- ccm_pca$eigenvect[, 1:npc]
colnames(pca_genotype) <- paste0("genotypePC", 1:npc)
rownames(pca_genotype) <- ccm_pca$sample.id

pca_genotype0 <- data.frame(SampleID = ccm_pca$sample.id, pca_genotype)
pca_var0      <- data.frame(genotypePC = 1:npc,
                            eigenval   = ccm_pca$eigenval[1:npc],
                            varprop    = ccm_pca$varprop[1:npc])

write.table(pca_genotype0, "PCA_eigenvect.txt", sep = "\t",
            row.names = F, quote = FALSE)
write.table(pca_var0,      "PCA_var.txt",       sep = "\t",
            row.names = F, quote = FALSE)
```

#### pca.r — Phenotype PCA + Covariate assembly

**Dependencies:** `PCAForQTL`, `stringr`

Computes expression PCs (`prcomp`), picks `K_elbow` via `PCAForQTL::runElbow`,
filters known genotype covariates (`PCAForQTL::filterKnownCovariates`,
`unadjustedR2_cutoff = 0.9`), and assembles the final covariate matrix.

```sh
Rscript ./pca.r ${PREFIX}.phenotype.bed PCA_eigenvect.txt ${PREFIX} --no-save
# Input:  Arg1=phenotype BED, Arg2=PCA_eigenvect.txt from geno.r, Arg3=prefix
# Output: ${PREFIX}.covariates.txt  (covariates × samples, row.names=T for OMIGA)
```

```r
# pca.r — Phenotype PCA + Covariate assembly for OMIGA
library(PCAForQTL)
library(stringr)

"%&%" = function(a, b) { paste0(a, b) }
ARGS   <- commandArgs(trailingOnly = TRUE)
pheno  <- ARGS[1]   # phenotype BED from pheno.r
geno   <- ARGS[2]   # PCA_eigenvect.txt from geno.r
tis    <- ARGS[3]   # Output prefix

# --- Phenotype PCA ---
dataGeneExpressionFP <- read.table(pheno, header = T, encoding = "UTF-8")
expr <- t(dataGeneExpressionFP[, -(1:4)])   # rows = samples, cols = genes

prcompResult <- prcomp(expr, center = TRUE, scale. = TRUE)
PCs          <- prcompResult$x
K_elbow      <- PCAForQTL::runElbow(prcompResult = prcompResult)
PCsTop       <- PCs[, 1:K_elbow]

# --- Known covariates (genotype PCs) ---
knownCovariates <- read.table(geno, header = T, row.names = 1)
rownames(PCsTop) <- rownames(expr)
PCsTop           <- PCsTop[order(rownames(PCsTop)), ]
knownCovariates  <- knownCovariates[order(rownames(knownCovariates)), ]

# --- Filter covariates correlated with PCs (R² > 0.9 → removed) ---
knownCovariatesFiltered <- PCAForQTL::filterKnownCovariates(
    knownCovariates, PCsTop, unadjustedR2_cutoff = 0.9)

PCsTop          <- scale(PCsTop)
covariatesToUse <- cbind(knownCovariatesFiltered, PCsTop)
covariates      <- t(covariatesToUse)

write.table(covariates, tis %&% ".covariates.txt",
            sep = "\t", row.names = T, quote = FALSE)
```

#### Post-processing: Phenotype BED format adjustment for OMIGA

```sh
# Strip chr prefix from phenotype BED; prepend empty col to covariates header
awk 'NR==1{print "\t"$0} NR!=1 {print $0}' ${PREFIX}.covariates.txt > tmp && mv tmp ${PREFIX}.covariates.txt
awk -v OFS="\t" 'NR==1{$1="#chr"; $2="start"; $3="end"; $4="gene_id"; print $0} \
    NR!=1{gsub(/chr/,"",$1); print $0}' ${PREFIX}.phenotype.bed > reformat.${PREFIX}.phenotype.bed
```

### TE/Gene Expression Matrix Format Requirement (OMIGA Input)

```
# First row: first column empty (\t prefix), remaining columns = sample IDs
# Subsequent rows: phenotype_id + expression values per sample
# TE locus format example: `chr1|1000|2000|AluSg|+|...` (enclosed in backticks)
#
# ^INA20508^INA12812^IHG00315^...   ← header (leading tab in first col)
# `HLA-DQA1*01:01:02|98|407|AluSg|1|310|+`\t0\t0\t1...   ← one row per TE
```

### OMIGA cis-QTL Mapping

```sh
omiga --mode cis \
    --genotype ${PLINK_PREFIX} \
    --phenotype ${PHENO_BED} \
    --covariates ${COVARIATES} \
    --prefix ${PREFIX}_ \
    --thread ${THREAD} \
    --output-dir ${OUTPUT_DIR}
```

### OMIGA cis-independent QTL Mapping (Conditional Analysis)

```sh
# Run cis first, then conditional analysis based on cis results
omiga --mode cis_independent \
    --genotype ${PLINK_PREFIX} \
    --cis-file ${PREFIX}_.cis_qtl.txt.gz \
    --phenotype ${PHENO_BED} \
    --covariates ${COVARIATES} \
    --prefix ind_${PREFIX}_ \
    --thread ${THREAD} \
    --output-dir ${OUTPUT_DIR}
```

