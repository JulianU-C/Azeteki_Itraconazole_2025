#!/bin/bash
#SBATCH --job-name=hisat-string-td2-stranded
#SBATCH --mail-user=youremail@umich.edu
#SBATCH --mail-type=END,FAIL
#SBATCH --account=tcernak0
#SBATCH --cpus-per-task=8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=80G
#SBATCH --time=48:00:00
#SBATCH --partition=standard
#SBATCH --output=/path/to/err
#SBATCH --error=/path/to/err

BASE=/path/to/base/directory #base directory
GENOME=$BASE/aAteZet1.2.fas # genome
IDX=$BASE/AZ_tran # indexed genome
CLEAN=$BASE/clean # location cleaned reads (R1 and R2)
ST=$BASE/stringtie
TD=$BASE/transdecoder
EM=$BASE/eggnog
SQ=$BASE/salmonquant
source ~/.bashrc

## 0. Index the reference genome (already ran this, just run once) ##
# hisat2-build "$GENOME" "$IDX"

mkdir -p "$ST" "$TD" "$EM" "$SQ"

## 1. Align + sort BAMs ##
conda activate zeteki-rna

cd "$CLEAN"
while read -r prefix; do
  fq1="${prefix}.R1.fq.gz"
  fq2="${prefix}.R2.fq.gz"

  if [[ -f "$fq1" && -f "$fq2" ]]; then
    hisat2 -p "${SLURM_CPUS_PER_TASK}" --dta --rna-strandness RF \
      -x "$IDX" -1 "$fq1" -2 "$fq2" \
      | samtools view -bS - \
      | samtools sort -@ "${SLURM_CPUS_PER_TASK}" -o "${prefix}.sorted.bam" -

    samtools index "${prefix}.sorted.bam"
  else
    echo "Warning: $fq1 or $fq2 not found!" >&2
  fi
done < prefixes.txt


## 2. StringTie per-sample ##
while read -r prefix; do
  bam="${prefix}.sorted.bam"
  if [[ -f "$bam" ]]; then
    stringtie "$bam" -p "${SLURM_CPUS_PER_TASK}" --rf \
      -o "$ST/${prefix}.gtf" -l "$prefix"
  else
    echo "Warning: $bam not found!" >&2
  fi
done < prefixes.txt

# 2a. merge
ls -1 "$ST"/*.gtf > "$ST"/mergelist.txt
stringtie --merge -p "${SLURM_CPUS_PER_TASK}" -o "$ST/stringtie_merged.gtf" "$ST/mergelist.txt"


## 3. Extract transcript FASTA ##
gffread "$ST/stringtie_merged.gtf" -g "$GENOME" -w "$BASE/merged_transcripts.fa"
conda deactivate


## 4. TransDecoder + BLASTP + eggNOG ##
conda activate TD2_env
TD2.LongOrfs -t "$BASE/merged_transcripts.fa" -O "$TD"
conda deactivate

conda activate blast
blastp -query "$TD/longest_orfs.pep" -db "$BASE/bufo_prot_db" \
  -out "$TD/blastp.out" -evalue 1e-5 -outfmt 6 -num_threads "${SLURM_CPUS_PER_TASK}"
conda deactivate

conda activate TD2_env
TD2.Predict -t "$BASE/merged_transcripts.fa" --retain-blastp_hits "$TD/blastp.out" -O "$TD"
conda deactivate

conda activate eggnog
emapper.py -i "$CLEAN/merged_transcripts.fa.TD2.pep" --itype proteins --tax_scope 2759 \
  --output_dir "$EM" -m diamond --cpu "${SLURM_CPUS_PER_TASK}" --override \
  --data_dir "$BASE/eggnog_db" -o emapper
conda deactivate

## 5. salmon for transcript-level
conda activate salmon
salmon index -t $BASE/merged_transcripts.fa -i $BASE/salmon_merged_index -k 31
while read -r prefix; do
  salmon quant -i $BASE/salmon_merged_index \
  -l ISR \
  -1 ${prefix}.R1.fq.gz -2 ${prefix}.R2.fq.gz \
  -p ${SLURM_CPUS_PER_TASK} \
  --validateMappings \
  -o "$SQ/${prefix}"
done < prefixes.txt
conda deactivate
