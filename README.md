# pire_pomacentrus_brachialis_lcwgs_nf
Nextflow pipelines run on Pba PGal. Start from Jem Baldisimo's work on [pire_pomacentrus_brachialis_lcwgs](https://github.com/philippinespire/pire_pomacentrus_brachialis_lcwgs). Also see [doi:10.5281/zenodo.21422209](https://doi.org/10.5281/zenodo.21422209).

Note August 2025 discussion on Slack about mislabeling in Pba. 

| Individual_ID	| seq_id |
| ---- | ---- |
| Pba-AGal_001	| Pba-AGal_001-Ex1-8G-lcwgs-1-2 |
| Pba-AGal_002	| Pba-AGal_001-Ex1-8H-lcwgs-1-2 |
| Pba-AGal_003	| Pba-AGal_002-Ex1-9A-lcwgs-1-2 |
| Pba-AGal_004	| Pba-AGal_003-Ex1-9B-lcwgs-1-2 |
| Pba-AGal_005	| Pba-AGal_004-Ex1-10G-lcwgs-1-2 |
| Pba-AGal_006	| Pba-AGal_005-Ex1-9D-lcwgs-1-2 |
| Pba-AGal_007	| Pba-AGal_006-Ex1-9E-lcwgs-1-2 |
| Pba-AGal_008	| Pba-AGal_007-Ex1-9F-lcwgs-1-2 |
| Pba-AGal_009	| Pba-AGal_008-Ex1-9G-lcwgs-1-2 |
| Pba-AGal_010	| Pba-AGal_009-Ex1-9H-lcwgs-1-2 |
| Pba-AGal_011	| Pba-AGal_010-Ex1-10A-lcwgs-1-2 |
| Pba-AGal_012	| Pba-AGal_011-Ex1-10B-lcwgs-1-2 |

## nf-trim-generode

### Get new reference genome
Get a newly available reference genome from Iridian:
```
mkdir /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/data
cd ../data
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/049/176/895/GCA_049176895.1_ASM4917689v1/GCA_049176895.1_ASM4917689v1_genomic.fna.gz 
gunzip GCA_049176895.1_ASM4917689v1_genomic.fna.gz
```

Trim it to >20kb, make dictionary, and index it:
```
salloc
module load container_env seqtk
crun.seqtk seqtk seq -L 20000 GCA_049176895.1_ASM4917689v1_genomic.fna > GCA_049176895.1_ASM4917689v1_genomic_20kb.fna
module unload container_env seqtk
module load container_env samtools/1.19
crun.samtools samtools dict GCA_049176895.1_ASM4917689v1_genomic_20kb.fna -o GCA_049176895.1_ASM4917689v1_genomic_20kb.dict
crun.samtools samtools faidx GCA_049176895.1_ASM4917689v1_genomic_20kb.fna
module unload container_env samtools/1.19
module load container_env bwa
crun bwa index GCA_049176895.1_ASM4917689v1_genomic_20kb.fna # this part is slow
exit
```

How big is it?
```
bash
awk '!/^>/ {sum += length($0)} END {print sum}' GCA_049176895.1_ASM4917689v1_genomic_20kb.fna
```
800,330,223 bp = 800 Mb

### Set up and run
Copy over the base Nextflow files from a local copy (alternatively, could have cloned them from GitHub):
```
rsync -a --exclude='work/' --exclude='results/' --exclude='data' --exclude='.nextflow/' --exclude='.nextflow.log*' /archive/carpenterlab/pire/mpinsky/pire_corythoichthys_haematopterus_lcwgs_nf/nf-trim-generode/ nf-trim-generode/
cd nf-trim-generode
cp /archive/carpenterlab/pire/mpinsky/pire_corythoichthys_haematopterus_lcwgs_nf/.gitignore /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf
```

Create symlinks to the fastq files from Jem's analysis (e.g., Pba-AGal_001-Ex1-8G-lcwgs_L1_1.fq.gz) and rename them appropriately (e.g., `<sampleID>_<extraction>_<index>-<lane>_R1.fq.gz`):
```
mkdir data
mkdir data/symlinks
bash

# historical files
for f in /archive/carpenterlab/pire/pire_pomacentrus_brachialis_lcwgs/GenErode_Pba_20k/historical/Verde/*.fq.gz; do
    [ -e "$f" ] || continue

    if [[ "$f" =~ Pba-([^-]+)_([0-9]+)-([^-]+)-([^-]+)-lcwgs_(L[0-9]+)_([12])\.fq\.gz ]]; then
        lot="${BASH_REMATCH[1]}"
        sample_num="${BASH_REMATCH[2]}"
        extraction="${BASH_REMATCH[3]}"
        index_tag="${BASH_REMATCH[4]}"
        lane="${BASH_REMATCH[5]}"   
        read_pair="${BASH_REMATCH[6]}"

        # Constructed name without hyphens or lane tags
        new_name="Pba${lot}${sample_num}_${extraction}_${index_tag}-${lane}_R${read_pair}.fq.gz"

        # Resolve full path to prevent broken links
        target_path="$(readlink -f "$f")"

        ln -sf "${target_path}" "data/symlinks/${new_name}"
    fi
done

# modern reads
for f in /archive/carpenterlab/pire/pire_pomacentrus_brachialis_lcwgs/2nd_sequencing_run/fq_raw/Pba-CVer_*.fq.gz; do
    [ -e "$f" ] || continue

    if [[ "$f" =~ Pba-([^-]+)_([0-9]+)-([^-]+)-([^-]+)-lcwgs_(L[0-9]+)_([12])\.fq\.gz ]]; then
        lot="${BASH_REMATCH[1]}"
        sample_num="${BASH_REMATCH[2]}"
        extraction="${BASH_REMATCH[3]}"
        index_tag="${BASH_REMATCH[4]}"
        lane="${BASH_REMATCH[5]}"   
        read_pair="${BASH_REMATCH[6]}"

        # Constructed name without hyphens or lane tags
        new_name="Pba${lot}${sample_num}_${extraction}_${index_tag}-${lane}_R${read_pair}.fq.gz"

        # Resolve full path to prevent broken links
        target_path="$(readlink -f "$f")"

        ln -sf "${target_path}" "data/symlinks/${new_name}"
    fi
done
```

Create `samplesheet.csv` from the symlinks using the 4th filename character (e.g, PbaAGal) to determine era:
```
bash
(echo "sample,era"; ls ./data/symlinks/*fq.gz | xargs -n1 basename | cut -d "_" -f1,2,3 | uniq | awk '{
    type = substr($0, 4, 1)
    if (type == "A") 
        print $0 ",historical"
    else if (type == "C") 
        print $0 ",modern"
    else 
        print $0 ",modern"
}') > ./inputfiles/samplesheet.csv
```

Update `main.nf` to use the new reference and point to the symlinks folder. Modified its `resolve_reads` function to look for `_1.fq.gz` and `_2.fq.gz`.

Run the pipeline:
```
tmux new -s pbatrimgen
cd /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/nf-trim-generode
module load container_env nextflow
bash # loads my local miniconda environment
nextflow run main.nf -profile wahab -resume
```

### Summary plots
![Amber mismatch](nf-trim-generode/results/summary_reports/amber_mismatch_frequencies.png)
![Mapdamage mismatch](nf-trim-generode/results/summary_reports/mapdamage_overlay.png)
![Amber read lengths](nf-trim-generode/results/summary_reports/amber_read_length_distribution.png)
![depth by contig](nf-trim-generode/results/summary_reports/depth_by_contig_histogram.png)
![depth by individual](nf-trim-generode/results/summary_reports/depth_by_individual_histogram.png)
![individual summaries](nf-trim-generode/results/summary_reports/individual_summary_metrics_boxplots.png)
![genome mask](nf-trim-generode/results/summary_reports/genome_masking_manhattan.png)

One of the contigs (JBMEBG010827366.1) has unusually high coverage (131x) in the modern samples. Contig JBMEBG010000037.1 has very low modern coverage and 0 historical coverage.

## nf-angsd-selection
### Set up and run
Copy over the base Nextflow files from a local copy (alternatively, could have cloned them from GitHub):
```
rsync -a /archive/carpenterlab/pire/mpinsky/nf-pipelines/nf-angsd-selection/ nf-angsd-selection/
cd nf-angsd-selection
```

Extract contigs from the reference:
```
awk '/^>/ {sub(/^>/, ""); print $1}' /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/data/GCA_049176895.1_ASM4917689v1_genomic_20kb.fna > inputfiles/contig_list.txt
```
Manually remove the contig with unusually high modern coverage (JBMEBG010827366.1) and the contig with very low/no coverage (JBMEBG010000037.1).

Make the samplesheet with a custom script:
```
bash scripts/make_samplesheet_from_bam.sh
```

Many modern individuals have low depth. Drop `min_ind_frac` to 0.5. Set to use the new reference and the repeat-masking from `nf-trim-generode`.

Run in:
```
tmux new -s pbaangsel
bash
cd /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/nf-angsd-selection
module load container_env nextflow/23.10.1
nextflow run main.nf -profile wahab -resume
```

### QA/QC plots
The site frequency spectra from the pipeline look good:

![sfs](nf-angsd-selection/results/fst/sfs_summary_all_datasets.png)

QC plots. Reference allele frequencies aren't obviously different between Albatross and modern samples. Strand bias is high for the modern samples. The heterozygosity vs. depth plot show low diversity in low-depth modern individuals, as expected from strand bias.
![qc plots](nf-angsd-selection/results/qc_bias/qc_bias_plots.png)
![het vs depth](nf-angsd-selection/results/qc_bias/ind_het_vs_depth.png)


### Selection
A couple dozen loci across the genome are flagged as being putatively under selection:
![chisq selection manhattan plot](nf-angsd-selection/results/selection/chisq_manhattan_PGal_final.png).

In total, 20 SNPs are excluded ([here](nf-angsd-selection/results/selection/iteration_summary.tsv)) and Ne = 792 [778, 806] ([here](nf-angsd-selection/results/selection/ne_bootstrap.tsv)).

This leaves (results [here](nf-angsd-selection/results/sites/site_counts.tsv)):
```
all_callable	3444890
all_snps	164425
selected_loci	20
callable_neutral	3444870
snps_neutral	164405
snps_pruned	74163
snps_pruned_neutral	74149
```


### Sliding window FST
Some regions have very high (0.6) divergence through time (from all SNPs):
![temporal fst sliding window](nf-angsd-selection/results/fst/PGal_all_callable_fst_manhattan.png)

Less but still highly diverged regions with the putatively neutral set of loci:
![neutral temporal fst sliding window](nf-angsd-selection/results/fst/PGal_callable_neutral_fst_manhattan.png)


Weighted FST is [0.0207](nf-angsd-selection/results/fst/PGal_callable_neutral_hist_vs_mod.global_fst.txt), which is very slightly lower thans all SNPs at [0.0209](nf-angsd-selection/results/fst/PGal_all_callable_hist_vs_mod.global_fst.txt).

### Structure
In the [PCA](nf-angsd-selection/results/PCAngsd/Pba.pcangsd.plot.png), pcangsd picked K=2, which means only the first PC is significant. Five individuals load strongly on PC1. These are putatively neutral, LD-pruned loci.

The [admixuture plot](nf-angsd-selection/results/PCAngsd/Pba.admixture.png) separates out AGal011, AGal013, AGal014, AGal016, AGal019, and Agal020.

### Diversity
Pi declined through time at putatively neutral loci (no LD pruning here):

![pi through time neutral](nf-angsd-selection/results/diversity/pi_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![pi through time all](nf-angsd-selection/results/diversity/pi_historic_vs_modern_PGal_all_callable.png)

tW declined through time at putatively neutral loci (no LD pruning here):

![tW through time neutral](nf-angsd-selection/results/diversity/tW_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![tW through time all](nf-angsd-selection/results/diversity/tW_historic_vs_modern_PGal_all_callable.png)

Tajima's D was negative and declined very slightly through time at putatively neutral loci (no LD pruning here):
![D through time neutral](nf-angsd-selection/results/diversity/tajima_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![D through time all](nf-angsd-selection/results/diversity/tajima_historic_vs_modern_PGal_all_callable.png)

## nf-angsd-selection without 6 outlier individuals
This was not used for the publication.

### Set up and run
Make a new samplesheet:
```
cp inputfiles/samplesheet.csv inputfiles/samplesheet_wout6.csv
```
Manually removed AGal011, AGal013, AGal014, AGal016, AGal019, Agal020 from `samplesheet_wout6.csv`. Now 72 instead of 78 individuals.

Run in:
```
tmux a -t pbaangsel
nextflow run main.nf \
  -profile wahab \
  -work-dir work_wout6 \
  --samplesheet /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/nf-angsd-selection/inputfiles/samplesheet_wout6.csv \
  --outdir /archive/carpenterlab/pire/mpinsky/pire_pomacentrus_brachialis_lcwgs_nf/nf-angsd-selection/results_wout6
```
(As a pre-flight test, append `-preview` to check that all is going to work as expected). Ran in 2.5 hrs.

### QA/QC plots
The site frequency spectra from the pipeline has odd spikes at ~0.2 and ~0.33:

![sfs](nf-angsd-selection/results_wout6/fst/sfs_summary_all_datasets.png)

QC plots. Reference allele frequencies aren't obviously different between Albatross and modern samples. Strand bias is strangely high for the modern samples. The heterozygosity vs. depth plot show low diversity in low-depth modern individuals, as expected from strand bias.
![qc plots](nf-angsd-selection/results_wout6/qc_bias/qc_bias_plots.png)
![het vs depth](nf-angsd-selection/results_wout6/qc_bias/ind_het_vs_depth.png)

### Selection
A couple dozen loci across the genome are flagged as being putatively under selection:
![chisq selection manhattan plot](nf-angsd-selection/results_wout6/selection/chisq_manhattan_PGal_final.png).

In total, 22 SNPs are excluded ([here](nf-angsd-selection/results_wout6/selection/iteration_summary.tsv)) and Ne = 790 [775, 804] ([here](nf-angsd-selection/results_wout6/selection/ne_bootstrap.tsv)).

This leaves (results [here](nf-angsd-selection/results_wout6/sites/site_counts.tsv)):
```
site_set	count
all_callable	3441151
all_snps	147416
selected_loci	22
callable_neutral	3441129
snps_neutral	147394
snps_pruned	64609
snps_pruned_neutral	64598
```


### Sliding window FST
Some regions have very high (0.6) divergence through time (from all SNPs):
![temporal fst sliding window](nf-angsd-selection/results_wout6/fst/PGal_all_callable_fst_manhattan.png)

Less but still highly diverged (0.3) regions with the putatively neutral set of loci:
![neutral temporal fst sliding window](nf-angsd-selection/results_wout6/fst/PGal_callable_neutral_fst_manhattan.png)


Weighted FST at callable neutral loci is [0.0215](nf-angsd-selection/results_wout6/fst/PGal_callable_neutral_hist_vs_mod.global_fst.txt), which is very slightly lower than all SNPs at [0.0217](nf-angsd-selection/results_wout6/fst/PGal_all_callable_hist_vs_mod.global_fst.txt).

### Structure
In the PCA, pcangsd picked K=2, which means only the first PC is significant. Individuals are spread along PC1 without strong groups. These are putatively neutral, LD-pruned loci:
![PCA](nf-angsd-selection/results_wout6/PCAngsd/Pba.pcangsd.plot.png)

The admixture plot separates out historical vs. modern weakly:
![admixture plot](nf-angsd-selection/results_wout6/PCAngsd/Pba.admixture.png)

### Diversity
Pi declined through time at putatively neutral loci (no LD pruning here):

![pi through time neutral](nf-angsd-selection/results_wout6/diversity/pi_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![pi through time all](nf-angsd-selection/results_wout6/diversity/pi_historic_vs_modern_PGal_all_callable.png)

Watterson's theta declined through time at putatively neutral loci (no LD pruning here):
![tW through time neutral](nf-angsd-selection/results_wout6/diversity/tW_historic_vs_modern_PGal_callable_neutral.png)

Same for all SNPs:
![tW through time all](nf-angsd-selection/results_wout6/diversity/tW_historic_vs_modern_PGal_all_callable.png)
