# Snakefile for Heterozygosity Comparison
# Author: Gemini Bioinformatician
# Date: 2024

import os

# --- LOAD CONFIGURATION ---
configfile: "config.yaml"

# --- GLOBAL VARIABLES ---
REF_TYPES = ["A17", "asm"]
SAMPLES = list(config["samples"].keys())
OUTPUT_DIR = config["output_dir"]

# --- FINAL TARGET RULE (ALL) ---
# Defines all the final files the workflow should produce.
# This is the entry point of the workflow.
rule all:
    input:
        # Filtered VCF files for each reference
        expand(os.path.join(OUTPUT_DIR, "4_filtered_vcf/{ref_type}.het.filtered.vcf.gz"), ref_type=REF_TYPES),
        # Stats reports for each filtered VCF
        expand(os.path.join(OUTPUT_DIR, "5_stats/{ref_type}.het.filtered.stats.txt"), ref_type=REF_TYPES),
        # Stats plots
        expand(os.path.join(OUTPUT_DIR, "5_stats/{ref_type}.plots/"), ref_type=REF_TYPES),
        # Final comparison report
        os.path.join(OUTPUT_DIR, "6_comparison/final_summary.txt")

# --- WORKFLOW STEPS ---

# Step 1: Index reference genomes for BWA and Samtools
rule index_ref:
    input:
        fasta=lambda wildcards: config[f"ref_{wildcards.ref_type}"]
    output:
        # BWA needs several index files, we only track .amb
        bwa_idx=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta.amb"),
        # Samtools needs a .fai index
        fai_idx=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta.fai")
    params:
        # We copy the reference to the output dir to keep indices and reference together
        ref_out=lambda wildcards: os.path.join(OUTPUT_DIR, "0_ref_indices", f"{wildcards.ref_type}.fasta")
    log:
        os.path.join(OUTPUT_DIR, "logs/index_ref/{ref_type}.log")
    shell:
        """
        mkdir -p $(dirname {output.bwa_idx})
        cp {input.fasta} {params.ref_out}
        
        echo "Indexing for BWA..." > {log}
        bwa index {params.ref_out} 2>> {log}
        
        echo "Indexing for Samtools/Bcftools..." >> {log}
        samtools faidx {params.ref_out} 2>> {log}
        """

# Step 2: Align reads to references using BWA-MEM
rule map_reads:
    input:
        ref_fasta=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta"),
        ref_idx=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta.amb"),
        r1=lambda wildcards: config["samples"][wildcards.sample]["r1"],
        r2=lambda wildcards: config["samples"][wildcards.sample]["r2"]
    output:
        bam=temp(os.path.join(OUTPUT_DIR, "1_mapping/{ref_type}/{sample}.bam"))
    params:
        read_group=lambda wildcards: f"'@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}'"
    log:
        os.path.join(OUTPUT_DIR, "logs/map_reads/{ref_type}_{sample}.log")
    threads: 8
    shell:
        """
        bwa mem -t {threads} -R {params.read_group} {input.ref_fasta} {input.r1} {input.r2} 2> {log} | \
        samtools view -bS - > {output.bam}
        """

# Step 3: Sort and index the BAM file
rule sort_bam:
    input:
        bam=os.path.join(OUTPUT_DIR, "1_mapping/{ref_type}/{sample}.bam")
    output:
        sorted_bam=os.path.join(OUTPUT_DIR, "2_sorted_bam/{ref_type}/{sample}.sorted.bam"),
        bai=os.path.join(OUTPUT_DIR, "2_sorted_bam/{ref_type}/{sample}.sorted.bam.bai")
    log:
        os.path.join(OUTPUT_DIR, "logs/sort_bam/{ref_type}_{sample}.log")
    threads: 4
    shell:
        """
        samtools sort -@ {threads} -o {output.sorted_bam} {input.bam} 2> {log}
        samtools index {output.sorted_bam}
        """

# Step 4: Call variants using bcftools mpileup and call
rule call_variants:
    input:
        bam=os.path.join(OUTPUT_DIR, "2_sorted_bam/{ref_type}/{sample}.sorted.bam"),
        ref_fasta=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta"),
        ref_fai=os.path.join(OUTPUT_DIR, "0_ref_indices/{ref_type}.fasta.fai")
    output:
        vcf=os.path.join(OUTPUT_DIR, "3_raw_vcf/{ref_type}.raw.vcf.gz")
    log:
        os.path.join(OUTPUT_DIR, "logs/call_variants/{ref_type}.log")
    params:
        samples=','.join(SAMPLES) # Required for bcftools call -s
    shell:
        """
        bcftools mpileup -Ou -f {input.ref_fasta} {input.bam} 2> {log} | \
        bcftools call -mv -Oz -o {output.vcf} --samples {params.samples} 2>> {log}
        bcftools index -t {output.vcf} 2>> {log}
        """

# Step 5: Calculate Fis stats and filter for heterozygosity
rule filter_for_heterozygosity:
    input:
        vcf=os.path.join(OUTPUT_DIR, "3_raw_vcf/{ref_type}.raw.vcf.gz")
    output:
        vcf=os.path.join(OUTPUT_DIR, "4_filtered_vcf/{ref_type}.het.filtered.vcf.gz")
    params:
        filter_expr=config["het_filter_options"]
    log:
        os.path.join(OUTPUT_DIR, "logs/filter_vcf/{ref_type}.log")
    shell:
        """
        # 1. Calculate additional tags like Fis, MAF, etc.
        #    This is crucial for the filtering step.
        bcftools +fill-tags {input.vcf} -Oz -o {wildcards.ref_type}.tagged.vcf.gz -- -t all 2> {log}
        bcftools index -t {wildcards.ref_type}.tagged.vcf.gz

        # 2. Apply the specific filter for residual heterozygosity
        bcftools view -i '{params.filter_expr}' {wildcards.ref_type}.tagged.vcf.gz -Oz -o {output.vcf} 2>> {log}
        bcftools index -t {output.vcf}

        # Cleanup temporary tagged file
        rm {wildcards.ref_type}.tagged.vcf.gz*
        """

# Step 6: Calculate statistics on the filtered VCF
rule calculate_stats:
    input:
        vcf=os.path.join(OUTPUT_DIR, "4_filtered_vcf/{ref_type}.het.filtered.vcf.gz")
    output:
        stats=os.path.join(OUTPUT_DIR, "5_stats/{ref_type}.het.filtered.stats.txt")
    log:
        os.path.join(OUTPUT_DIR, "logs/calculate_stats/{ref_type}.log")
    shell:
        "bcftools stats {input.vcf} > {output.stats} 2> {log}"

# Step 7: Generate plots from the statistics files
rule plot_stats:
    input:
        stats=os.path.join(OUTPUT_DIR, "5_stats/{ref_type}.het.filtered.stats.txt")
    output:
        directory(os.path.join(OUTPUT_DIR, "5_stats/{ref_type}.plots/"))
    log:
        os.path.join(OUTPUT_DIR, "logs/plot_stats/{ref_type}.log")
    shell:
        "plot-vcfstats -p {output} {input.stats} > {log} 2>&1"

# Step 8: Final summary and comparison
rule summarize_results:
    input:
        stats_A17=os.path.join(OUTPUT_DIR, "5_stats/A17.het.filtered.stats.txt"),
        stats_asm=os.path.join(OUTPUT_DIR, "5_stats/asm.het.filtered.stats.txt")
    output:
        summary=os.path.join(OUTPUT_DIR, "6_comparison/final_summary.txt")
    run:
        # Using a `run` block to parse stats and write a clean summary
        summary_lines = ["# Résumé de la recherche d'hétérozygotie résiduelle"]
        summary_lines.append("#" * 50 + "\n")

        # Extract number of sites and heterozygosity rate from bcftools stats output
        for ref_type, stats_file in [("A17", input.stats_A17), ("Assemblage", input.stats_asm)]:
            n_sites = "N/A"
            het_rate = "N/A"
            try:
                with open(stats_file, 'r') as f:
                    for line in f:
                        if line.startswith("SN\t0\tnumber of records:"):
                            n_sites = int(line.strip().split("\t")[-1])
                        if line.startswith("SN\t0\tavg het:"):
                            het_rate = float(line.strip().split("\t")[-1])
            except FileNotFoundError:
                pass # Handle case where stats file might not be generated
            
            summary_lines.append(f"--- Résultats pour la référence : {ref_type} ---")
            summary_lines.append(f"Nombre de sites hétérozygotes résiduels trouvés : {n_sites}")
            summary_lines.append(f"Taux d'hétérozygotie moyen sur ces sites : {het_rate if isinstance(het_rate, str) else f'{het_rate:.4f}'}\n")

        with open(output.summary, 'w') as f:
            f.write("\n".join(summary_lines))
