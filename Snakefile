# Snakefile for VCF Comparison and Heterozygosity Analysis
# This workflow starts from existing VCF files.
# Author: Gemini Bioinformatician

import os

# --- LOAD CONFIGURATION ---
configfile: "config.yaml"

# --- GLOBAL VARIABLES ---
REF_TYPES = ["A17", "asm"]
OUTPUT_DIR = config["output_dir"]

# --- FINAL TARGET RULE (ALL) ---
# Defines all the final files the workflow should produce.
rule all:
    input:
        # Intersection results
        os.path.join(OUTPUT_DIR,"2_intersection"),
        # Stats reports for each filtered VCF
        expand(os.path.join(OUTPUT_DIR,"3_stats/{ref_type}.het.filtered.stats.txt"),ref_type=REF_TYPES),
        # Final comparison report
        os.path.join(OUTPUT_DIR,"4_summary/final_comparison_report.txt")

# --- WORKFLOW STEPS ---

# Step 1: Index reference genomes (needed for normalization)
rule index_ref:
    input:
        fasta=lambda wildcards: config[f"ref_{wildcards.ref_type}"]
    output:
        fai_idx=os.path.join(OUTPUT_DIR,"0_ref_indices/{ref_type}.fasta.fai")
    params:
        ref_out=lambda wildcards: os.path.join(OUTPUT_DIR,"0_ref_indices",f"{wildcards.ref_type}.fasta")
    log:
        os.path.join(OUTPUT_DIR,"logs/index_ref/{ref_type}.log")
    shell:
        """
        mkdir -p $(dirname {output.fai_idx})
        cp {input.fasta} {params.ref_out}
        samtools faidx {params.ref_out} > {log} 2>&1
        """

# Step 2: Normalize, filter for heterozygosity, and calculate stats
rule process_vcf:
    input:
        vcf=lambda wildcards: config[f"vcf_{wildcards.ref_type}"],
        ref_fasta=os.path.join(OUTPUT_DIR,"0_ref_indices/{ref_type}.fasta"),
        ref_fai=os.path.join(OUTPUT_DIR,"0_ref_indices/{ref_type}.fasta.fai")
    output:
        filtered_vcf=os.path.join(OUTPUT_DIR,"1_filtered_vcf/{ref_type}.het.filtered.vcf.gz"),
        stats=os.path.join(OUTPUT_DIR,"3_stats/{ref_type}.het.filtered.stats.txt")
    params:
        filter_expr=config["het_filter_options"]
    log:
        os.path.join(OUTPUT_DIR,"logs/process_vcf/{ref_type}.log")
    shell:
        """
        # 1. Normalize VCF (split multiallelics, left-align indels)
        bcftools norm -m - -f {input.ref_fasta} {input.vcf} -Oz -o {wildcards.ref_type}.norm.vcf.gz 2> {log}
        bcftools index -t {wildcards.ref_type}.norm.vcf.gz

        # 2. Add statistics tags (like Fis, MAF) needed for filtering
        bcftools +fill-tags {wildcards.ref_type}.norm.vcf.gz -Oz -o {wildcards.ref_type}.tagged.vcf.gz -- -t all 2>> {log}
        bcftools index -t {wildcards.ref_type}.tagged.vcf.gz

        # 3. Apply the specific filter for residual heterozygosity
        bcftools view -i '{params.filter_expr}' {wildcards.ref_type}.tagged.vcf.gz -Oz -o {output.filtered_vcf} 2>> {log}
        bcftools index -t {output.filtered_vcf}

        # 4. Calculate stats on the final filtered file
        bcftools stats {output.filtered_vcf} > {output.stats} 2>> {log}

        # Cleanup temporary files
        rm {wildcards.ref_type}.norm.vcf.gz* {wildcards.ref_type}.tagged.vcf.gz*
        """

# Step 3: Intersect the two filtered VCF files
rule intersect_vcfs:
    input:
        vcf_A17=os.path.join(OUTPUT_DIR,"1_filtered_vcf/A17.het.filtered.vcf.gz"),
        vcf_asm=os.path.join(OUTPUT_DIR,"1_filtered_vcf/asm.het.filtered.vcf.gz")
    output:
        # A directory to mark completion of the intersection
        directory(os.path.join(OUTPUT_DIR,"2_intersection"))
    log:
        os.path.join(OUTPUT_DIR,"logs/intersect_vcfs.log")
    shell:
        """
        bcftools isec -p {output} -Oz {input.vcf_A17} {input.vcf_asm} > {log} 2>&1
        # The -p option creates the output directory and populates it with:
        # 0000.vcf.gz (unique to A17), 0001.vcf.gz (unique to asm),
        # 0002.vcf.gz (shared), 0003.vcf.gz (shared)
        """

# Step 4: Final summary and comparison
rule summarize_results:
    input:
        isec_dir=os.path.join(OUTPUT_DIR,"2_intersection"),
        stats_A17=os.path.join(OUTPUT_DIR,"3_stats/A17.het.filtered.stats.txt"),
        stats_asm=os.path.join(OUTPUT_DIR,"3_stats/asm.het.filtered.stats.txt")
    output:
        summary=os.path.join(OUTPUT_DIR,"4_summary/final_comparison_report.txt")
    run:
        # Using a `run` block to parse stats and write a clean summary
        summary_lines = ["# RAPPORT DE COMPARAISON - HÉTÉROZYGOTIE RÉSIDUELLE"]
        summary_lines.append("#" * 60 + "\n")

        # --- Section 1: Intersection Results ---
        summary_lines.append("--- 1. Concordance des Sites Hétérozygotes ---")
        try:
            # Count variants in each intersection file
            unique_a17 = int(os.popen(f"bcftools view -H {input.isec_dir}/0000.vcf.gz | wc -l").read().strip())
            unique_asm = int(os.popen(f"bcftools view -H {input.isec_dir}/0001.vcf.gz | wc -l").read().strip())
            shared = int(os.popen(f"bcftools view -H {input.isec_dir}/0002.vcf.gz | wc -l").read().strip())
            total = unique_a17 + unique_asm + shared

            summary_lines.append(f"Sites uniques à la référence A17 : {unique_a17}")
            summary_lines.append(f"Sites uniques à votre assemblage : {unique_asm}")
            summary_lines.append(f"Sites partagés (trouvés aux mêmes positions) : {shared}")
            if total > 0:
                concordance = (shared / (unique_a17 + shared)) * 100
                summary_lines.append(f"Taux de concordance (partagés / total A17) : {concordance:.2f}%\n")
        except Exception as e:
            summary_lines.append(f"Erreur lors de l'analyse de l'intersection : {e}\n")

        # --- Section 2: Statistics Summary ---
        summary_lines.append("--- 2. Métriques par Analyse ---")
        for ref_name, stats_file in [("Référence A17", input.stats_A17), ("Votre Assemblage", input.stats_asm)]:
            n_sites, het_rate, tstv = "N/A", "N/A", "N/A"
            try:
                with open(stats_file,'r') as f:
                    for line in f:
                        if line.startswith("SN\t0\tnumber of records:"):
                            n_sites = int(line.strip().split("\t")[-1])
                        if line.startswith("SN\t0\tavg het:"):
                            het_rate = float(line.strip().split("\t")[-1])
                        if line.startswith("TSTV"):
                            tstv = float(line.strip().split("\t")[-1])
            except FileNotFoundError:
                pass

            summary_lines.append(f"Analyse : {ref_name}")
            summary_lines.append(f"  - Nombre total de sites hétérozygotes trouvés : {n_sites}")
            summary_lines.append(f"  - Taux d'hétérozygotie moyen (avg het) : {het_rate if isinstance(het_rate,str) else f'{het_rate:.4f}'}")
            summary_lines.append(f"  - Ratio Transitions/Transversions (Ti/Tv) : {tstv}\n")

        with open(output.summary,'w') as f:
            f.write("\n".join(summary_lines))
