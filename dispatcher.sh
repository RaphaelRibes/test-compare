#!/bin/bash

# ==============================================================================
# SBATCH SCRIPT POUR LANCER LE WORKFLOW SNAKEMAKE AVEC PIXI
# ==============================================================================

# --- Directives SLURM pour la tâche maîtresse ---
#SBATCH --job-name=snakemake_master      # Nom de la tâche
#SBATCH --output=logs/slurm/master-%j.out # Fichier de sortie standard
#SBATCH --error=logs/slurm/master-%j.err  # Fichier de sortie d'erreur

# --- Configuration Spécifique au Cluster ---
#SBATCH --partition=agap_long

# --- Initialisation de l'environnement ---
echo "======================================================"
echo "Job started on $(hostname) at $(date)"
echo "Job ID: $SLURM_JOB_ID"
echo "======================================================"

# Crée les répertoires de logs s'ils n'existent pas
mkdir -p logs/slurm

# --- Exécution du Workflow ---
# La magie opère ici :
# 1. `pixi run` active l'environnement défini dans pixi.toml.
# 2. `snakemake` est exécuté depuis cet environnement.
# 3. `--profile slurm/` indique à Snakemake d'utiliser notre configuration SLURM.
#    Snakemake lira le profil et soumettra toutes les règles comme des tâches SLURM séparées.

echo "Lancement du workflow Snakemake via Pixi..."

pixi run snakemake --profile slurm/

# --- Fin du script ---
exit_code=$?
echo "======================================================"
echo "Workflow terminé avec le code de sortie : $exit_code"
echo "Job finished at $(date)"
echo "======================================================"
exit $exit_code
