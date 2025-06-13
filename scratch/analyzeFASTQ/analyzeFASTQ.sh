#!/bin/bash
#SBATCH --job-name=single_fastq_analysis # Nom de base, sera personnalisé par le script de soumission
#SBATCH --partition=agap_bigmem
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=5 # Demande 10 CPUs pour cette analyse unique
#SBATCH --mem=50G          # Demande 10G RAM pour cette analyse unique
#SBATCH --output=%x-%j.out # Fichiers de sortie/erreur par défaut (nomjob-idjob.out/err)
#SBATCH --error=%x-%j.err  # Peuvent être redéfinis lors de la soumission

# Vérifier si le chemin du dossier a été fourni
if [ -z "$1" ]; then
    echo "Erreur : Chemin du dossier non fourni en argument."
    exit 1
fi

FOLDER_PATH="$1"
BASE_NAME=$(basename "$FOLDER_PATH")
ANALYSIS_DIR="$FOLDER_PATH/analysis" # Répertoire d'analyse dans le dossier cible

echo "Début de l'Analyse Complète (Jellyfish, GenomeScope, KAT) pour : $FOLDER_PATH"
echo "Job ID : $SLURM_JOB_ID"
echo "Exécution sur le nœud : $SLURMD_NODENAME"
echo "CPUs alloués : $SLURM_CPUS_PER_TASK"
echo "Mémoire allouée : $SLURM_MEM_PER_NODE Mo"

# --- Configuration de l'analyse ---
KMER_SIZE=21 # Taille des k-mers
PLOIDY=2     # Ploïdie attendue pour GenomeScope

# Chemin COMPLET et FIXE vers le fichier du génome haploïde de référence pour KAT comp
HAP_INPUT_PATH=/storage/replicated/cirad_users/USER/results/"$BASE_NAME"_results/02_final_assembly/hap1/"$BASE_NAME"_final_hap1.fasta.gz
# --- Fin des modifications utilisateur nécessaires ---

THREADS=$SLURM_CPUS_PER_TASK # Utilise les CPUs alloués par SLURM
INPUT_READS_PATTERN="$FOLDER_PATH/*.fastq.gz" # Pattern pour trouver les reads

# Définition des noms de fichiers et préfixes
JF_OUTPUT="${ANALYSIS_DIR}/${BASE_NAME}_k${KMER_SIZE}.jf"
HISTO_OUTPUT="${ANALYSIS_DIR}/${BASE_NAME}_k${KMER_SIZE}.histo"
LOG_FILE="${ANALYSIS_DIR}/${BASE_NAME}_k${KMER_SIZE}_analysis.log" # Journal général
GENOMESCOPE_OUT_DIR="${ANALYSIS_DIR}/genomescope_k${KMER_SIZE}" # Répertoire de sortie pour GenomeScope
KAT_COMP_PREFIX="${ANALYSIS_DIR}/${BASE_NAME}_k${KMER_SIZE}" # Préfixe pour les sorties KAT comp
KAT_MATRIX_INPUT="${KAT_COMP_PREFIX}-main.mx" # Fichier matrice attendu de KAT comp
KAT_PLOT_OUTPUT="${KAT_COMP_PREFIX}.katplot.png" # Fichier plot final de KAT plot
KAT_DATA_OUTPUT="${KAT_COMP_PREFIX}.katplot.tsv" # Fichier de données des courbes KAT
GENOMETOOLS_OUT_DIR="${ANALYSIS_DIR}/genometools" # Répertoire de sortie pour Genometools
GENOMESCOPE_IMAGE=docker://registry.forgemia.inra.fr/asm4pg/genomasm4pg/genomescope2.0 # Chemin vers l'image Singularity de GenomeScope
# --- Fin de la définition des noms ---

echo "--- Configuration ---"
echo "Taille des k-mers (k) : $KMER_SIZE"
echo "Ploïdie : $PLOIDY"
echo "Threads : $THREADS"
echo "Pattern des reads d'entrée : $INPUT_READS_PATTERN"
echo "Référence haploïde (KAT) : $HAP_INPUT_PATH"
echo "Sortie JF : $JF_OUTPUT"
echo "Sortie Histo : $HISTO_OUTPUT"
echo "Répertoire sortie GenomeScope : $GENOMESCOPE_OUT_DIR"
echo "Préfixe sortie KAT : $KAT_COMP_PREFIX"
echo "Sortie KAT Plot : $KAT_PLOT_OUTPUT"
echo "Sortie des données KAT Plot : $KAT_DATA_OUTPUT"
echo "Fichier Journal (Log) : $LOG_FILE"
echo "---------------------"

# Charger les modules nécessaires
echo "Chargement des modules..."
module purge
module load bioinfo-cirad
module load jellyfish/2.3.0
module load kat/2.4.2-conda
module load genometools/1.6.2
echo "Modules chargés."

# Créer les répertoires d'analyse nécessaires
mkdir -p "$ANALYSIS_DIR"
mkdir -p "$GENOMESCOPE_OUT_DIR" # Crée le répertoire spécifique pour GenomeScope
mkdir -p "$GENOMETOOLS_OUT_DIR" # Crée le répertoire spécifique pour Genometools

# --- Exécution des Analyses ---

# Initialiser/Nettoyer le fichier journal
echo "Journal d'analyse pour $BASE_NAME (k=$KMER_SIZE) - Job $SLURM_JOB_ID" > "$LOG_FILE"
date >> "$LOG_FILE"
echo "---" >> "$LOG_FILE"

# Vérifier l'existence des fichiers de reads d'entrée
shopt -s nullglob
input_files=($INPUT_READS_PATTERN)
shopt -u nullglob
if [ ${#input_files[@]} -eq 0 ]; then
    echo "Erreur : Aucun fichier d'entrée trouvé pour '$INPUT_READS_PATTERN'" | tee -a "$LOG_FILE"
    exit 1
fi
echo "Fichiers reads trouvés :" >> "$LOG_FILE";
printf "  %s\n" "${input_files[@]}" >> "$LOG_FILE"; echo "---" >> "$LOG_FILE"

# Vérifier l'existence du fichier de référence haploïde
if [ ! -f "$HAP_INPUT_PATH" ]; then
    echo "Erreur : Fichier de référence haploïde introuvable : '$HAP_INPUT_PATH'" | tee -a "$LOG_FILE"
    exit 1
fi


# 1. jellyfish count
run_jellyfish_count() {
    echo "$1" | tee -a "$LOG_FILE"
    jellyfish count -m "$KMER_SIZE" -s 100M -t "$THREADS" -o "$JF_OUTPUT" -C <(zcat "${input_files[@]}") >> "$LOG_FILE" 2>&1
    status=$?
    if [ $status -ne 0 ]; then
        echo "Erreur : jellyfish count a échoué (status $status)" | tee -a "$LOG_FILE"
        exit $status
    fi
    echo "jellyfish count terminé." | tee -a "$LOG_FILE"
}

if [[ "$2" == true ]]; then
    run_jellyfish_count "Forçage de la réexécution de jellyfish count (overwrite activé)..."
elif [[ -f "$JF_OUTPUT" ]]; then
    echo "Fichier JF '$JF_OUTPUT' existant, \`jellyfish count\` sauté." | tee -a "$LOG_FILE"
else
    run_jellyfish_count "Exécution de jellyfish count..."
fi


# 2. jellyfish histo
run_jellyfish_histo() {
    echo "$1" | tee -a "$LOG_FILE"
    jellyfish histo -h 1000000 -t "$THREADS" "$JF_OUTPUT" > "$HISTO_OUTPUT" 2>> "$LOG_FILE"
    status=$?
    if [ $status -ne 0 ]; then
        echo "Erreur : jellyfish histo a échoué (status $status)" | tee -a "$LOG_FILE"
        exit $status
    fi
    if [ ! -s "$HISTO_OUTPUT" ]; then
        echo "Erreur : Fichier histo '$HISTO_OUTPUT' non trouvé ou vide après jellyfish histo" | tee -a "$LOG_FILE"
        exit 1
    fi
    echo "jellyfish histo terminé." | tee -a "$LOG_FILE"
}

if [[ "$2" == true ]]; then
    run_jellyfish_histo "Forçage de la réexécution de jellyfish histo (overwrite activé)..."
elif [[ -f "$HISTO_OUTPUT" ]]; then
    echo "Fichier Histo '$HISTO_OUTPUT' existant, \`jellyfish histo\` sauté." | tee -a "$LOG_FILE"
else
    run_jellyfish_histo "Exécution de jellyfish histo..."
fi


# 3. genomescope
run_genomescope() {
    echo "$1" | tee -a "$LOG_FILE"
    singularity exec "$GENOMESCOPE_IMAGE" genomescope.R -k "$KMER_SIZE" -i "$HISTO_OUTPUT" -o "$GENOMESCOPE_OUT_DIR" -p "$PLOIDY" >> "$LOG_FILE" 2>&1
    status=$?
    if [ $status -ne 0 ]; then
        echo "Erreur : GenomeScope (Singularity) a échoué (status $status)" | tee -a "$LOG_FILE"
        exit $status
    fi
    echo "GenomeScope (Singularity) terminé." | tee -a "$LOG_FILE"
}

# Check for expected output (e.g., genomescope output directory or final plot file)
GENOMESCOPE_RESULT="$GENOMESCOPE_OUT_DIR"/model.txt  # Adjust based on actual expected output

if [[ "$2" == true ]]; then
    run_genomescope "Forçage de l'exécution de GenomeScope (overwrite activé)..."
elif [[ -f "$GENOMESCOPE_RESULT" ]]; then
    echo "Résultat GenomeScope '$GENOMESCOPE_RESULT' existant, exécution sautée." | tee -a "$LOG_FILE"
else
    run_genomescope "Exécution de GenomeScope (via Singularity)..."
fi


# 4. kat comp
run_kat_comp() {
    echo "$1" | tee -a "$LOG_FILE"
    kat comp -d -o "$KAT_COMP_PREFIX" -t "$THREADS" -m "$KMER_SIZE" --output_type png -v "$JF_OUTPUT" "$HAP_INPUT_PATH" >> "$LOG_FILE" 2>&1
    status=$?
    if [ $status -ne 0 ]; then
        echo "Erreur : kat comp a échoué (status $status)" | tee -a "$LOG_FILE"
        exit $status
    fi
    if [ ! -f "$KAT_MATRIX_INPUT" ]; then
        echo "Erreur : Fichier matrice KAT '$KAT_MATRIX_INPUT' non trouvé après kat comp" | tee -a "$LOG_FILE"
        exit 1
    fi
    echo "kat comp terminé." | tee -a "$LOG_FILE"
}

if [[ "$2" == true ]]; then
    run_kat_comp "Forçage de l'exécution de kat comp (overwrite activé)..."
elif [[ -f "$KAT_MATRIX_INPUT" ]]; then
    echo "Fichier matrice KAT '$KAT_MATRIX_INPUT' existant, \`kat comp\` sauté." | tee -a "$LOG_FILE"
else
    run_kat_comp "Exécution de kat comp..."
fi


# 5. kat plot spectra-cn
run_kat_plot() {
    echo "$1" | tee -a "$LOG_FILE"
    # Vérifier si l'option --dump est disponible pour kat plot spectra-cn
    if kat plot spectra-cn --help 2>&1 | grep --quiet "--dump"; then
        echo "L'option --dump est disponible pour kat plot spectra-cn. Exportation des données..." | tee -a "$LOG_FILE"
        kat plot spectra-cn -x 200 -o "$KAT_PLOT_OUTPUT" --dump "$KAT_DATA_OUTPUT" "$KAT_MATRIX_INPUT" >> "$LOG_FILE" 2>&1
    else
        echo "L'option --dump n'est pas disponible pour kat plot spectra-cn dans cette version." | tee -a "$LOG_FILE"
        echo "Pour récupérer les points des courbes, il faudra analyser le fichier '$HISTO_OUTPUT' en Python." | tee -a "$LOG_FILE"
        kat plot spectra-cn -x 200 -o "$KAT_PLOT_OUTPUT" "$KAT_MATRIX_INPUT" >> "$LOG_FILE" 2>&1
    fi
    status=$?
    if [ $status -ne 0 ]; then
        echo "Erreur : kat plot spectra-cn a échoué (status $status)" | tee -a "$LOG_FILE"
        exit $status
    fi
    if [ ! -f "$KAT_PLOT_OUTPUT" ]; then
        echo "Erreur : Fichier plot KAT '$KAT_PLOT_OUTPUT' non trouvé après kat plot" | tee -a "$LOG_FILE"
        exit 1
    fi
    echo "kat plot spectra-cn terminé." | tee -a "$LOG_FILE"
}

if [[ "$2" == true ]]; then
    run_kat_plot "Forçage de l'exécution de kat plot spectra-cn (overwrite activé)..."
elif [[ -f "$KAT_PLOT_OUTPUT" ]]; then
    echo "Fichier plot KAT '$KAT_PLOT_OUTPUT' existant, \`kat plot spectra-cn\` sauté." | tee -a "$LOG_FILE"
else
    run_kat_plot "Exécution de kat plot spectra-cn..."
fi


# 6. Genometools
run_genometools() {
    echo "$1" | tee -a "$LOG_FILE"
    for file in "${input_files[@]}"; do
        # Unzip the file if it's gzipped
        if [[ "$file" == *.gz ]]; then
            gunzip -c "$file" > "${file%.gz}"
            file="${file%.gz}"
        fi

        gt seqstat "${file}" > "${GENOMETOOLS_OUT_DIR}/seqstat_$(basename "${file}")".txt
        status=$?
        if [ $status -ne 0 ]; then
            echo "Erreur : genometools seqstat a échoué pour le fichier '${file}' (status $status)" | tee -a "$LOG_FILE"
        fi

        # Remove the unzipped file if it was gzipped
        if [[ "$file" == *.gz ]]; then
            rm "${file}"
        fi
    done
}

if [[ "$2" == true ]]; then
    run_genometools "Forçage de l'exécution de genometools seqstat (overwrite activé)..."
elif [[ -d "GENOMETOOLS_OUT_DIR" ]]; then
    echo "Répertoire Genometools 'GENOMETOOLS_OUT_DIR' existant, \`genometools seqstat\` sauté." | tee -a "$LOG_FILE"
else
    run_genometools "Exécution de genometools seqstat..."
fi

# Clear all the .fastq files in the analysis directory BUT NOT THE .fastq.gz files
find "$FOLDER_PATH" -type f -name "*.fastq" -delete
echo "Tous les fichiers .fastq non compressés ont été supprimés." | tee -a "$LOG_FILE"

# Final log block
echo "---" >> "$LOG_FILE"
date >> "$LOG_FILE"
echo "Analyse complète terminée avec succès pour $BASE_NAME." | tee -a "$LOG_FILE"

exit 0