#!/bin/bash
# ============================================================
# Source     : scripts/branches/221104_Macs2_call_peaks_mouse.sh
# Analysis   : 01_preprocessing_QC
# Manuscript : Methods / QC - Peak calling (mouse)
# Note       : Species variant of 221104_Macs2_call_peaks.sh: N=366_mouse, -g mm, mm10.chrom.sizes.
# ============================================================
#SBATCH --time=12:00:00
#SBATCH -A zanglab
#SBATCH --mem=20GB
#SBATCH -p standard
#SBATCH -o 366_mouse_call_peak.log
#SBATCH -e 366_mouse_call_peak.log

module load gcc/7.1.0 openmpi/3.1.4 anaconda/2020.11-py3.8
source activate hz_env
module load gcc/9.2.0 bedtools/2.29.2

N=366_mouse
main=/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/ArchR_workspace/366_all_combined/fragment/macs_result/${N}/
cd ${main}

#use option BEDPE for cell ranger fragments https://github.com/stuart-lab/signac/issues/682
macs2 callpeak -f BEDPE --SPMR -g mm -B -q 0.01  --keep-dup 1 --nomodel --extsize 100 -t ../../${N}_fragment.bed -n ${N}_m2 --outdir ${main}peak
cd ${main}peak
mv ${N}_m2_treat_pileup.bdg ${N}_m2.bdg
bdg2bw ${N}_m2.bdg  /nv/vol190/zanglab/hz9fq/annotation/Mouse/mm10.chrom.sizes
