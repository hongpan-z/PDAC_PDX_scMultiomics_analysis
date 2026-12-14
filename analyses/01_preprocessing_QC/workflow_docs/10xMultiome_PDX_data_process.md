## Reference: from 10X Genomics Support

> Cell Ranger ARC doesn't support multi-species references. 
>
>  Here is a possible unsupported workaround:
>  \1. Analyze the GEX portion with `cellranger` using mixed-species reference. The result will provide you assignment of  barcodes to each species. Here is more detail on how to run cellranger  with Multiome GEX data: [Can I analyze only the Gene Expression data from my single cell multiome experiment?](https://kb.10xgenomics.com/hc/en-us/articles/360059656912-Can-I-analyze-only-the-Gene-Expression-data-from-my-single-cell-multiome-experiment-?source=search)
>
>  \2. Analyze the Multiome GEX+ATAC data with `cellranger-arc` using one species reference. Then run `reanalyze` pipeline (https://support.10xgenomics.com/single-cell-multiome-atac-gex/software/pipelines/latest/using/reanalyze) by using the `--barcodes=CSV` parameter. You may need to filter the barcodes so that they are (1) identified as cells by `cellranger-arc` and (2) assigned as human barcodes from step 1. Otherwise, you might encounter an error.
>  \3. Repeat step 2, but using other species references and other species barcodes.



## Run Cellranger

This step uses transcriptomic data to assign barcodes to each species. 

First, download the mixed-species reference (GRch38 and mm10) from 10x web site.

Then, Run cellranger count on scRNA-seq data with flags `--include-introns` and `--chemistry=ARC-v1`. See [references](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/using/count#args).

```shell
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger_output
cellranger count --id=366M \
                 --transcriptome=/nv/vol190/zanglab/hz9fq/cellranger-ref/refdata-gex-GRCh38-and-mm10-2020-A \
                 --fastqs=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/fastq/gex/366M \
                 --sample=366M \
                 --expect-cells=8000 \
                 --include-introns \
                 --chemistry=ARC-v1 \
                 --localcores=32 \
                 --localmem=128 \
                 --jobmode=slurm
                                          
```

Recommend to run the code above in a SLURM script, with the following header:

```shell
#!/bin/bash
#SBATCH -N 2
#SBATCH --ntasks-per-node=16
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -p parallel
#SBATCH -A zanglab
#SBATCH -o cellranger.log
#SBATCH -e cellranger.log
#Run program
```

## Run Cellranger-arc with one genome reference

Analyze the Multiome GEX+ATAC data with `cellranger-arc` using one species reference. Run with normal parameters.

Construct a 3-column libraries CSV file that specifies the location of the ATAC and GEX FASTQ files associated with the sample.

```
fastqs,sample,library_type
/home/jdoe/runs/HNGEXSQXXX/outs/fastq_path,example,Gene Expression
/home/jdoe/runs/HNATACSQXX/outs/fastq_path,example,Chromatin Accessibility
```

| column         | description                                                  |
| -------------- | ------------------------------------------------------------ |
| `fastqs`       | A fully qualified path to the *directory* containing the demultiplexed FASTQ files for this sample. This field  does not accept comma-delimited paths. If you have multiple sets of  fastqs for this library, add an additional row, and use the use same `library_type` value. |
| `sample`       | [Sample name](https://support.illumina.com/help/BaseSpace_OLH_009008/Content/Source/Informatics/BS/NamingConvention_FASTQ-files-swBS.htm) assigned in the bcl2fastq sample sheet. |
| `library_type` | This field is case-sensitive and must exactly match `Chromatin Accessibility` for a Multiome ATAC library and `Gene Expression` for a Multiome GEX library. |

The CSV contains two rows, as the sequence data for GEX and ATAC likely came from different flow cells. The library_type is restricted to be either Gene Expression or Chromatin Accessibility.

Then, run cellranger-arc count. See [references](https://support.10xgenomics.com/single-cell-multiome-atac-gex/software/pipelines/latest/using/count#args).

```shell
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/
cellranger-arc count --id=366M_mm10 \
                     --reference=/nv/vol190/zanglab/hz9fq/cellranger-arc-ref/refdata-cellranger-arc-mm10-2020-A-2.0.0 \
                     --libraries=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/csv/366M_multiome_library.csv \
                     --localcores=32 \
                     --localmem=128 \
                     --jobmode=slurm
                                          
```

Recommend to run the code above in a SLURM script, with the following header:

```shell
#!/bin/bash
#SBATCH -N 2
#SBATCH --ntasks-per-node=16
#SBATCH --mem=128GB
#SBATCH -t 24:00:00
#SBATCH -p parallel
#SBATCH -A zanglab
#SBATCH -o cellranger-arc_366M_mm10.log
#SBATCH -e cellranger-arc_366M_mm10.log
#Run program
```

## Cellranger-arc reanalyze

After first round cellranger-arc, navigate to outs/filtered_feature_bc_matrix/. Decompress barcodes.tsv.gz using `gzip -d`. This file contains barcodes identified as cells by cellranger-arc

Then, go the output directory of Cellranger. Get barcodes uniquely mapped to one genome.

```R
library(rhdf5)
h5ls("molecule_info.h5")

barcode_info <- h5read("molecule_info.h5","/barcode_info")
barcodes <- h5read("molecule_info.h5","/barcodes")

barcode_info$genomes

#1st column is barcode id (0-based index)
#3rd column indicates genome the barcode assigned to
pf.mtx <- t(barcode_info$pass_filter)

tablesum <- table(pf.mtx[,1])
genome_uniq_id <- names(tablesum)[which(tablesum==1)]

genome_uniq_pf.mtx <- pf.mtx[which(pf.mtx[,1]%in%genome_uniq_id),]

GRCh38_uniq_barcodes <- barcodes[genome_uniq_pf.mtx[which(genome_uniq_pf.mtx[,3]==0),1]+1]
mm10_uniq_barcodes <- barcodes[genome_uniq_pf.mtx[which(genome_uniq_pf.mtx[,3]==1),1]+1]

length(GRCh38_uniq_barcodes)
length(mm10_uniq_barcodes)

write.table(GRCh38_uniq_barcodes,"GRCh38_uniq_barcodes.txt",quote=F,sep='\t',row.names=F,col.names=F)
write.table(mm10_uniq_barcodes,"mm10_uniq_barcodes.txt",quote=F,sep='\t',row.names=F,col.names=F)
```

Filter the barcodes from 1st round cellranger-arc by genome-unique barcodes.

```R
barcodes <- read.table("barcodes.tsv",header=F)
barcodes <- barcodes$V1

#directory of corresponding cellranger output
cellranger_dir="/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger_output/395P/outs/"
ref_uniq_barcodes <- read.table(paste0(cellranger_dir,"mm10_uniq_barcodes.txt"),header=F)
ref_uniq_barcodes <- ref_uniq_barcodes$V1
ref_uniq_barcodes <- paste0(ref_uniq_barcodes,"-1")

barcodes_f <- barcodes[which(barcodes%in%ref_uniq_barcodes)]

fsummary <- data.frame(multiomic_barcodes=length(barcodes),ref_unique_transcriptomic_barcodes=length(ref_uniq_barcodes), filtered_barcodes=length(barcodes_f))
fsummary

write.table(fsummary,"barcodes_filtering_summary.txt",sep="\t",quote=F,row.names=F)
write.table(barcodes_f,"barcodes_filtered_mm10.csv",sep=",",quote=F,row.names=F,col.names=F)

```

Downstream analysis could be done using filtered barcodes here.

Next, run cellranger-arc reanalyze.

```shell
cd /scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output_reanalyze

cellranger-arc reanalyze --id=366M_mm10 \
                         --reference=/nv/vol190/zanglab/hz9fq/cellranger-arc-ref/refdata-cellranger-arc-mm10-2020-A-2.0.0 \
                         --matrix=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix.h5 \
                         --atac-fragments=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/atac_fragments.tsv.gz \
                         --barcodes=/scratch/hz9fq/PDX_project/mouse_PDX_multiome/cellranger-arc_output/366M_mm10/outs/filtered_feature_bc_matrix/barcodes_filtered_mm10.csv \
                         --localcores=32 \
                         --localmem=128 \
                         --jobmode=slurm
```





