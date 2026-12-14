## read in matrices

```R
#go to the 'filtered_feature_bc_matrix' directory
library(Matrix)
barcode.path <- "barcodes.tsv"
features.path <- "features.tsv"
matrix.path <- "matrix.mtx"
mat <- readMM(file = matrix.path)
feature.names = read.delim(features.path, 
                           header = FALSE,
                           stringsAsFactors = FALSE)
barcode.names = read.delim(barcode.path, 
                           header = FALSE,
                           stringsAsFactors = FALSE)
colnames(mat) = barcode.names$V1
rownames(mat) = feature.names$V1

```

## choose feature type

```R
#Gene Expression OR Peaks
#seurat asks for Gene Expression matrix
gene.names <- feature.names[which(feature.names$V3=="Gene Expression"),]
#label duplicate symbols with '.n' suffix
dupgenes <- names(table(gene.names$V2))[which(table(gene.names$V2)>=2)]
for(i in dupgenes){
    dupidx <- which(gene.names$V2 == i)
    for(j in 2:length(dupidx)){
        gene.names$V2[dupidx[j]] <- paste0(gene.names$V2[dupidx[j]],".",(j-1))
    }
}

mtx <- as.matrix(mat)
exp.mtx <- mtx[gene.names$V1,]
rownames(exp.mtx) <- gene.names$V2

```

## filter barcodes

```R
bc <- read.csv("barcodes_filtered_mm10.csv",header=F)
bc <- bc$V1

exp.mtx.f <- exp.mtx[,bc]

dim(exp.mtx.f)

write.table(exp.mtx.f, "expression_matrix_bcfiltered.txt", row.names=T,col.names=T,quote=F,sep='\t')

```

