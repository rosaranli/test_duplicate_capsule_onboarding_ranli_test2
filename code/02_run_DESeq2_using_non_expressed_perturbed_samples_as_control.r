Sys.time()

args = commandArgs(trailingOnly=TRUE)

start=as.numeric(args[1]) #start index
end=as.numeric(args[2]) #end index max 4341

suppressPackageStartupMessages({
    library(aws.s3)
    library(arrow) 
    library(DESeq2)
})

corrected=as.data.frame(read_parquet('s3://ochrebio-atlas2/data/atlas2_combat_seq/transformed_matrices/combat_seq_corrected_batch_plate_id_annotation_Well_filtered_counts.parquet'))
meta=as.data.frame(read_parquet('s3://ochrebio-atlas2/data/atlas2_combat_seq/transformed_matrices/meta.parquet'))

raw=as.data.frame(read_parquet("s3://ochrebio-dat/raw_data/WP1/atlas2_raw_data/filtered_Rm_pilots_combinedPertubations_singleReplicate_rep3_Map_geneID_Flag_additional_siRNA_raw_counts.parquet"))

rownames(raw)=raw$gene_id
raw=raw[,-ncol(raw)]

#remove the additional siRNA from metadata
meta=meta[meta$if_additional_siRNA=="No",]
perturbed_ids=unique(meta[meta$perturbation_id!="NTC","perturbation_id"])

rownames(corrected)=corrected$gene_id
corrected=corrected[,-ncol(corrected)]

corrected=corrected[meta$sample_id]
raw=raw[meta$sample_id]

raw_NTC=raw[meta[meta$perturbation_id=="NTC",]$sample_id]
raw_NTC_perturbation_target=raw_NTC[rownames(raw_NTC) %in% meta$perturbation_id,]

#grep the gene if all NTC have 0 counts
if_all0=apply(raw_NTC_perturbation_target,1,function(x){all(x==0)})
psudo_NTC<-rownames(raw_NTC_perturbation_target)[if_all0]

#write a function to run DESeq2
getDESeqDiff<-function(countMat,condition,test="Wald"){
#filter the genes
ntc_samples <- countMat[, condition == "psudo_NTC"]
other_samples <- countMat[, condition != "psudo_NTC"]
ntc_criteria <- rowSums(ntc_samples >= 3) >= 3
# Criteria 2: At least 2 'other' samples have counts >= 3
other_criteria <- rowSums(other_samples >= 3) >= 2
# Step 3: Select genes that meet either of the two criteria
selected_genes <- ntc_criteria | other_criteria
# Filter the count matrix to include only the selected genes
countMat <- countMat[selected_genes, ]    
colData = data.frame(condition = condition)
dds <- DESeqDataSetFromMatrix(countMat, colData,formula(~condition))
dds <- DESeq(dds,test=test,full=model.matrix(~condition, data = colData),parallel=TRUE)
#normalized_counts_dds = counts(dds, normalized=TRUE )
#colnames(normalized_counts_dds) <- colnames(countMat)
#rownames(normalized_counts_dds) <- rownames(countMat)
res <- results(dds,parallel=TRUE)
as.data.frame(res)
#res=cbind(normalized_counts_dds[,1:length(condition)],res)
#mat = matrix(NA, ncol=length(condition)+3, nrow=nrow(countMat))
#mat[,1:length(condition)] = normalized_counts_dds[,1:length(condition)]
#mat[,length(condition)+1] = res$log2FoldChange
#mat[,length(condition)+2] = res$pvalue
#mat[,length(condition)+3] = res$padj
#colnames(mat) <- c(colnames(countMat),"foldchange", "P_Value","Adjusted_P_Value")
#row.names(mat)<-row.names(res)
#mat = na.omit(mat)
#as.data.frame(mat)
}

perturbed_ids=perturbed_ids[!perturbed_ids %in% psudo_NTC ]

Sys.time()
deseq_results=list()
index_NTC=which(meta$perturbation_id %in% psudo_NTC)
#for(i in 1:length(perturbed_ids)){
for(i in start:end){
    if(i %%  100==0)print(i)
    perturbation_id=perturbed_ids[i]
    index_perturb=which(meta$perturbation_id==perturbation_id)
    index_total=c(index_NTC,index_perturb)
    group=factor(c(rep("psudo_NTC",length(index_NTC)),meta$perturbation_id[index_perturb]),levels=c("psudo_NTC",perturbation_id))
    result=suppressMessages(getDESeqDiff(corrected[,index_total],condition=group))
    deseq_results[[perturbation_id]]=result
}

outfile=paste0("/ochrebio-atlas2/data/atlas2_combat_seq/DESeq2_results/atlas2_combat_seq_corrected_batch_plate_id_annotation_Well_DESeq2_3UMI_2perturbation_or_3control_using_non_expressed_perturbed_samples_as_control_",start,"_",end,".rds")

s3saveRDS(deseq_results, outfile,multipart = TRUE)
Sys.time()