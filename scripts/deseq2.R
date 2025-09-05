library(optparse)
library(DESeq2)
library(data.table)

# Simple script for single sample (produces normalized counts). Extend for multi-sample DE.

option_list <- list(
  make_option("--counts", type="character", help="Comma-separated count files")
)
opt <- parse_args(OptionParser(option_list=option_list))

# Load counts (assuming featureCounts format)
count_files <- strsplit(opt$counts, ",")[[1]]
count_data <- list()
for (f in count_files) {
  sample <- basename(f)
  sample <- gsub(".counts.txt", "", sample)
  dt <- fread(f, skip=1)
  count_data[[sample]] <- dt[[7]]  # Count column
}
count_matrix <- do.call(cbind, count_data)
rownames(count_matrix) <- dt[[1]]  # Gene IDs

# Dummy coldata for single sample
coldata <- data.frame(condition=factor("control"), row.names=colnames(count_matrix))

# DESeq2
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = coldata, design = ~1)  # No design for single
dds <- DESeq(dds)
res <- results(dds)

# Normalized counts
norm_counts <- counts(dds, normalized=TRUE)
write.csv(norm_counts, "results/deseq2/normalized_counts.csv")

# Dummy results (no DE)
write.csv(res, "results/deseq2/deseq_results.csv")
