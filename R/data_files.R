# to prepare the files needed for MixTCRcross


MHC <- c("B0801", "B1401", "B1402", "B3701", "C0401", "C0403", "C0501", "C0802", "H2-Db", "H2-Dd", "H2-Dq", "H2-Kb")
conserve <- c("3:4", "3:4", "3:4", "3:4","4:5","4:5","4:5","4:5", "3:4", "4", "3:4", "4")

special_MHC <- setNames(
  lapply(conserve, function(x) {
    parts <- strsplit(x, ",")[[1]]
    unlist(lapply(parts, function(r) eval(parse(text = r))))
  }),
  MHC
)
save(special_MHC, file = "/Users/admin/PhD/TCR_github/MixTCRcross/data/special_MHC.rda")


MHC_seq <- read.table("/Users/admin/PhD/MHC/MHC1/data_classI_MHC_I_sequences.txt", sep = "\t", header = T)
MHC_seq$Sequence <- as.character(MHC_seq$Sequence)
rownames(MHC_seq) <- MHC_seq$Allele
# Extract 50–86 and 140–176, then concatenate
MHC_seq$TCR_determ <- mapply(function(seq) {
  part1 <- substr(seq, 43, 43)
  part1 <- substr(seq, 62, 76)
  part2 <- substr(seq, 146, 163)
  paste0(part1, part2)
}, MHC_seq$Sequence)
save(MHC_seq, file = "/Users/admin/PhD/TCR_github/MixTCRcross/data/MHC_seq.rda")
# 
# ref <- AAString(MHC_seq$TCR_determ[MHC_seq$Allele == "A0201"])
# MHC_seq$similarity <- sapply(MHC_seq$TCR_determ, function(seq) {
#   aln <- pwalign::pairwiseAlignment(ref, AAString(seq), substitutionMatrix = BLOSUM62,
#                            gapOpening = 0, gapExtension = 0, scoreOnly = TRUE)
#   return(aln)
# })
# 
# 
# sub_sequences <- MHC_seq[MHC_seq$Allele %in% MHC, ]$TCR_determ
# n <- length(sub_sequences)
# 
# # Initialize score matrix
# score_mat <- matrix(0, n, n, dimnames = list(MHC_seq[MHC_seq$Allele %in% MHC, ]$Allele,MHC_seq[MHC_seq$Allele %in% MHC, ]$Allele))
# 
# # Fill matrix with pairwise similarity scores
# for (i in 1:n) {
#   for (j in 1:n) {
#     score_mat[i, j] <- sub_sequences[i] != sub_sequences[j]
#   }
# }
# 
# # chop the human proteinome to 9 mers and see the 3-5 conserved sequences
# 
# human.protein <- readAAStringSet("/Users/admin/PhD/MHC/UP000005640_9606.fasta")
# seqs <- as.character(human.protein)
# standard_AA <- c('A','C','D','E','F','G','H','I','K','L',
#                  'M','N','P','Q','R','S','T','V','W','Y')
# 
# extract_valid_9mers <- function(sequence) {
#   n <- nchar(sequence)
#   if (n < 9) return(character(0))
#   mers <- sapply(1:(n - 8), function(i) substr(sequence, i, i + 8))
#   mers[sapply(mers, function(mer) all(strsplit(mer, "")[[1]] %in% standard_AA))]
# }
# 
# all_valid_9mers <- unlist(lapply(as.character(human.protein), extract_valid_9mers), use.names = FALSE)
# writeLines(all_valid_9mers, "/Users/admin/PhD/MHC/valid_9mers.txt")
# 
# pos_3_5 <- substr(all_valid_9mers, 3, 5)
# df_9mer_anno <- data.frame(pos_3_5 = pos_3_5, `9mer` = all_valid_9mers, stringsAsFactors = FALSE)
# # Get unique combinations and their frequencies
# # table_3_5 <- table(pos_3_5)
# 
# library(ggplot2)
# 
# # If not already done:
# df_counts <- as.data.frame(table(pos_3_5))
# colnames(df_counts) <- c("pos_3_5", "Count")
# 
# # Plot histogram of frequencies
# ggplot(df_counts, aes(x = Count)) +
#   geom_histogram(binwidth = 1, color = "black", fill = "steelblue") +
#   theme_minimal() +
#   labs(title = "Distribution of pos_3_5 Motif Counts",
#        x = "Count of 9-mers per motif",
#        y = "Number of motifs")
# 
