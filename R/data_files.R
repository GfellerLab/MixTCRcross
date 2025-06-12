# to prepare the files needed for MixTCRcross

library(Biostrings)
data(BLOSUM62)
HLA <- c("A3601", "B0801", "B1401", "B1402", "B3701", "C0401", "C0403", "C0501", "C0802", "H2DB", "H2DD", "H2DQ", "H2KB")
conserveSTART <- c(4, 6, 6, 6, 6, 4, 4, 4, 4, 6, 6, 6, 6)
conserveEND <- c(7, 8, 8, 8, 8, 7, 7, 7, 7, 8, 8, 8, 8)
special_HLA <- data.frame(HLA = HLA, conserveSTART = conserveSTART, conserveEND = conserveEND)
rownames(special_HLA) <-  special_HLA$HLA
save(special_HLA, file = "/Users/admin/PhD/TCR_analysis/TCR/MixTCRoss/data/special_HLA.rda")


HLA_seq <- read.table("/Users/admin/PhD/MHC/MHC1/data_classI_MHC_I_sequences.txt", sep = "\t", header = T)
HLA_seq$Sequence <- as.character(HLA_seq$Sequence)
rownames(HLA_seq) <- HLA_seq$Allele
# Extract 50–86 and 140–176, then concatenate
HLA_seq$TCR_determ <- mapply(function(seq) {
  part1 <- substr(seq, 50, 86)
  part2 <- substr(seq, 140, 176)
  paste0(part1, part2)
}, HLA_seq$Sequence)
save(HLA_seq, file = "/Users/admin/PhD/TCR_analysis/TCR/MixTCRoss/data/HLA_seq.rda")

ref <- AAString(HLA_seq$TCR_determ[HLA_seq$Allele == "A0201"])
HLA_seq$similarity <- sapply(HLA_seq$TCR_determ, function(seq) {
  aln <- pwalign::pairwiseAlignment(ref, AAString(seq), substitutionMatrix = BLOSUM62,
                           gapOpening = 0, gapExtension = 0, scoreOnly = TRUE)
  return(aln)
})


sub_sequences <- HLA_seq[HLA_seq$Allele %in% HLA, ]$TCR_determ
n <- length(sub_sequences)

# Initialize score matrix
score_mat <- matrix(0, n, n, dimnames = list(HLA_seq[HLA_seq$Allele %in% HLA, ]$Allele,HLA_seq[HLA_seq$Allele %in% HLA, ]$Allele))

# Fill matrix with pairwise similarity scores
for (i in 1:n) {
  for (j in 1:n) {
    score_mat[i, j] <- sub_sequences[i] != sub_sequences[j]
  }
}
