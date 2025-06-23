# to prepare the files needed for MixTCRcross

library(Biostrings)
data(BLOSUM62)
MHC <- c("B0801", "B1401", "B1402", "B3701", "C0401", "C0403", "C0501", "C0802", "H2-Db", "H2-Dd", "H2-Dq", "H2-Kb")
conserve <- c("3:4", "3:4", "3:4", "3:4","4:5","4:5","4:5","4:5", "3:4", "4", "3:4", "4")

special_MHC <- setNames(
  lapply(conserve, function(x) {
    parts <- strsplit(x, ",")[[1]]
    unlist(lapply(parts, function(r) eval(parse(text = r))))
  }),
  MHC
)
save(special_MHC, file = "/Users/admin/PhD/TCR_analysis/TCR/MixTCRoss/data/special_MHC.rda")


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
save(MHC_seq, file = "/Users/admin/PhD/TCR_analysis/TCR/MixTCRoss/data/MHC_seq.rda")

ref <- AAString(MHC_seq$TCR_determ[MHC_seq$Allele == "A0201"])
MHC_seq$similarity <- sapply(MHC_seq$TCR_determ, function(seq) {
  aln <- pwalign::pairwiseAlignment(ref, AAString(seq), substitutionMatrix = BLOSUM62,
                           gapOpening = 0, gapExtension = 0, scoreOnly = TRUE)
  return(aln)
})


sub_sequences <- MHC_seq[MHC_seq$Allele %in% MHC, ]$TCR_determ
n <- length(sub_sequences)

# Initialize score matrix
score_mat <- matrix(0, n, n, dimnames = list(MHC_seq[MHC_seq$Allele %in% MHC, ]$Allele,MHC_seq[MHC_seq$Allele %in% MHC, ]$Allele))

# Fill matrix with pairwise similarity scores
for (i in 1:n) {
  for (j in 1:n) {
    score_mat[i, j] <- sub_sequences[i] != sub_sequences[j]
  }
}
