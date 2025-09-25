#' MHC Amino Acid Sequences
#'
#' The sequences of MHCs that has a close contact with TCRs. Including position 64,67,68,71,72,74,75,145,148,149,150,153,154,157. (The exact number could differ depends on the MHC sequences used.)
#'
#'
#' @format A matrix with standard MHC names and the conserved positions for keeping the cross-reactivity.
#' @usage data(MHC_seq)

"MHC_seq"


#' Special MHC list
#'
#' The list of MHCs that have a different binding core.
#'
#' @format A matrix with special MHC names and their binding cores.
#' @usage data(special_MHC)
"special_MHC"

#' Test dataset1
#'
#' A test dataset p2-MHC2-affinity2
#'
#' @format A matrix with a list of peptides, the MHCs and binding affinities.
#' @usage data(test_data)
"test_data"

#' Test dataset2
#'
#' A test dataset with a list of p2
#'
#' @format A matrix with a list of peptides.
#' @usage data(test_9mer_seq)
"test_9mer_seq"

#' Test dataset3
#'
#' A test dataset comes from the output of MixMHCpred
#'
#' @format A matrix with a list of peptides "Peptide", "Score_bestAllele", "BestAllele", "X.Rank_bestAllele", "Score_A0201", "X.Rank_A0201".
#' @usage data(output_MixMHCpred)
"output_MixMHCpred"