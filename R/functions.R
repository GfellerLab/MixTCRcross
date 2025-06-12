#' Predict the cross-reactivity between two peptides
#'
#' This function predict the possibility of two peptides cross-reactive with each other
#'
#'
#' @param p1 a vector for peptide 1
#' @param p2 a vector for peptide 2, length = 1
#' @param MHC1 a vector for the MHC that binds to p1
#' @param MHC2 a vector for a MHC that binds to p2, length = 1
#' @param affinity1 the binding affinity (%rank) of p1 and MHC1 predicted by MixMHCpred or Prime
#' @param affinity2 the binding affinity (%rank) of p2 and MHC2 predicted by MixMHCpred or Prime
#' @export


check_one <- function(p1, MHC1, affinity1, p2, MHC2, affinity2){
  data(HLA_seq)
  data(special_HLA)
  MHC2 <- trimws(as.character(MHC2))
  # data(BLOSUM62)
  # MHC1_seq <- Biostrings::AAString(HLA_seq[MHC1, "TCR_determ"])
  # MHC2_seq <- Biostrings::AAString(HLA_seq[MHC2, "TCR_determ"])
  # 
  # score <- pwalign::pairwiseAlignment(MHC1_seq, MHC2_seq, substitutionMatrix = BLOSUM62,
  #                                     gapOpening = 0, gapExtension = 0, scoreOnly = TRUE)
  # print(score)
  # if (score < 415)
  if (HLA_seq[MHC1, "TCR_determ"] != HLA_seq[MHC2, "TCR_determ"]){
    return("0, MHCs are distinct")
  }else if (affinity1 > 1){
    return("0, p1 is predicted not to bind to MHC1")
  }else if (affinity2 > 1){
    return("0, p2 is predicted not to bind to MHC2")
  }else if (p1 == p2){
    return("2")
  }else if (any(c(MHC1, MHC2) %in% special_HLA$HLA)){
    str_p1 <- strsplit(p1, "")[[1]]
    str_p2 <- strsplit(p2, "")[[1]]
    diff_pos <- which(str_p1 != str_p2)
    if (any(diff_pos %in% special_HLA[MHC1, "conserveSTART"]:special_HLA[MHC1, "conserveEND"])){
      return("0")
    }else{
      return("2")
    }
      
  }else {
    str_p1 <- strsplit(p1, "")[[1]]
    str_p2 <- strsplit(p2, "")[[1]]
    diff_pos <- which(str_p1 != str_p2)
    if (any(diff_pos %in% c(3, 4, 5))){
      return("0")
    }else if (any(diff_pos == 6)){
      return("1")
    }else{
      return("2")
    }
    
  }
}
  
#' Predict the cross-reactivity between two peptides, or one p-MHC with a list of p-MHC
#'
#' This function predict the possibility of two peptides cross-reactive with each other
#'
#'
#' @param p1 a vector for peptide 1
#' @param p2 a vector for peptide 2, or serval peptides to compare with p1
#' @param MHC1 a vector for the MHC that binds to p1
#' @param MHC2 a vector for a MHC that binds to p2, or serval peptides MHCs that bind to the cooresponding p2. Be careful that the order of MHC2 matters
#' @param affinity1 the binding affinity (%rank) of p1 and MHC1 predicted by MixMHCpred or Prime
#' @param affinity2 the binding affinity (%rank) of p2 and MHC2 predicted by MixMHCpred or Prime
#' @param path_MixMHCpred path to MixMHCpred
#' @param path_Prime path to Prime
#' @export




CrossReactivity_epitope <- function(p1, MHC1, affinity1, p2, MHC2, affinity2){
  data(HLA_seq)
  data(special_HLA)
  p1 <- trimws(as.character(p1))
  MHC1 <- trimws(as.character(MHC1))
  if (length(p2) == 1 & length(MHC2) == 1){
    check_one(p1, MHC1, affinity1, p2, MHC2, affinity2)
  }else if (length(p2) != length(MHC2)){
    stop("The number of p2 and the number of MHC2 are different!")
  }else{
      results <- c()
      len_p2 <- length(p2)
      for (i in 1:len_p2){
        results <- c(results, check_one(p1, MHC1, affinity1, p2[i], MHC2[i], as.numeric(affinity2[i])))
      }
      bindings_output <- data.frame(p1 = rep(p1, len_p2), MHC1 = rep(MHC1, len_p2), affinity1 = rep(affinity1, len_p2), p2 = p2, MHC2 = MHC2, affinity2 = affinity2, cross_reactivity = results)
      return(bindings_output)
    }
}



#' Function to calculate the distance between two TCR repertoires
#'
#' This function calculates the distance between two TCR repertoires
#'
#' @param p1: TEMPOtrain model for the first model (i.e., log(P/Q))
#' @param p2: TEMPOtrain model for the second model
#' @param m1: MixTCRviz::build_stat model for the first model (P)
#' @param m2: MixTCRviz::build_stat model for the second model
#' @param weight: Decide whether to use a weighted Euclidean distance
#' @param features: List of features to be considered
#' @param chain: chains to be considered
#' @export

TCR_profile_distance <- function(p1, p2, m1, m2, weight=T, features="V+J+L_VJ", chain="AB"){
  
  
  feature.list <- strsplit(features,split="+", fixed=T)[[1]]
  features.supported <- c("V", "J", "L", "L_VJ")
  for(ft in feature.list){
    if(! ft %in% features.supported){
      stop(paste0("Feature not supported: ",ft))
    }
  }
  
  chain.supported <- c("A", "B", "AB")
  if(! chain %in% chain.supported){
    stop(paste0("Chain not supported: ",chain))
  }
  
  chain.list <- paste0("TR",strsplit(chain,split="")[[1]])
  
  # Check if some gene names appear in m1 or m2 and not in p1 or p2
  # To be consistent, the IMGT reference should be used in both cases, and all gene names should be present in p1 and p2
  diff1 <- setdiff(names(c(m1$countV$TRA, m1$countV$TRB, m1$countJ$TRA, m1$countJ$TRB)), names(c(p1$V$TRA, p1$V$TRB, p1$J$TRA, p1$J$TRB)))
  
  diff2 <- setdiff(names(c(m2$countV$TRA, m2$countV$TRB, m2$countJ$TRA, m2$countJ$TRB)), names(c(p2$V$TRA, p2$V$TRB, p2$J$TRA, p2$J$TRB)))
  
  if(length(diff1)>0){print("Genes absent from TEMPOtrain model p1:");print(diff1)}
  if(length(diff2)>0){print("Genes absent from TEMPOtrain model p2:");print(diff2)}
  
  
  d <- 0
  lg <- 0
  for(ft in feature.list){
    for(ch in chain.list){
      
      if(ft=="L_VJ"){
        ft2 <- "countL"
      } else {
        ft2 <- paste0("count",ft)
      }
      
      if(weight==T){
        #This is to make sure all categories are given a 0
        w1 <- setNames(rep(0, length(p1[[ft]][[ch]])), names(p1[[ft]][[ch]]))
        w2 <- setNames(rep(0, length(p2[[ft]][[ch]])), names(p2[[ft]][[ch]]))
        
        for(n in names(m1[[ft2]][[ch]])){
          w1[n] <- m1[[ft2]][[ch]][n]
        }
        for(n in names(m2[[ft2]][[ch]])){
          w2[n] <- m2[[ft2]][[ch]][n]
        }
        
        w <- (w1/sum(w1) + w2/sum(w2))/2
        
      } else {
        w <- setNames(rep(1, length(p1[[ft]][[ch]])), names(p1[[ft]][[ch]]))
      }
      
      d <- d+sum( w*((p1[[ft]][[ch]]-p2[[ft]][[ch]])**2) )
      lg <- lg+length(p1[[ft]][[ch]])
      
    }
  }
  
  d <- sqrt(d/lg) #This normalisation is not really needed, since it's fixed for a given choice of features (e.g., V+J+L)
  return(d)
  
}

#' Function to split the TRBV names if only one of the TCR_rep is sequenced by SeqTR
#'
#' This function split the TRBV names if only one of the TCR_rep is sequenced by SeqTR
#'
#' @param v genename
#' @export

split_gene_values <- function(v) {
  new_entries <- list()
  for (i in seq_along(v)) {
    gene_name <- names(v)[i]
    value <- v[i]
    if (grepl("/", gene_name)) {
      genes <- strsplit(gene_name, "/")[[1]]
      new_entries <- c(new_entries, setNames(rep(value / length(genes), length(genes)), genes))
    } else {
      new_entries <- c(new_entries, setNames(value, gene_name))
    }
  }
  unlist(new_entries)
}



#' Function to predict the cross-reactivity between two epitopes when the TCR repertoires are provided
#'
#' This function predicts the cross-reactivity between two epitopes when the TCR repertoires are provided
#'
#' @param TCR_rep1  a data.frame of TCR repertoire for the first epitope. Columns should ideally include 'TRAV','TRAJ','cdr3_TRA','TRBV','TRBJ','cdr3_TRB'
#' @param TCR_rep2  a data.frame of TCR repertoire for the second epitope
#' @param species the species of the TCRs, default = "HomoSapiens" or it can be "MusMusculus"
#' @param SeqTR The sequencing method, default = 0
#'    * 0, if SeqTR is not used in any of the TCR repertoires or BOTH TCR repertoires.
#'    * 1, if SeqTR method is used ONLY in TCR_rep1
#'    * 2, if SeqTR method is used ONLY in TCR_rep2
#' @export

TCR_CrossReactivity <- function(TCR_rep1, TCR_rep2, species, SeqTR = 0){
  p1 <- TEMPOtrain::TEMPOtrain(TCR_rep1, keep.incomplete.chain = F, write.predictor = F, species = species)
  m1 <- MixTCRviz::build_stat(TCR_rep1, species = species)
  p2 <- TEMPOtrain::TEMPOtrain(TCR_rep2, keep.incomplete.chain = F, write.predictor = F, species = species)
  m2 <- MixTCRviz::build_stat(TCR_rep2, species = species)
  if (SeqTR == 0){
    dist <- TCR_profile_distance(p1, p2, m1, m2)
  }else if (SeqTR == 1){
    # Modify only the TRB element in p1$V
    if ("TRB" %in% names(p1$V)) {
      trb_new <- split_gene_values(p1$V["TRB"])
      p1$V <- c(p1$V[names(p1$V) != "TRB"], trb_new)
    }
    
    # Modify only the TRB element in m1$countV
    if ("TRB" %in% names(m1$countV)) {
      trb_new <- split_gene_values(m1$countV["TRB"])
      m1$countV <- c(m1$countV[names(m1$countV) != "TRB"], trb_new)
    }
    dist <- TCR_profile_distance(p1, p2, m1, m2)
  }else if(SeqTR == 2){
    if ("TRB" %in% names(p2$V)) {
      trb_new <- split_gene_values(p2$V["TRB"])
      p2$V <- c(p2$V[names(p2$V) != "TRB"], trb_new)
    }
    if ("TRB" %in% names(m2$countV)) {
      trb_new <- split_gene_values(m2$countV["TRB"])
      m2$countV <- c(m2$countV[names(m2$countV) != "TRB"], trb_new)
    }
    dist <- TCR_profile_distance(p1, p2, m1, m2)
  }
  
}