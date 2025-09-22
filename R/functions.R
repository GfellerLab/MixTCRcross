#' Standardize the input MHC
#'
#' This function standardize the input MHC to the format that used in MixMHCpred
#'
#'
#' @param MHC a vector for MHC
#' @export


standardize_MHC_classI <- function(MHC) {
  MHC <- toupper(gsub("[\\*:_\\s\\.-]", "", MHC))  # Remove separators and unify casing
  
  # --- Mouse MHC Class I ---
  mouse_patterns <- list(
    "^H?2?K([A-Z])$" = function(m) paste0("H2-K", tolower(m[2])),
    "^H?2?D([A-Z])$" = function(m) paste0("H2-D", tolower(m[2])),
    "^H?2?L([A-Z])$" = function(m) paste0("H2-L", tolower(m[2]))
  )
  for (pattern in names(mouse_patterns)) {
    if (grepl(pattern, MHC)) {
      m <- regmatches(MHC, regexec(pattern, MHC))[[1]]
      return(mouse_patterns[[pattern]](m))
    }
  }
  
  # --- Human HLA Class I ---
  MHC <- gsub("^HLA", "", MHC)  # Remove leading HLA if present
  
  # Now MHC should look like: A0201 or A*02:01 with no symbols left
  if (grepl("^[ABC][0-9]{4}$", MHC)) return(MHC)
  if (grepl("^[ABC][0-9]{2}[0-9]{2}$", MHC)) return(MHC)
  
  # Try to eMHCtract from HLAA0201 or HLAA02:01
  if (grepl("^HLAA[0-9]{4}$", MHC)) return(sub("^HLAA", "A", MHC))
  if (grepl("^HLAB[0-9]{4}$", MHC)) return(sub("^HLAB", "B", MHC))
  if (grepl("^HLAC[0-9]{4}$", MHC)) return(sub("^HLAC", "C", MHC))
  
  return(MHC)  # Return unmodified if nothing matched
}

#' check the input peptides
#'
#' This function check whether the input MHC is valid in the list or not
#'
#'
#' @param p a vector for MHC
#' @export

check_ppt <- function(p){
  AA <- c('A','C','D','E','F','G','H','I','K','L','M','N','P','Q','R','S','T','V','W','Y')
  p <- trimws(as.character(p))
  residues <- strsplit(p, "")[[1]]
  invalid_AA <- residues[!residues %in% AA]
  return(c(length(residues), invalid_AA))
}


#' Global variables for NSE
#'
#' These objects are declared to silence R CMD check notes.
#'
#' @name globals
#' @keywords internal
#' 
utils::globalVariables(c("MHC_seq", "special_MHC"))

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

  MHC2 <- standardize_MHC_classI(MHC2)
  
  if (!MHC2 %in% MHC_seq$Allele){
    stop(paste0("Please make sure you have the correct name for this allele: ", MHC2))
    }
  check_p2 <- check_ppt(p2)
  if(length(check_p2) > 1){
    stop(paste0("Invalid amino acid detected: ", check_p2[2:length(check_p2)]))
  }
  if (!(check_p2[1] == 9)){
    stop(paste0("Only 9 mers are allowed now, we are still working on other lengths."))
  }else{
    if (sum(strsplit(MHC_seq[MHC1, "TCR_determ"], "")[[1]] != strsplit(MHC_seq[MHC2, "TCR_determ"], "")[[1]]) > 1){
      return(c(0, "Low"))
    }else if (affinity2 > 2){
      return(c(0, "Low"))
    }else if (p1 == p2){
      return(c(2-(log10(affinity2)-log10(1e-6))/(log10(100)-log10(1e-6)) + 1, "p2 is the same as p1!"))
    }else {
      if (affinity1 > 2){
        warning(paste0(p1, " is a weak binder of ", MHC1))
      }
      str_p1 <- strsplit(p1, "")[[1]]
      str_p2 <- strsplit(p2, "")[[1]]
      diff_pos <- which(suppressWarnings(str_p1 != str_p2))
      if (any(c(MHC1, MHC2) %in% names(special_MHC))){
        if (any(diff_pos %in% special_MHC[[MHC2]])){
          return(c(0, "Low"))
        }
      }else {
        if (any(diff_pos %in% c(3, 4, 5))){
          return(c(0, "Low"))
        }
      }
      if (any(diff_pos %in% c(6, 7))){
        return(c(1-(log10(affinity2)-log10(1e-6))/(log10(100)-log10(1e-6)) + 1, "Medium"))
      }else{
        return(c(2-(log10(affinity2)-log10(1e-6))/(log10(100)-log10(1e-6)) + 1, "High"))
      }
    }
  }
}

#' Check the dependencies for MixMHCpred
#'
#' This function is to get user prepared for running MixMHCpred. The function uses the default environment in R or the last environment the user activited, check the dependencies of running MixMHCpred, and install the missing ones.
#' @param deps parameter to check the dependencies of MixMHCpred.
#' @export

install_missing_default_python_deps <- function(deps = FALSE) {
  check_list <- c("numpy", "pandas", "scipy", "logomaker", "matplotlib")
  
  # Initialize/lock to the default Python
  cfg <- reticulate::py_config()  
  cat("Using Python:\n  ", cfg$python, "\n\n", sep = "")
  
  # Which are missing?
  missing <- check_list[!vapply(check_list, reticulate::py_module_available, logical(1))]
  
  if (length(missing) == 0) {
    cat("All required modules are already available.\n")
    deps <- TRUE
    return(invisible(list(
      python = cfg$python,
      installed = character(0),
      failed = character(0),
      deps = deps
    )))
  }
  
  cat("Missing modules detected:\n  - ", paste(missing, collapse = "\n  - "), "\n", sep = "")
  cat("Installing into the environment shown above...\n")
  
  # Install with pip into the active Python env
  reticulate::py_install(missing, pip = TRUE)
  
  # Re-check
  still_missing <- missing[!vapply(missing, reticulate::py_module_available, logical(1))]
  if (length(still_missing) == 0) {
    cat("Installation successful. All required modules are now available.\n")
    deps <- TRUE
  } else {
    cat("Still missing after install:\n  - ",
        paste(still_missing, collapse = "\n  - "), "\n", sep = "")
    cat("You may need network access, proper build tools, or a different env (e.g., conda) for these.\n")
  }
  
  invisible(list(
    python = cfg$python,
    installed = setdiff(missing, still_missing),
    failed = still_missing,
    deps = deps
  ))
}
#' Calculate the binding affinity between peptide(s) and MHC(s)
#'
#' This function calls MixMHCpred (https://github.com/GfellerLab/MixMHCpred) to calculate the binding affinity(ies) between peptide(s) and one MHC allele(s)
#'
#'
#' @param path_to_MixMHCpred path to the folder that contains the executable file for MixMHCpred
#' @param p a vector containing one or more peptides
#' @param MHC a vector containing one or more MHC, the output will only consider the BEST binding (the allele that has the best %rank for a given peptide)
#' @export

get_affinity <- function(path_to_MixMHCpred, p, MHC){

  tmp.dir <- tempdir()
  utils::write.table(p, paste0(tmp.dir,"/input.txt"), append = FALSE, sep = " ", dec = ".",
              row.names = F, col.names = F,quote = F)
  out_mixmhcpred <- system(paste0(path_to_MixMHCpred,"/MixMHCpred -i ", tmp.dir,"/input.txt ", "-o ",tmp.dir,"/out.txt -a ", paste0(MHC, collapse = ",")),intern = TRUE)
  if (any(grepl("Error|Please|Incompatible", out_mixmhcpred))){
    stop(out_mixmhcpred)
  }
  output <- utils::read.table(paste0(tmp.dir,"/out.txt"), header = T)
  unlink(c(paste0(tmp.dir,"/input.txt"), paste0(tmp.dir,"/out.txt")))
  return(list(peptide = output$Peptide, MHC = output$BestAllele, affinity = output$X.Rank_bestAllele))
}

  
#' Predict the cross-reactivity between two peptides, or one p-MHC with a list of p-MHC
#'
#' This function predict the possibility of two peptides cross-reactive with each other.
#'  * High two peptides are very likely to cross-reactive
#'  * Medium two peptides are quite likely to cross-reactive
#'  * Low two peptides are unlikely to cross-reactive
#'
#'
#' @param p1 a vector for peptide 1, only 1 peptide allowed
#' @param p2 a vector for peptide 2, or serval peptides to compare with p1
#' @param MHC1 a vector for the MHC that binds to p1. 
#'  * If the affinity1 is given, only 1 MHC allowed. In this case user need to find the best HLA that bind to p1.
#'  * If affinity1 is not provided and the path to MixMHCpred is provide, the best allele will be used as the final input.
#' @param MHC2 a vector for a MHC that binds to p2, or serval peptides MHCs that bind to the cooresponding p2. Be careful that the order of MHC2 matters when the list of affinity2 is given.
#' @param affinity1 the binding affinity (%rank) of p1 and MHC1 predicted by MixMHCpred or any other predictors.
#' @param affinity2 the binding affinity (%rank) of p2 and MHC2 predicted by MixMHCpred or any other predictors.
#' @param path_to_MixMHCpred path to MixMHCpred
#' @param parallelize_parameter To parallelize the calculation of cross-reactivity scores, default = 1, user should choose based on the computer.
#' @param deps parameter to check the dependencies of MixMHCpred, default = False, users should not change it.
#' @export




MixTCRcross <- function(p1, MHC1, affinity1 = NULL, p2, MHC2, affinity2 = NULL, path_to_MixMHCpred = NULL, parallelize_parameter = 1, deps = FALSE){

  p1 <- trimws(as.character(p1))
  MHC1 <- standardize_MHC_classI(MHC1)
  check_p1 <- check_ppt(p1)
  
  if (check_p1[1] != 9){
    stop(paste0("Length problem with p1, only 9 mers are allowed now!"))
  }
  if (length(check_p1) > 1){
    stop(paste0("Invalid amino acid detected: ", check_p1[2:length(check_p1)]))
  }
  if (any(!MHC1 %in% MHC_seq$Allele)){
    stop(paste0("Please make sure you have the correct name for this allele: ", MHC1[!MHC1 %in% MHC_seq$Allele]))
  }
  if(missing(affinity1)){
    if (missing(path_to_MixMHCpred)){
      stop("You have to provide the affinity for p1 or the paths to MixMHCpred", "\n", "Check https://github.com/GfellerLab/MixMHCpred for futher information on installing MixMHCpred.")
    }else{
      message("Calculating the binding affinity of p1 with the provided MHC1...")
      deps <- install_missing_default_python_deps()$deps
      p1_affinity <- get_affinity(path_to_MixMHCpred, p1, MHC1) 
      p1 <- p1_affinity$peptide
      MHC1 <- p1_affinity$MHC
      affinity1 <- p1_affinity$affinity
      message("Finish calculating affinity p1.")
    }
  }else{
    if (length(affinity1) != 1 | length(p1) != 1 | length(MHC1) != 1){
      stop("The number of p1, MHC1, and affinity1 should all be 1!")
    }
  }
  if(missing(affinity2)){
    if (missing(path_to_MixMHCpred)){
      stop("You have to provide the affinity for p2 or the path to MixMHCpred", "\n", "Check https://github.com/GfellerLab/MixMHCpred for futher information on installing MixMHCpred.")
    }else{
      message("Calculating the binding affinity of p2 with the provided MHC2...")
      if (!deps){
        install_missing_default_python_deps()
      }
      p2_affinity <- get_affinity(path_to_MixMHCpred, p2, MHC2) 
      p2 <- p2_affinity$peptide
      MHC2 <- p2_affinity$MHC
      affinity2 <- p2_affinity$affinity
      message("Finish calculating affinity p2.")
    }
  }else{
    if (length(affinity2) != length(p2)){
      stop("The number of p2 and the number of affinity2 are different!")
    }
    if (length(MHC2) != length(p2) & length(MHC2) != 1){
      stop("The number of p2 and the number of MHC2 are different, and there are more than 1 MHC2!")
    }
    if (length(MHC2) == 1){
      MHC2 <- rep(MHC2, length(p2))
    }
  }

    results <- c()
    notes <- c()
    len_p2 <- length(p2)
    message("Calculating the cross-reactivity score for all p2...")
    results_notes <- pbmcapply::pbmclapply(1:len_p2, function(i) {
      check_one(p1, MHC1, affinity1, p2[i], MHC2[i], as.numeric(affinity2[i]))
    }, mc.cores = parallelize_parameter)
    results <- sapply(results_notes, `[[`, 1)
    notes <- sapply(results_notes, `[[`, 2)
    bindings_output <- data.frame(p1 = rep(p1, len_p2), MHC1 = rep(MHC1, len_p2), affinity1 = rep(affinity1, len_p2), p2 = p2, MHC2 = MHC2, affinity2 = affinity2, score = as.numeric(results), Cross_reactivity_propensity = notes)
    return(bindings_output)

  
}


