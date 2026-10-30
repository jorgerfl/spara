##### Load packages ####
# install from CRAN if not installed
install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

# install from GitHub if not installed
install_github_if_missing <- function(pkg, repo) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("remotes", quietly = TRUE)) {
      install.packages("remotes")
    }
    remotes::install_github(repo)
  }
}

# CRAN packages
cran_packages <- c(
  "phytools", "ape", "treeio", "TreeTools", "Claddis", "ggtree",
  "tidytree", "tidyverse", "stringr", "ggplot2", "ggnewscale",
  "deeptime", "dplyr", "castor", "paleotree", "svglite", "phangorn",
  "tibble", "ggplotify", "tidyr", "plyr", "scales", "patchwork",
  "zoo", "EvoPhylo", "png"
)

# Install CRAN packages if missing
for (pkg in cran_packages) {
  install_if_missing(pkg)
}

# GitHub-only packages
# (dispRity is not on CRAN, must be installed from GitHub)
install_github_if_missing("dispRity", "TGuillerme/dispRity")

# Finally, load everything
libs <- c(cran_packages, "dispRity")
invisible(lapply(libs, library, character.only = TRUE))






# Functions #####
#Process data
prepare_my_data <- function(optimal_tree_file, suboptimal_tree_file = NA, FAD_file = "FAD.csv", age_filter = 1) {
  
  # Load trees
  optimal_tree <- ReadTntTree(optimal_tree_file)
  
  if (!is.na(suboptimal_tree_file)) {
    suboptimal_trees <- ReadTntTree(suboptimal_tree_file)
    allreplicates <- list(
      optimal_tree = optimal_tree,
      suboptimal_trees = suboptimal_trees
    )
  } else {
    allreplicates <- list(
      optimal_tree = optimal_tree
    )
  }
  
  # SOLO limpiar espacios en blanco (NO reemplazar "_")
  allreplicates <- lapply(allreplicates, function(obj) {
    
    if (inherits(obj, "phylo")) {
      obj$tip.label <- trimws(obj$tip.label)  # Solo elimina espacios al inicio/final
      return(obj)
    }
    
    if (inherits(obj, "multiPhylo")) {
      obj <- lapply(obj, function(tr) {
        tr$tip.label <- trimws(tr$tip.label)  # Solo elimina espacios al inicio/final
        tr
      })
      class(obj) <- "multiPhylo"
      return(obj)
    }
    
    stop("Unknown object type in allreplicates")
  })
  
  
  # Read FAD/LAD table
  FADtab <- read.csv(FAD_file, header = TRUE, stringsAsFactors = FALSE)
  
  # Standardise column names
  names(FADtab) <- tolower(names(FADtab))
  
  # Required columns
  required_cols <- c("species", "fad", "lad")
  missing_cols <- setdiff(required_cols, names(FADtab))
  if (length(missing_cols) > 0) {
    stop(paste("Missing required columns:", paste(missing_cols, collapse = ", ")))
  }
  
  FADtab <- FADtab[, required_cols]
  
  # Limpiar espacios en la tabla
  FADtab$species <- trimws(FADtab$species)
  
  # Extract species from optimal tree
  if (inherits(allreplicates$optimal_tree, "phylo")) {
    tree_species <- allreplicates$optimal_tree$tip.label
  } else if (inherits(allreplicates$optimal_tree, "multiPhylo")) {
    tree_species <- allreplicates$optimal_tree[[1]]$tip.label
  } else {
    stop("optimal_tree no es phylo ni multiPhylo")
  }
  
  # Identify extra species
  extra_in_table <- setdiff(FADtab$species, tree_species)
  
  # Warn if any are found
  if (length(extra_in_table) > 0) {
    warning(
      "The following species are in the table but not in the tree:\n",
      paste(extra_in_table, collapse = ", ")
    )
    
    # Remove them
    FADtab <- FADtab[FADtab$species %in% tree_species, ]
  }
  
  # Add missing taxa in the table, assumed to be extant
  missing_in_table <- setdiff(tree_species, FADtab$species)
  if (length(missing_in_table) > 0) {
    FADtab <- rbind(
      FADtab,
      data.frame(
        species = missing_in_table,
        fad = 0,
        lad = 0,
        stringsAsFactors = FALSE
      )
    )
  }
  
  # Reorder to tree order
  FADtab <- FADtab[match(tree_species, FADtab$species), ]
  
  # Apply age filter
  FADtab$fad[FADtab$fad < age_filter] <- 0
  FADtab$lad[FADtab$lad < age_filter] <- 0
  
  # Convert to matrix with species as rownames
  rownames(FADtab) <- FADtab$species
  rangeCont <- as.matrix(FADtab[, c("fad", "lad")])
  
  # Safety check
  stopifnot(identical(rownames(rangeCont), tree_species))
  
  return(list(
    reference_trees = allreplicates,
    rangeCont = rangeCont
  ))
}

#To process LTT and paleoclimate data. It uses Judd et al climate data
#As compared to traditional LTT plots, this function "smooths" the LTT profile
ltt_and_clime <- function(mytrees, clime="PhanDA_GMSTandCO2_percentiles.csv"){
  
  #Output: 
  #A list with:
  #'lttclime' tibble that stores median ltt and median temperature, and their respective time points.
  #'ltt_ribbon_data' dataframe with 95% limits and time points for creating a ribbon around median ltt
  #'clim_ribbon_data' dataframe with 95% limits and time points for creating a ribbon around median temperature   
  
  flag_multiphylo = 0
  flag_phylo = 0
  
  #LTT from mytrees
  if(inherits(mytrees, "multiPhylo")){
    cat("Handling more than a single input tree - they are assumed to be the same tree but with different inferred ages\n")
    flag_multiphylo = 1
    mytree_ltt <- ltt.plot.coords(mytrees[[1]])
    mytree_ltt[,1] <- mytree_ltt[,1] * (-1)
    colnames(mytree_ltt)[1] <- paste("_","1",".", colnames(mytree_ltt)[1], sep = "")
    colnames(mytree_ltt)[2] <- paste("_","1",".", colnames(mytree_ltt)[2], sep = "")
    for (i in 2:length(mytrees)) {
      toadd <- ltt.plot.coords(mytrees[[i]])
      toadd[,1] <- toadd[,1] * (-1)
      colnames(toadd)[1] <- paste("_",i,".", colnames(toadd)[1], sep = "")
      colnames(toadd)[2] <- paste("_",i,".", colnames(toadd)[2], sep = "")
      mytree_ltt <- cbind(mytree_ltt, toadd)
    }
    
    mytree_ltt <- as.data.frame(mytree_ltt)
    
    #Select LTT columns
    median_ltt <- mytree_ltt %>% select(contains(".N"))
    #Calculate median + 95% CI (2.5% and 97.5% quantiles) for each row
    ltt.row_stats <- t(apply(median_ltt, 1, function(x) {
      quantile(x, probs = c(0.5, 0.025, 0.975), na.rm = TRUE)
    }))
    #Rename columns for clarity
    colnames(ltt.row_stats) <- c("median.ltt", "ltt.lower_95", "ltt.upper_95")
    
    #Select time columns
    median_time <- mytree_ltt %>% select(contains(".time"))
    #Calculate median + 95% CI (2.5% and 97.5% quantiles) for each row
    time.row_stats <- t(apply(median_time, 1, function(x) {
      quantile(x, probs = c(0.5, 0.025, 0.975), na.rm = TRUE)
    }))
    #Rename columns for clarity
    colnames(time.row_stats) <- c("median.time", "time.lower_95", "time.upper_95")
    
    summary_ltt <- cbind(ltt.row_stats, time.row_stats)
    summary_ltt <- as.data.frame(summary_ltt)
    
    # Create a separate dataset for geom_ribbon
    ltt_ribbon_data <- summary_ltt %>%
      select(median.time, ltt.lower_95, median.ltt, ltt.upper_95) %>%
      drop_na()
    # Where the lower limits have no difference with median, I create an artificiial lower limit of 1
    difflow = ltt_ribbon_data[[3]] - ltt_ribbon_data[[2]]
    difflow_index = which(difflow == 0)
    ltt_ribbon_data[[2]][difflow_index] <- ltt_ribbon_data[[3]][difflow_index] - 1
    # Where the upper limits have no difference with median, I create an artificiial lower limit of 1
    diffup = ltt_ribbon_data[[4]] - ltt_ribbon_data[[3]]
    diffup_index = which(diffup == 0)
    ltt_ribbon_data[[4]][diffup_index] <- ltt_ribbon_data[[3]][diffup_index] + 1
    
    
  } #end of multiPhylo
  else{
    cat("There is a single input tree\n")
    flag_phylo = 1
    mytree_ltt <- ltt.plot.coords(mytrees)
    mytree_ltt[,1] <- mytree_ltt[,1] * (-1)
    colnames(mytree_ltt)[1] <- paste("median",".", colnames(mytree_ltt)[1], sep = "")
    colnames(mytree_ltt)[2] <- paste("median.", colnames(mytree_ltt)[2], sep = "")
    
    colnames(mytree_ltt)[1] <- "median.time"
    colnames(mytree_ltt)[2] <- "median.ltt"
    
    summary_ltt <- mytree_ltt
  }
  
  #Paleoclimate dataset
  
  # Read paleoclimate data from Judd et al. (2024): 10.1126/science.adk3705
  paleodata <- read.csv(clime, header = TRUE, sep = ",")
  paleodata <- paleodata[, (names(paleodata) %in% c("AverageAge", "GMST_05", "GMST_50", "GMST_95"))]
  colnames(paleodata)[1] <- "clim_time"
  
  cat(colnames(paleodata))
  
  # Create a separate dataset for geom_ribbon
  paleo_ribbon_data <- paleodata %>%
    select(clim_time, GMST_05, GMST_50, GMST_95) %>%
    drop_na()
  
  # Combining with summary_ltt
  combined_paleodata_ltt <- merge(summary_ltt, paleodata, all = TRUE) %>% 
    drop_na()
  
  # Reshape data for being plotted
  paleoltt_long_data <- combined_paleodata_ltt %>%
    pivot_longer(
      cols = c(median.ltt, GMST_50),
      names_to = "variable",
      values_to = "value"
    ) %>%
    mutate(time = case_when(
      variable == "median.ltt" ~ median.time,
      variable == "GMST_50" ~ clim_time
    ))
  
  
  if(flag_multiphylo == 1) {
    return(list(lttclime = paleoltt_long_data, clim_ribbon_data = paleo_ribbon_data, ltt_ribbon_data = ltt_ribbon_data))
  } else if (flag_phylo == 1)
  {return(list(lttclime = paleoltt_long_data, clim_ribbon_data = paleo_ribbon_data, ltt_ribbon_data = NULL))}
  
}

#Function to rescale GMST values relative to LTT values
gmst_rescaler <- function(ltt_data, gmst_data) {
  function(x) {
    (x - min(ltt_data$value, na.rm = TRUE)) /
      (max(ltt_data$value, na.rm = TRUE) - min(ltt_data$value, na.rm = TRUE)) *
      (max(gmst_data$GMST_50, na.rm = TRUE) - min(gmst_data$GMST_50, na.rm = TRUE)) +
      min(gmst_data$GMST_50, na.rm = TRUE)
  }
}

# After matching nodes and tips, extracts node ages and branch lengths and returns a matrix
vectoreame <- function(dated_multiphylo_list, dated_multiphylo_tibble_list, reference_phylo, reference_tibble, A){
  
  if(!inherits(dated_multiphylo_list, "multiPhylo")){ stop("Not multiPhylo list object given")}
  if(!is.list(dated_multiphylo_tibble_list)){ stop("Not dated trees tibble list object given")}
  
  if(!inherits(reference_phylo, "phylo")){ stop("Not reference Phylo object given")}
  if(!inherits(reference_tibble, "tbl_tree")){ stop("Not reference tibble tree object given")}
  
  #Actual code starts here
  eqterminals <- vector(mode = "logical", length = length(reference_phylo$tip.label))
  eqterminals[] <- NA
  tr2labels <- matchLabels(reference_phylo, dated_multiphylo_list[[A]])
  tr2labels <- as.vector(tr2labels[,2])
  eqterminals[1:length(tr2labels)] <- tr2labels
  
  eqnodes <- vector(mode = "logical", length = (nrow(reference_tibble)-length(reference_phylo$tip.label)) )
  eqnodes[] <- NA
  tr2nodes <- matchNodes(reference_phylo, dated_multiphylo_list[[A]], method = "descendants")
  tr2nodes <- as.vector(tr2nodes[,2])
  eqnodes[1:length(tr2nodes)] <- tr2nodes
  
  eqgroups <- c(eqterminals,eqnodes)
  eqages <- vector(mode = "integer", length = length(eqgroups))
  eqages[] <- NA
  
  eqbranchlen <- vector(mode = "integer", length = length(eqgroups))
  eqbranchlen[] <- NA
  
  
  for (zz in 1:length(eqgroups)) {
    if(!is.na(eqgroups[zz])){
      eqages[zz] <- dated_multiphylo_tibble_list[[A]]$nodeages[eqgroups[zz]]
      eqbranchlen[zz] <- dated_multiphylo_tibble_list[[A]]$branch.length[eqgroups[zz]]
    }
  }
  #end of actual code
  
  stringA <- paste("node", A, sep = ".")
  stringB <- paste("ages", A, sep = ".")
  stringC <- paste("branch.length", A, sep = ".")
  
  output_matrix <- matrix(data = c(eqgroups, eqages, eqbranchlen), ncol = 3)
  colnames(output_matrix) <- c(stringA, stringB, stringC)
  
  return(output_matrix)
}

# Function to check if terminal taxa fall within their FAD-LAD ranges
get_range_checker <- function(dating_result, my_processed_data) {
  
  # Get number of tips from the phylo object
  n_tips <- dating_result[["main_tree"]]@phylo[["Nnode"]] + 1
  
  # Extract extraInfo
  extra_info <- dating_result$main_tree@extraInfo
  
  # Get terminal labels and ages (first n_tips rows)
  terminal_labels <- extra_info$label.y[1:n_tips]
  terminal_ages <- extra_info$median_age[1:n_tips]
  
  # Get reference ranges
  range_table <- my_processed_data[["rangeCont"]]
  
  # Initialize counter
  range_checker <- 0
  
  # Create results data frame
  results_df <- data.frame(
    taxon = terminal_labels,
    age = terminal_ages,
    fad = NA_real_,
    lad = NA_real_,
    within_range = NA,
    stringsAsFactors = FALSE
  )
  
  cat("\n=== CHECKING TERMINAL TAXA ===\n")
  cat(paste("Number of tips:", n_tips, "\n"))
  cat(paste("Number of taxa in rangeCont:", nrow(range_table), "\n\n"))
  
  # Check each terminal taxon
  for (i in 1:n_tips) {
    current_taxon <- terminal_labels[i]
    current_age <- terminal_ages[i]
    
    # Check if taxon exists in range table
    if (current_taxon %in% rownames(range_table)) {
      fad_value <- range_table[current_taxon, "fad"]
      lad_value <- range_table[current_taxon, "lad"]
      
      results_df$fad[i] <- fad_value
      results_df$lad[i] <- lad_value
      results_df$within_range[i] <- (current_age >= lad_value & current_age <= fad_value)
      
      # Increment counter if within range
      if (results_df$within_range[i]) {
        range_checker <- range_checker + 1
      }
    } else {
      cat(paste("Warning: Taxon not found in rangeCont:", current_taxon, "\n"))
      results_df$within_range[i] <- NA
    }
  }
  
  # Print summary
  cat("\n=== RANGE CHECK SUMMARY ===\n")
  cat(paste("Total terminal taxa checked:", n_tips, "\n"))
  cat(paste("Taxa within FAD-LAD range:", sum(results_df$within_range, na.rm = TRUE), "\n"))
  cat(paste("Taxa outside FAD-LAD range:", sum(!results_df$within_range, na.rm = TRUE), "\n"))
  cat(paste("Missing taxa in rangeCont:", sum(is.na(results_df$within_range)), "\n"))
  cat(paste("\n>>> RANGE_CHECKER =", range_checker, "out of", n_tips, "<<<\n"))
  
  # Show taxa outside range if any
  outside_taxa <- results_df[!results_df$within_range & !is.na(results_df$within_range), ]
  if (nrow(outside_taxa) > 0) {
    cat("\n=== TAXA OUTSIDE RANGE ===\n")
    print(outside_taxa[, c("taxon", "age", "lad", "fad")])
  }
  
  # Return results
  return(list(
    range_checker = range_checker,
    n_tips = n_tips,
    detailed_results = results_df,
    outside_taxa = outside_taxa,
    proportion = range_checker / n_tips
  ))
}

# Function to date trees (it calls other functions)
generate_dated_tree <- function(processed_data = my_processed_data, 
                                wildcards = NA, 
                                typedate = "equal",
                                date_treatment = "minMax",
                                sampletime = 10,  
                                vartime = 1,
                                add_terminal = F,     
                                outgroup = "Prokennalestes_spp",
                                node_constraints = NULL) {
  
  # ============================================================================
  # PASO 0: VERIFICAR Y NORMALIZAR LA ESTRUCTURA DE DATOS
  # ============================================================================

  if (!is.null(node_constraints)) {
    ok <- vapply(node_constraints, function(x)
      is.list(x) && !is.null(x$taxa) && is.numeric(x$age), logical(1))
    if (!all(ok)) stop("Each node_constraint must be list(taxa = c(...), age = number)")
  }
  
  # Manejar optimal_tree (puede ser phylo o multiPhylo)
  if (inherits(processed_data[["reference_trees"]][["optimal_tree"]], "phylo")) {
    # Es un solo árbol
    optimal_trees_list <- list(processed_data[["reference_trees"]][["optimal_tree"]])
    n_optimal <- 1
    cat("Árbol óptimo: 1 (objeto phylo)\n")
  } else if (inherits(processed_data[["reference_trees"]][["optimal_tree"]], "multiPhylo")) {
    # Son múltiples árboles
    optimal_trees_list <- processed_data[["reference_trees"]][["optimal_tree"]]
    n_optimal <- length(optimal_trees_list)
    cat("Árboles óptimos:", n_optimal, "(objeto multiPhylo)\n")
  } else {
    stop("optimal_tree no es phylo ni multiPhylo")
  }
  
  # Manejar suboptimal_trees (si existe)
  if ("suboptimal_trees" %in% names(processed_data$reference_trees)) {
    if (inherits(processed_data[["reference_trees"]][["suboptimal_trees"]], "phylo")) {
      suboptimal_trees_list <- list(processed_data[["reference_trees"]][["suboptimal_trees"]])
      n_suboptimal <- 1
    } else if (inherits(processed_data[["reference_trees"]][["suboptimal_trees"]], "multiPhylo")) {
      suboptimal_trees_list <- processed_data[["reference_trees"]][["suboptimal_trees"]]
      n_suboptimal <- length(suboptimal_trees_list)
    } else {
      suboptimal_trees_list <- NULL
      n_suboptimal <- 0
    }
    cat("Árboles subóptimos:", n_suboptimal, "\n")
  } else {
    suboptimal_trees_list <- NULL
    n_suboptimal <- 0
  }
  
  # ============================================================================
  # PASO 1: DATAR TODOS LOS ÁRBOLES (ÓPTIMOS Y SUBÓPTIMOS)
  # ============================================================================
  
  dated_trees <- NULL
  
  # Datar árboles óptimos
  cat("\nDatando árboles óptimos...\n")
  for (i in 1:n_optimal) {
    tree_i <- optimal_trees_list[[i]]
    cat("  Árbol óptimo", i, "- tips:", length(tree_i$tip.label), "\n")
    
    tree_i_dated <- timePaleoPhy(tree = tree_i,
                                 ntrees = sampletime, 
                                 randres = FALSE, 
                                 vartime = vartime,
                                 dateTreatment = date_treatment,
                                 timeData = processed_data$rangeCont, 
                                 type = typedate,
                                 add.term = add_terminal,
                                 node.mins = build_node_mins(tree_i, node_constraints),
                                 plot = FALSE)
    
    dated_trees <- append(dated_trees, tree_i_dated)
  }
  last_dated_optimal <- length(dated_trees)
  cat("  Datados", last_dated_optimal, "árboles óptimos\n")
  
  # Datar árboles subóptimos (si existen)
  if (n_suboptimal > 0) {
    cat("\nDatando árboles subóptimos...\n")
    for (i in 1:n_suboptimal) {
      tree_i <- suboptimal_trees_list[[i]]
      cat("  Árbol subóptimo", i, "- tips:", length(tree_i$tip.label), "\n")
      
      tree_i_dated <- timePaleoPhy(tree = tree_i,
                                   ntrees = sampletime, 
                                   randres = FALSE, 
                                   vartime = vartime,
                                   dateTreatment = date_treatment,
                                   timeData = processed_data$rangeCont, 
                                   type = typedate,
                                   add.term = add_terminal, 
                                   node.mins = build_node_mins(tree_i, node_constraints),
                                   plot = FALSE)
      
      dated_trees <- append(dated_trees, tree_i_dated)
    }
    cat("  Datados", length(dated_trees) - last_dated_optimal, "árboles subóptimos\n")
  }
  
  cat("\nTotal de árboles datados:", length(dated_trees), "\n")
  
  #verify constraints
  constraint_check <- check_node_constraints(dated_trees, node_constraints)
  
  # ============================================================================
  # PASO 2: ELIMINAR WILDCARDS (SI LOS HAY)
  # ============================================================================
  
  if(length(wildcards) > 0 && !is.na(wildcards[1])) {
    cat("\nEliminando wildcards:", paste(wildcards, collapse = ", "), "\n")
    for(t in 1:length(dated_trees)) {
      dated_trees[[t]] <- drop.tip(dated_trees[[t]], wildcards)
    }
  }
  
  # ============================================================================
  # PASO 3: CREAR TIBBLES CON EDADES DE NODOS
  # ============================================================================
  
  cat("\nCreando tibbles con edades de nodos...\n")
  dated_trees_tibbled <- vector(mode = "list", length = length(dated_trees))
  for (z in 1:length(dated_trees_tibbled)) {
    dated_trees_tibbled[[z]] <- as_tibble(dated_trees[[z]])
    dated_trees_tibbled[[z]][["nodeages"]] <- dateNodes(tree = dated_trees[[z]])
    dated_trees_tibbled[[z]][["nodeages"]] <- round(dated_trees_tibbled[[z]][["nodeages"]], digits = 3)
  }
  
  # ============================================================================
  # PASO 4: CALCULAR CONSENSO (si hay múltiples árboles óptimos)
  # ============================================================================
  
  if (n_optimal > 1) {
    cat("\nCalculando consenso estricto de", n_optimal, "árboles óptimos...\n")
    reference_tree <- consensus(optimal_trees_list, p = 1)
  } else {
    cat("\nUsando el único árbol óptimo como referencia...\n")
    reference_tree <- optimal_trees_list[[1]]
  }
  
  # Enraizar
  cat("Enraizando con outgroup:", outgroup, "\n")
  if (!(outgroup %in% reference_tree$tip.label)) {
    warning(paste(outgroup, "no encontrado. Usando primer tip como outgroup"))
    outgroup <- reference_tree$tip.label[1]
  }
  reference_tree <- root.phylo(reference_tree, outgroup = outgroup, resolve.root = TRUE)
  
  # Limpiar nombres
  reference_tree$tip.label <- trimws(reference_tree$tip.label)
  cat("Árbol de referencia:", length(reference_tree$tip.label), "tips\n")
  
  # ============================================================================
  # PASO 5: DATAR EL ÁRBOL DE REFERENCIA
  # ============================================================================
  
  cat("\nDatando árbol de referencia...\n")
  dated_reference <- timePaleoPhy(tree = reference_tree,
                                  ntrees = sampletime, 
                                  randres = FALSE, 
                                  vartime = vartime,
                                  dateTreatment = date_treatment,
                                  timeData = processed_data$rangeCont, 
                                  type = typedate,
                                  add.term = add_terminal, 
                                  node.mins = build_node_mins(reference_tree, node_constraints),
                                  plot = FALSE)
  
  dated_reference_tibble <- as_tibble(dated_reference[[1]])
  dated_reference_tibble[["nodeages"]] <- dateNodes(tree = dated_reference[[1]])
  dated_reference_tibble[["nodeages"]] <- round(dated_reference_tibble[["nodeages"]], digits = 3)
  
  # ============================================================================
  # PASO 6: MATCHEAR CON vectoreame
  # ============================================================================
  
  cat("\nMatcheando nodos con vectoreame...\n")
  final_mat <- NULL
  
  for (j in 1:length(dated_trees)) {
    temporal_mat <- vectoreame(dated_multiphylo_list = dated_trees, 
                               dated_multiphylo_tibble_list = dated_trees_tibbled,
                               reference_phylo = reference_tree, 
                               reference_tibble = dated_reference_tibble, 
                               A = j)
    final_mat <- cbind(final_mat, temporal_mat)
    if(j %% 5 == 0) cat("  Procesados", j, "de", length(dated_trees), "árboles\n")
  }
  
  # ============================================================================
  # PASO 7: CALCULAR ESTADÍSTICAS
  # ============================================================================
  
  # Medianas de branch lengths
  branch_cols <- final_mat[, grepl("^branch\\.length\\..*$", colnames(final_mat)), drop = FALSE]
  median_branch_lengths <- apply(branch_cols, 1, function(x) median(x, na.rm = TRUE))
  
  # Construir tibble final
  tree_tibble <- cbind(dated_reference_tibble, final_mat)
  tree_tibble <- tree_tibble[, !grepl("^node\\..*$", colnames(tree_tibble))]
  tree_tibble <- tree_tibble[, !grepl("^branch\\.length\\..*$", colnames(tree_tibble))]
  
  # Estadísticas de edad
  age_cols <- grep("^ages\\.", names(tree_tibble))
  age_mat <- as.matrix(tree_tibble[, age_cols])
  
  tree_tibble$max_age <- apply(age_mat, 1, function(x) {
    if (any(x > 0, na.rm = TRUE)) max(x[x > 0], na.rm = TRUE) else 0
  })
  tree_tibble$min_age <- apply(age_mat, 1, function(x) {
    if (any(x > 0, na.rm = TRUE)) min(x[x > 0], na.rm = TRUE) else 0
  })
  tree_tibble$median_age <- apply(age_mat, 1, function(x) {
    if (any(x > 0, na.rm = TRUE)) median(x[x > 0], na.rm = TRUE) else 0
  })
  tree_tibble$branch.length <- median_branch_lengths
  
  # ============================================================================
  # PASO 8: PREPARAR OUTPUT
  # ============================================================================
  
  main_tibble <- tree_tibble[, c("parent", "node", "label", "branch.length", 
                                 "median_age", "min_age", "max_age")]
  names(main_tibble) <- c("parent", "node", "label", "branch.length", 
                          "median_age", "min_age", "max_age")
  
  # Eliminar nodos triviales
  idx <- which(main_tibble$parent == main_tibble$node)
  if (length(idx) > 0) main_tibble <- main_tibble[-idx, ]
  
  # Crear rangos
  main_tibble$age_range <- lapply(1:nrow(main_tibble), function(x) 
    c(main_tibble$min_age[x], main_tibble$max_age[x]))
  
  # Convertir a treedata
  main_tree <- as.treedata(main_tibble)
  main_tree@phylo$tip.label <- main_tibble$label[1:length(reference_tree$tip.label)]
  main_tree@phylo$edge.length <- main_tibble$branch.length
  main_tree@data$label <- NULL
  main_tree@data$branch.length <- NULL
  
  cat("\n¡Proceso completado!\n")
  cat("  - Árboles datados:", length(dated_trees), "\n")
  cat("  - Tips:", length(reference_tree$tip.label), "\n")
  
  return(list(main_tree = main_tree,
              dated_trees = dated_trees,
              reference_tree = reference_tree,
              fadlad = processed_data$rangeCont,
              matching_matrix = final_mat,
              n_optimal_trees = n_optimal,
              constraint_check = constraint_check))
}

# Iterative call to dating
dated_tree_iterative <- function(my_processed_data, 
                                 max_attempts = 10,
                                 wildcards = NA,
                                 date_treatment = "minMax",
                                 typedate = "mbl",
                                 sampletime = 70,
                                 vartime = 3,
                                 add_terminal = FALSE,
                                 outgroup = "Prokennalestes_spp",
                                 node_constraints = NULL) {
  
  counter_checker <- 0
  success <- FALSE
  resultado <- NULL
  check_result <- NULL
  
  repeat {
    # 1. Call dating function
    resultado <- generate_dated_tree(
      processed_data = my_processed_data,
      wildcards = wildcards,
      date_treatment = date_treatment,
      typedate = typedate,
      sampletime = sampletime,
      vartime = vartime,
      add_terminal = add_terminal,
      outgroup = outgroup,
      node_constraints = node_constraints
    )
    
    # 2. Check terminals within FAD-LAD
    check_result <- get_range_checker(resultado, my_processed_data)
    
    # 3. Update counter and check condition
    if (check_result[["proportion"]] != 1) {
      counter_checker <- counter_checker + 1
      cat(paste("\nAttempt", counter_checker, "- Proportion:", 
                round(check_result[["proportion"]] * 100, 2), "% - Failed\n"))
    } else {
      counter_checker <- 10  # Set to max to exit
      success <- TRUE
      cat("\n✓ SUCCESS! All taxa within ranges!\n")
    }
    
    # Exit condition
    if (counter_checker >= max_attempts) {
      break
    }
  }
  
  # Return result
  return(list(
    success = success,
    attempts_used = min(counter_checker, max_attempts),
    resul_dating = resultado,
    check_result = check_result
  ))
}

# Builds a node.mins vector for ONE tree from clade-based constraints.
# node_constraints: list of list(taxa = c(...), age = X). Use taxa = "root" for the root.
build_node_mins <- function(tree, node_constraints) {
  if (is.null(node_constraints) || length(node_constraints) == 0) return(NULL)
  
  n_tip <- length(tree$tip.label)
  node_mins <- rep(NA_real_, tree$Nnode)
  
  for (k in seq_along(node_constraints)) {
    taxa <- node_constraints[[k]]$taxa
    age  <- node_constraints[[k]]$age
    
    if (identical(taxa, "root")) {
      node <- n_tip + 1
    } else {
      absent <- setdiff(taxa, tree$tip.label)
      if (length(absent) > 0) {
        warning("Constraint ", k, ": taxa not in tree (skipped): ",
                paste(absent, collapse = ", "))
        next
      }
      node <- ape::getMRCA(tree, taxa)
      # Only apply if the taxa form a clade in THIS tree (matters for suboptimal trees)
      n_desc <- length(ape::extract.clade(tree, node)$tip.label)
      if (is.null(node) || n_desc != length(unique(taxa))) {
        warning("Constraint ", k, ": taxa are not monophyletic in this tree (skipped)")
        next
      }
    }
    
    idx <- node - n_tip   # position in node.mins
    node_mins[idx] <- if (is.na(node_mins[idx])) age else max(node_mins[idx], age)
  }
  
  if (all(is.na(node_mins))) return(NULL)
  node_mins
}

# Reports the final age of each constrained node across all dated trees
check_node_constraints <- function(dated_trees, node_constraints, tol = 1e-6) {
  if (is.null(node_constraints) || length(node_constraints) == 0) return(NULL)
  if (inherits(dated_trees, "phylo")) dated_trees <- list(dated_trees)
  
  rows <- vector("list", length(node_constraints))
  
  for (k in seq_along(node_constraints)) {
    taxa   <- node_constraints[[k]]$taxa
    target <- node_constraints[[k]]$age
    ages   <- rep(NA_real_, length(dated_trees))
    
    for (t in seq_along(dated_trees)) {
      tr    <- dated_trees[[t]]
      n_tip <- length(tr$tip.label)
      
      if (identical(taxa, "root")) {
        node <- n_tip + 1
      } else {
        if (!all(taxa %in% tr$tip.label)) next
        node <- ape::getMRCA(tr, taxa)
        if (is.null(node)) next
        # skip trees where the taxa are not a clade
        if (length(ape::extract.clade(tr, node)$tip.label) != length(unique(taxa))) next
      }
      ages[t] <- unname(paleotree::dateNodes(tr)[node])
    }
    
    ok <- !is.na(ages)
    rows[[k]] <- data.frame(
      constraint  = if (identical(taxa, "root")) "root" else paste(taxa, collapse = "+"),
      min_age_set = target,
      n_trees     = sum(ok),
      n_satisfied = sum(ages[ok] >= target - tol),
      final_min   = if (any(ok)) round(min(ages[ok]), 3) else NA,
      final_median= if (any(ok)) round(median(ages[ok]), 3) else NA,
      final_max   = if (any(ok)) round(max(ages[ok]), 3) else NA,
      stringsAsFactors = FALSE
    )
  }
  
  out <- do.call(rbind, rows)
  
  cat("\n=== NODE CONSTRAINT CHECK ===\n")
  print(out, row.names = FALSE)
  if (any(out$n_trees < length(dated_trees)))
    cat("\nNote: n_trees < total trees means the clade was not monophyletic (or taxa were missing) in some trees.\n")
  if (any(out$n_satisfied < out$n_trees))
    warning("Some constrained nodes are younger than their minimum age.")
  out
}

# Preliminary ####
prefix  <- "~/gTNT/mydata/spara/2026/2026_rev/holoclemensia_const/"
inferior_limit = (-150)
# 1. Create the data frame for the rectangles
rect_data <- data.frame(
  xmin = c(-66, -33.9, -5.3),
  xmax = c(-56, -23, -2.6),
  ymin = -Inf,
  ymax = Inf
)

breaks_vec <- c(inferior_limit,
                -66,   -56, #Pleinsbachian-Toarcian, Toarcian-Aalenian (PTo-E and T-OAE events)
                -33.9, -23,    #Opening of the Drake Passage and thermal isolation of Antarctica
                -5.3,  -2.6)

rgbfill <- rgb(red = 120, green = 180, blue = 220, maxColorValue = 255)
my_alpha = 0.55


#*PLOTTING*#
# Date and Main plot ####

#date
input_A <- paste(prefix,"eIW_dep_k5.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_eIW_dep_k5.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot.tre", sep = ""))

# Iterative call to dating wrapper function
# without constrain
resultado <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)
# With a constrain
resultado <- dated_tree_iterative(
  my_processed_data = my_processed_data,
  vartime           = 3,
  outgroup          = "Prokennalestes_spp",
  node_constraints  = list(
    list(taxa = "root", age = 100),                    # root at least 100 Ma
    list(taxa = c("Taxon_A", "Taxon_B"), age = 80)     # MRCA of A + B at least 80 Ma
  )
)

 
#resultado_var2.85_samp10 <- resultado
#resultado_var2.9_samp70 <- resultado
#resultado_var3_samp70 <- resultado

### Main plot ####
main_tree <- resultado$resul_dating$main_tree  #resultado$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Encontrar MRCA
Marsupialia <- findMRCA(main_tree@phylo, tips = c("Monodelphis_spp", "Dasyurus_spp"))
Hathliacynidae <- findMRCA(main_tree@phylo, tips = c("Sallacyon_hoffstetteri", "MNHN_SAL_271"))
Borhyaenidae <- findMRCA(main_tree@phylo, tips = c("Borhyaena_tuberata", "Arctodictis_munizi"))
Thylacosmiliformes <- findMRCA(main_tree@phylo, tips = c("Thylacosmiliformes_gen._et_sp._nov.", "Patagosmilus_goini"))
Proborhyaenidae <- findMRCA(main_tree@phylo, tips = c("Eomakhaira_molossus", "Paraborhyaena_boliviana"))

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) + theme_tree2()
f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f3 <- f3 +
  geom_rect(data = rect_data, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = rgbfill, alpha = my_alpha, inherit.aes = FALSE) +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = internal_data,
            aes(x = x, label = round(median_age, 1)),
            size = 2.75, hjust = 1, vjust = 1.3, fontface = "italic") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_range(data = internal_data, range = 'age_range', colour = 'red', size = 1.25, alpha = 0.15,
             position = position_nudge(x = -0.5)) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  coord_geo(xlim = c(inferior_limit, Ntip(main_tree) + 1), ylim = c(0.5, Ntip(main_tree)), expand = TRUE,
            dat = list("eras", "periods", "epochs"), abbrv = list(F, F, T),
            skip = c("Pliocene", "Pleistocene", "Holocene", "Quaternary"),
            pos = list("top", "top", "top"), alpha = 1, height = unit(0.75, "line"),
            size = "auto", fittext_args = list(size = 22), rot = 0, neg = TRUE) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.14))) +
  theme(axis.text.x = element_text(size = 10, angle = 45, hjust = 1))
ggsave(plot = f3,
       filename = paste(prefix, "FigX_LTT_TreeA___blah", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)


f4 <-  f3 +
  geom_cladelab(node = Marsupialia,
                label = "Marsupialia",
                align = F,
                offset = (Ntip(main_tree@phylo)-23),
                offset.text = 8,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-23),
                offset.text = 9,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-23),
                offset.text = 9,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-25),
                offset.text = 12,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-23),
                offset.text = 10,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2)
f4  
ggsave(plot = f4,
       filename = paste(prefix, "FigX_LTT_TreeA_cladelab_blah", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)
### LTT ####

my_ltt <- ltt_and_clime(mytrees = resultado$resul_dating$dated_trees)

#Data is in my_ltt$lttclime and my_ltt$clim_ribbon_data
rescale_fun <- gmst_rescaler(my_ltt$lttclime, my_ltt$clim_ribbon_data)

#Plot LTT and paleotemperature
ltt_plot <- ggplot(my_ltt$lttclime, aes(x = time, y = value, color = variable)) +
  geom_rect(data = rect_data, aes(xmin = - xmin, xmax = - xmax, ymin = ymin, ymax = ymax),
            fill = rgbfill, alpha = my_alpha, inherit.aes = FALSE) +
  geom_line(linewidth = 1) + 
  geom_ribbon(data = my_ltt$clim_ribbon_data, aes(x = clim_time, ymin = GMST_05, ymax = GMST_95), 
              fill = "#ffb09c", alpha = 0.45, inherit.aes = FALSE) +  # Adjust ribbon color
  geom_ribbon(data = my_ltt$ltt_ribbon_data, aes(x = median.time, ymin = ltt.lower_95, ymax = ltt.upper_95), 
              fill = "#6f7ab7", alpha = 0.45, inherit.aes = FALSE) +  # Adjust ribbon color
  scale_color_manual(values = c("GMST_50" = "#ee2400",  # Red for GMST_50
                                "GMST_05" = "#ffb09c",  # Light red for GMST_05
                                "GMST_95" = "#ffb09c",  # Light red for GMST_95
                                "median.ltt" = "blue"  # Green for MCMC LTT
  )) + 
  labs(x = "",
       y = "LTT",
       title = "") +
  scale_y_continuous( sec.axis = sec_axis(~ rescale_fun(.), name = "GMST (°C)")) +
  theme_minimal()+
  theme(legend.position = "none",
        plot.title = element_text(size = 10, hjust = 0.5),
        axis.title.x = element_text(size = 10),
        axis.title.y = element_text(size = 10),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10))+
  scale_x_reverse(limits = c(120, 0),
                  breaks = -breaks_vec)
ltt_plot
ggsave(plot = ltt_plot,
       filename = paste(prefix, "LTT", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 8, width = 15)

 


#*PLOTTING OF TWO CONTINUOUS VARIABLES*#
# Minor (optional) pre-processing for aesthetics ####
#check nodes
# ggtree(main_tree, ladderize = TRUE, right = TRUE) +
#   geom_tiplab() +
#   geom_text(aes(x = branch, label = node))

#find nodes that have mapped data 
mapped_nodes <- Descendants(main_tree@phylo, node = (getMRCA(main_tree@phylo, tip = c(23, 49))), type = "all")
mapped_nodes <- append(mapped_nodes, getMRCA(main_tree@phylo, tip = c(23, 49)), after = length(mapped_nodes))
for (i in 1:length(main_tree@extraInfo$median_age)) {
  if(!(i %in% mapped_nodes)){
    main_tree@extraInfo$mean_bm[i] <- NA
    main_tree@extraInfo$mean_rga[i] <- NA
  }
}
#These ones are missing entries 
main_tree@extraInfo$mean_bm[c(30)] <- NA
main_tree@extraInfo$mean_rga[c(26, 29, 30, 36, 45, 52)] <- NA
# Left tree (normal orientation) ####
p1 <- ggtree(main_tree, aes(color = mean_bm), size = 1.5, ladderize = T, right = T) + 
  #scale_color_continuous(low = 'blue', high = 'red', name = "Body mass") +
  scale_color_gradient2(low = 'blue', mid = 'orange', high = 'red', midpoint = 100, name = "Body mass") +
  #geom_tiplab(align = F, hjust = -0.0025, size = 3, fontface = "italic") +  # Labels on the right
  scale_x_continuous(breaks = seq(0, 125, by = 25),
                     labels = function(x) 125 - x,
                     limits = c(-1, 155)) +
  theme_minimal() +
  theme(legend.position = "left",
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

p1B <- p1 + geom_cladelab(node = Marsupialia,
                          label = "Marsupialia",
                          align = F,
                          offset = (Ntip(main_tree@phylo)-50),
                          offset.text = 13.5,
                          #angle = -90,
                          hjust=0.5, barcolour="#F0AB6D", barsize=1,
                          fontsize = 3, fontface=2) +
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2)
###

# Right tree (reversed orientation) ####
p2 <- ggtree(main_tree, aes(color = mean_rga), size = 1.5, ladderize = T, right = T) + 
  #scale_color_continuous(low = 'red', high = 'blue', name = "RGA") +
  scale_color_gradient2(low = 'red', mid = 'orange', high = 'blue', midpoint = 0.4, name = "RGA") +
  #geom_tiplab(align = F, hjust = -0.0025, size = 3, fontface = "italic") +  # Labels on the right
  scale_x_reverse(breaks = seq(0, 125, by = 25),
                  labels = function(x) 125 - x,
                  limits = c(155, -1)) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "right")


p2B <- p2 + geom_cladelab(node = Marsupialia,
                          label = "Marsupialia",
                          align = F,
                          offset = (Ntip(main_tree@phylo)-50),
                          offset.text = 13.5,
                          #angle = -90,
                          hjust=0.5, barcolour="#F0AB6D", barsize=1,
                          fontsize = 3, fontface=2) +
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3, fontface=2)


# Place them side by side ####
p1B + p2B + plot_layout(widths = c(1, 1))
ggsave(filename = paste(prefix, "rgabm_ramasproporcionales__blah.pdf", sep = ""),
       device = "pdf", width = 40, height = 25, units = "cm")


#ALTERNATIVE PLOTTING OF TWO CONTINUOUS VARIABLES - TREES AS CLADOGRAM ####

# Alternative: prune non-mapped nodes ####
#check nodes
# ggtree(main_tree, ladderize = TRUE, right = TRUE) +
#   geom_tiplab() +
#   geom_text(aes(x = branch, label = node))

#find nodes that have mapped data 
mapped_nodes <- Descendants(main_tree@phylo, node = (getMRCA(main_tree@phylo, tip = c(23, 49))), type = "all")
mapped_nodes <- append(mapped_nodes, getMRCA(main_tree@phylo, tip = c(23, 49)), after = length(mapped_nodes))
pruned_mapped <- tidytree::keep.tip(main_tree, mapped_nodes)
Hathliacynidae <- findMRCA(pruned_mapped@phylo, tips = c("Sallacyon hoffstetteri", "MNHN SAL 271"))
Borhyaenidae <- findMRCA(pruned_mapped@phylo, tips = c("Borhyaena tuberata", "Arctodictis munizi"))
Thylacosmiliformes <- findMRCA(pruned_mapped@phylo, tips = c("Thylacosmiliformes gen. et sp. nov.", "Patagosmilus goini"))
Proborhyaenidae <- findMRCA(pruned_mapped@phylo, tips = c("Eomakhaira molossus", "Paraborhyaena boliviana"))
textsize <- 3.75

# Left tree (normal orientation) ####
p1 <- ggtree(pruned_mapped, aes(color = mean_bm), size = 1.75, ladderize = T, right = T) + 
  #scale_color_continuous(low = 'blue', high = 'red', name = "Body mass") +
  scale_color_gradient2(low = 'blue', mid = 'orange', high = 'red', midpoint = 100, name = "Body mass") +
  #geom_tiplab(align = F, hjust = -0.0025, size = 3, fontface = "italic") +  # Labels on the right
  scale_x_continuous(breaks = seq(0, max(pruned_mapped@extraInfo$median_age), by = 10),
                     labels = function(x) round(max(pruned_mapped@extraInfo$median_age) - x, 0),
                     limits = c(-1, (max(pruned_mapped@extraInfo$median_age)+25))) +
  theme_minimal() +
  theme(legend.position = "left",
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

p1B <- p1 + 
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2)
###

# Right tree (reversed orientation) ####
p2 <- ggtree(pruned_mapped, aes(color = mean_rga), size = 1.75, ladderize = T, right = T) + 
  #scale_color_continuous(low = 'red', high = 'blue', name = "RGA") +
  scale_color_gradient2(low = 'red', mid = 'orange', high = 'blue', midpoint = 0.4, name = "RGA") +
  #geom_tiplab(align = F, hjust = -0.0025, size = 3, fontface = "italic") +  # Labels on the right
  scale_x_reverse(breaks = seq(0, max(pruned_mapped@extraInfo$median_age), by = 10),
                  labels = function(x) round(max(pruned_mapped@extraInfo$median_age) - x, 0),
                  limits = c((max(pruned_mapped@extraInfo$median_age) + 25), -1)) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "right")


p2B <- p2 + 
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-50),
                offset.text = 13.5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = textsize, fontface=2)


# Place them side by side ####
p1B + p2B + plot_layout(widths = c(1, 1))
ggsave(filename = paste(prefix, "rgabm_ramasproporcionales_onlyformapped__blah.pdf", sep = ""),
       device = "pdf", width = 40, height = 25, units = "cm")


# Left tree (normal orientation) ####
p1 <- ggtree(main_tree, aes(color = mean_bm), size = 1, ladderize = T, right = T, branch.length = "none") + 
  scale_color_continuous(low = 'blue', high = 'red', name = "Body mass") +
  theme(legend.position = "left",
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

p1B <- p1 + geom_cladelab(node = Marsupialia,
                          label = "Marsupialia",
                          align = F,
                          offset = (Ntip(main_tree@phylo)-53),
                          offset.text = -5,
                          #angle = -90,
                          hjust=0.5, barcolour="#F0AB6D", barsize=1,
                          fontsize = 3.25, fontface=2) +
  geom_cladelab(node = Hathliacynidae,
                label = "Hathliacynidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = -5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3.25, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "Borhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = -5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3.25, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "Thylacosmiliformes",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = -5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3.25, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "Proborhyaenidae",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = -5,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 3.25, fontface=2)
###

# Right tree (reversed orientation) ####
p2 <- ggtree(main_tree, aes(color = mean_rga), size = 1, ladderize = T, right = T, branch.length = "none") + 
  scale_color_continuous(low = 'red', high = 'blue', name = "RGA") +
  #geom_tiplab(align = F, hjust = -0.0025, size = 3, fontface = "italic") +  # Labels on the right
  scale_x_reverse()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "right")


p2B <- p2 + geom_cladelab(node = Marsupialia,
                          label = "",
                          align = F,
                          offset = (Ntip(main_tree@phylo)-53),
                          offset.text = 2.15,
                          #angle = -90,
                          hjust=0.5, barcolour="#F0AB6D", barsize=1,
                          fontsize = 2.75, fontface=2) +
  geom_cladelab(node = Hathliacynidae,
                label = "",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = 2,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 2.75, fontface=2) +
  geom_cladelab(node = Borhyaenidae,
                label = "",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = 1.75,
                #angle = -90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 2.75, fontface=2) +
  geom_cladelab(node = Thylacosmiliformes,
                label = "",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = 1.75,
                #angle = 90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 2.75, fontface=2) +
  geom_cladelab(node = Proborhyaenidae,
                label = "",
                align = F,
                offset = (Ntip(main_tree@phylo)-53),
                offset.text = 1.75,
                #angle = 90,
                hjust=0.5, barcolour="#F0AB6D", barsize=1,
                fontsize = 2.75, fontface=2)


# Place them side by side ####
p1B + p2B + plot_layout(widths = c(1, 1))
ggsave(filename = paste(prefix, "rgabm_cladograma.pdf", sep = ""),
       device = "pdf", width = 35, height = 25, units = "cm")


# RF heatmap ####
RF_table <- read.csv("2026/Holoclemensia_unconst/comparison_RF.csv")

# Crear heatmap
ggplot(RF_table, aes(x = Y, y = X, fill = RF)) +
  geom_tile(alpha=1) +
  scale_fill_gradient2(low = "lightblue", high = "blue", 
                       limits = c(0, .5)) +
  labs(title = " ",
       x = "",
       y = "",
       fill = "RF value") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text = element_text(size = 8))
ggsave(filename = paste(prefix, "sensitivity_plot.svg", sep = ""),
       device = "svg", width = 15, height = 10, units = "cm")

# SUPPLEMENTARY MATERIAL FOR BABOT ET AL *####
# Plot  Fig5A eIW_nodep_k5 *####
input_A <- paste(prefix,"eIW_nodep_k5.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_eIW_nodep_k5.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_nodep_k5.tre", sep = ""))

resultado_nodep_k5 <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_nodep_k5$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Encontrar MRCA
Marsupialia <- findMRCA(main_tree@phylo, tips = c("Monodelphis_spp", "Dasyurus_spp"))
Hathliacynidae <- findMRCA(main_tree@phylo, tips = c("Sallacyon_hoffstetteri", "MNHN_SAL_271"))
Borhyaenidae <- findMRCA(main_tree@phylo, tips = c("Borhyaena_tuberata", "Arctodictis_munizi"))
Thylacosmiliformes <- findMRCA(main_tree@phylo, tips = c("Thylacosmiliformes_gen._et_sp._nov.", "Patagosmilus_goini"))
Proborhyaenidae <- findMRCA(main_tree@phylo, tips = c("Eomakhaira_molossus", "Paraborhyaena_boliviana"))

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f5 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))
  
f5  
ggsave(plot = f5,
       filename = paste(prefix, "Fig5A_eIW_nodep_k5", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)

# Plot  Fig5B complete EW_dep *#####
input_A <- paste(prefix,"consensus_EW_dep.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_EW_dep.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_complete_dep_ew.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f5B <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f5B  
ggsave(plot = f5B,
       filename = paste(prefix, "Fig5B_complete_EW_dep", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)




# Plot  FigS2.1 k10 nodep *####
input_A <- paste(prefix,"eIW_nodep_k10.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_eIW_nodep_k10.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_nodep_k10.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f21 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f21  
ggsave(plot = f21,
       filename = paste(prefix, "Fig21_eIW_nodep_k10", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)

# Plot  FigS2.3 k15 nodep *####
input_A <- paste(prefix,"eIW_nodep_k15.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_eIW_nodep_k15.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_nodep_k15.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f23 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f23  
ggsave(plot = f23,
       filename = paste(prefix, "Fig23_eIW_nodep_k15", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)

# Plot  FigS2.4 k15 dep *####
input_A <- paste(prefix,"eIW_dep_k15.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_eIW_dep_k15.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_dep_k15.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f24 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f24  
ggsave(plot = f24,
       filename = paste(prefix, "Fig24_eIW_dep_k15", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)

# Plot  FigS2.5 reduced EW nodep *####
input_A <- paste(prefix,"reduced_consensus_EW_nodep.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_EW_nodep.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_reduced_nodep_ew.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f25 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f25  
ggsave(plot = f25,
       filename = paste(prefix, "Fig25_reduced_ew_nodep", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)

# Plot  FigS2.6 reduced EW_dep *####
input_A <- paste(prefix,"reduced_consensus_EW_dep.tre", sep = "")
subopt  <- paste(prefix,"suboptimal_EW_dep.tre", sep = "") 
my_processed_data <- prepare_my_data(input_A, suboptimal_tree_file = subopt, FAD_file = "fossil_table.csv", age_filter = 1)
my_processed_data$annotated <- read.mrbayes(paste(prefix, "annot_reduced_dep_ew.tre", sep = ""))

resultado_EW_dep <- dated_tree_iterative(my_processed_data = my_processed_data, vartime = 3)

main_tree <- resultado_EW_dep$resul_dating$main_tree
tib_annotated <- as_tibble(my_processed_data$annotated)  

main_tree@extraInfo$mean_bm  <- as.vector(tib_annotated$mean_bm)  
main_tree@extraInfo$mean_rga <- as.vector(tib_annotated$mean_rga)
main_tree@extraInfo$support  <- as.vector(tib_annotated$support)

# Modificar los tip.labels del árbol
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

# Base plot
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) # + theme_tree2()
#f3 <- revts(f3)

# Extract transformed data (after revts)
plot_data_transformed <- f3$data

# Using these transformed data for plotting
internal_data <- plot_data_transformed[!plot_data_transformed$isTip & plot_data_transformed$median_age > 0, ]

# Add layers
f26 <- f3 +
  geom_tree(layout = "rectangular", size = 0.95, colour="#4A4847") +
  geom_text(data = plot_data_transformed,
            aes(x = x, label = support), size = 2.75, hjust = 1, vjust = -0.3) +
  geom_tiplab(size = 3.0, offset = 0.5, align = F) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.30)))

f26  
ggsave(plot = f26,
       filename = paste(prefix, "Fig26_reduced_EW_dep", ".pdf", sep = ""),
       device = "pdf", units = "cm", height = 25, width = 35)
