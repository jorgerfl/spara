#Load packages ####
library(phytools)
library(ape)
library(treeio)
library(TreeTools)
library(Claddis)
library(ggtree)
library(tidytree)
library(tidyverse)
library(stringr)
library(ggplot2)
library(ggnewscale)
library(deeptime)
library(dplyr)
library(castor)
library(paleotree)
library(svglite)
library(phangorn)
library(tibble)
library(ggplotify)
library(tidyr)
library(plyr)
library(scales)
library(patchwork)
library(zoo)




#00. FUNCTIONS ####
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

#To process LTT and paleoclimate data. It uses Judd et al climate data
#As compared to traditional LTT plots, this function "smooths" the LTT profile
ltt_and_clime <- function(mytrees, clime="PhanDA_GMSTandCO2_percentiles.csv"){
  #Output: 
  #A list with:
  #'lttclime' tibble that stores median ltt and median temperature, and their respective time points.
  #'ltt_ribbon_data' dataframe with 95% limits and time points for creating a ribbon around median ltt
  #'clim_ribbon_data' dataframe with 95% limits and time points for creating a ribbon around median temperature   
  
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
    
    summary_ltt <- mytree_ltt
  }
  
  #Paleoclimate dataset
  
  # Read paleoclimate data from Judd et al. (2024): 10.1126/science.adk3705
  paleodata <- read.csv(clime, header = TRUE, sep = ",")
  paleodata <- paleodata[, (names(paleodata) %in% c("AverageAge", "GMST_05", "GMST_50", "GMST_95"))]
  colnames(paleodata)[1] <- "clim_time"
  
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
  
  
  
  return(list(lttclime = paleoltt_long_data, clim_ribbon_data = paleo_ribbon_data, ltt_ribbon_data = ltt_ribbon_data))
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

#Function to prepare data
prepare_my_data <- function(optimal_tree_file, suboptimal_tree_file, FAD_file = "FAD.csv", age_filter = 6) {
  
  # Load optimal and suboptimal trees
  optimal_tree <- ReadTntTree(optimal_tree_file)
  suboptimal_trees <- ReadTntTree(suboptimal_tree_file)
  
  # Sample suboptimal trees if there are 10 or more
  if (inherits(suboptimal_trees, "multiPhylo") && length(suboptimal_trees) >= 10) {
    suboptimal_trees <- sample(suboptimal_trees, 10, replace = FALSE)
  }
  
  # checks whether I have one or multiple trees in "optimal_tree"
  if(inherits(optimal_tree, "multiPhylo")) {
    cat("The object is of class 'multiPhylo' -- a strict consensus is computed \n")
    
    #Establish a consensus tree, to function as reference
    reference_tree <- consensus(optimal_tree, rooted = TRUE)
    
  }
  else if(inherits(optimal_tree, "phylo")){
    cat("The object is of class 'phylo' -- no strict consensus computed \n")
    reference_tree <- optimal_tree
  }
  else
  { stop("The object is neither 'phylo' nor 'multiPhylo'.\n") }
  
  # all individual trees
  allreplicates <- c(optimal_tree, suboptimal_trees)
  
  
  
  # Process the FAD-LAD matrix
  FAD <- read.csv(FAD_file, header = TRUE, row.names = 1)
  matched_indices <- match(reference_tree$tip.label, rownames(FAD))
  valid_indices <- !is.na(matched_indices)
  FAD_filtered <- FAD[matched_indices[valid_indices], ]
  
  # Apply the FAD/LAD filter using the new argument
  FAD_filtered$FAD[FAD_filtered$FAD < age_filter] <- 0
  FAD_filtered$LAD[FAD_filtered$LAD < age_filter] <- 0
  
  # Convert to matrix
  rangeCont <- as.matrix(FAD_filtered)
  
  # Return all three outputs as a list
  return(list(allreplicates = allreplicates, reference_tree = reference_tree, optimal_tree = optimal_tree, rangeCont = rangeCont))
}

#Function to date trees (it calls other functions)
generate_dated_tree <- function(processed_data = my_processed_data, tree_tibble = reference_tree_tibble, bmass = TRUE, others = NA){
  
  dated_trees <- NULL
  for (i in 1:length(processed_data$allreplicates)) {
    tree_i <- processed_data$allreplicates[[i]]
    tree_i_dated <- timePaleoPhy(tree = tree_i,
                                 ntrees = sampletime, 
                                 randres = F, 
                                 vartime = vartimer,
                                 dateTreatment = "minMax",
                                 timeData = processed_data$rangeCont, 
                                 type = "equal", 
                                 plot = F)
    
    dated_trees <- append(dated_trees, tree_i_dated, after = length(dated_trees)) }
  
  #Create a list of tibbles, where each tibble is a dated tree
  dated_trees_tibbled <- vector(mode = "list", length = length(dated_trees))
  for (z in 1:length(dated_trees_tibbled)) {
    dated_trees_tibbled[[z]] <- as_tibble(dated_trees[[z]])
    dated_trees_tibbled[[z]][["nodeages"]] <- dateNodes(tree = dated_trees[[z]])
    dated_trees_tibbled[[z]][["nodeages"]] <- round(dated_trees_tibbled[[z]][["nodeages"]], digits = 3)
    dated_trees_tibbled[[z]][["nodeages"]] <- as.vector(dated_trees_tibbled[[z]][["nodeages"]]) }
  
  #Now time-scale only the optimal trees to compute consensus edge.lengths in the reference tree
  optimal_dated <- NULL
  if(inherits(processed_data$optimal_tree, "phylo")){
    
    tree_i_optimal <- processed_data$optimal_tree
    tree_i_dated_optimal <- timePaleoPhy(tree = tree_i_optimal,
                                         ntrees = sampletime, 
                                         randres = F, 
                                         vartime = vartimer,
                                         dateTreatment = "minMax",
                                         timeData = processed_data$rangeCont, 
                                         type = "equal", 
                                         plot = F)
    optimal_dated <- append(optimal_dated, tree_i_dated_optimal, after = length(optimal_dated))
    
  } else if(inherits(processed_data$optimal_tree, "multiPhylo")) {
    
    for (i in 1:length(processed_data$optimal_tree)) {
      tree_i_optimal <- processed_data$optimal_tree[[i]]
      tree_i_dated_optimal <- timePaleoPhy(tree = tree_i_optimal,
                                           ntrees = sampletime, 
                                           randres = F, 
                                           vartime = vartimer,
                                           dateTreatment = "minMax",
                                           timeData = processed_data$rangeCont, 
                                           type = "equal", 
                                           plot = F)
      optimal_dated <- append(optimal_dated, tree_i_dated_optimal, after = length(optimal_dated))} 
  }
  consedges <- consensus.edges(optimal_dated)
  
  
  final_mat <- NULL
  for (j in 1:length(dated_trees)) {
    temporal_mat <- vectoreame(dated_multiphylo_list = dated_trees, dated_multiphylo_tibble = dated_trees_tibbled,
                               reference_phylo = processed_data$reference_tree, reference_tibble = tree_tibble, A = j)
    final_mat <- cbind(final_mat, temporal_mat) }
  
  # Remove columns with names matching "node.X" and "ages.X"
  final_branch.lengths <- final_mat[, !grepl("^node\\..*$", colnames(final_mat))]
  final_branch.lengths <- final_branch.lengths[, !grepl("^ages\\..*$", colnames(final_branch.lengths))]
  
  # Estimate median of branch lengths as final columns
  final_branch.lengths <- cbind(final_branch.lengths, NA)
  colnames(final_branch.lengths)[ncol(final_branch.lengths)] <- "branch.length"
  for (yy in 1:nrow(final_branch.lengths)) {
    final_branch.lengths[yy,ncol(final_branch.lengths)] <- median(unname(unlist(final_branch.lengths[yy,1:ncol(final_branch.lengths)])),na.rm = T) 
  }
  
  tree_tibble <- cbind(tree_tibble, final_mat)
  
  # Remove columns with names matching "node.X" and "branch.length.X"
  tree_tibble <- tree_tibble[, !grepl("^node\\..*$", colnames(tree_tibble))]
  tree_tibble <- tree_tibble[, !grepl("^branch\\.length\\..*$", colnames(tree_tibble))]
  
  # Estimate median values from ages, minimum and maximum ages and median branch lengths
  for (ii in 1:nrow(tree_tibble)) {
    
    #Ages:
    tree_tibble$median_age[ii] <- median(unname(unlist(tree_tibble[ii,8:ncol(tree_tibble)])),
                                         na.rm = T)
    tree_tibble$min_age[ii] <- min(unname(unlist(tree_tibble[ii,8:ncol(tree_tibble)])),
                                   na.rm = T)
    tree_tibble$max_age[ii] <- max(unname(unlist(tree_tibble[ii,8:ncol(tree_tibble)])),
                                   na.rm = T)  }
  
  
  # Final plotting preparation
  main_tibble <- tree_tibble[,1:6]
  main_tibble <- cbind(main_tibble,final_branch.lengths[,ncol(final_branch.lengths)])
  colnames(main_tibble)[ncol(main_tibble)] <- "branch.length"
  
  #Create ranges from min and max ages and exclude them
  range_string <-  list()
  for (x in 1:nrow(main_tibble)) {
    
    range_string[[x]] <- c(main_tibble$min_age[[x]], main_tibble$max_age[[x]])
    
  }
  
  cols_to_delete <- c("min_age", "max_age")
  main_tibble <- main_tibble[,!colnames(main_tibble) %in% cols_to_delete]
  main_tibble$range <- range_string
  
  main_tibble <- as_tibble(main_tibble)
  write.nexus(consedges, file = "temporal.temp")
  main_tree <- as_tibble(TNTOrder(read.nexus("temporal.temp")))
  main_tree$median_ages <- main_tibble$median_age
  main_tree$range <- main_tibble$range
  for (i in 1:length(main_tree$label)) { 
    if(main_tree$label[i] == "1") {
      main_tree$label[i] <- paste("HTU_", i, sep = "")
    }
  }
  
  
  #This lines are for including body mass reconstructions from TNT
  #bmass is taken from a tab delimited file with taxa, min body mass, max body mass, and htu body mass values
  #if you wish to include other data, follow the same structure
  if(isTRUE(bmass)){
    
    bm <- read.table("bm.csv", quote="\"", comment.char="")
    bm$V2 <- as.numeric(bm$V2)
    bm$V3 <- as.numeric(bm$V3)
    for (j in 1:nrow(bm)) { if(grepl("HTU_", bm$V1[j])){ bm$V1[j] <- paste("HTU_", j, sep = "") } }
    for (j in 1:nrow(bm)) { bm$median_body_mass[j] <- median(c(bm$V2[j],bm$V3[j])) }
    
    main_treerepl <- as.treedata(main_tree)
    bmtnt <- as_tibble(TNTOrder(main_treerepl@phylo))
    bm_reorder <- bm[match(bmtnt$label, bm$V1), ] #body mass dataset from TNT is reorder based on the tibble
    main_tree$body_mass <- as.numeric(bm_reorder$median_body_mass)
    #for (j in 51:70) { main_tree$body_mass[j] <- NA }
  } #End of lines for including body mass reconstructions from TNT
  
  
  #As with boddy mass, but adding other continuous trait as stored in the given file
  if(!is.na(others)) {
    if(file.exists(others)) {
      
      other_data <- read.table(others, quote="\"", comment.char="")
      other_data$V2 <- as.numeric(other_data$V2)
      other_data$V3 <- as.numeric(other_data$V3)
      for (j in 1:nrow(other_data)) { if(grepl("HTU_", other_data$V1[j])){ other_data$V1[j] <- paste("HTU_", j, sep = "") } }
      for (j in 1:nrow(other_data)) { other_data$median_trait[j] <- median(c(other_data$V2[j],other_data$V3[j])) }
      
      main_treerepl <- as.treedata(main_tree)
      othertnt <- as_tibble(TNTOrder(main_treerepl@phylo))
      other_data_reorder <- other_data[match(othertnt$label, other_data$V1), ] #dataset is reorder based on the tibble
      main_tree$median_trait <- as.numeric(other_data_reorder$median_trait)
      #for (j in 51:70) { main_tree$median_trait[j] <- NA }
      
      # Process the data
    } else {
      warning(paste("File not found:", others))
    }
  } #End of the lines for including another continuous trait
  
  main_tree <- as.treedata(main_tree)
  
  return(list(main_tree = main_tree, dated_trees = dated_trees, bmtnt = bmtnt))
}

#0.  STEP - INITIALIZING SOME VARIABLES FOR TIME SCALING ####
input_A = "5dep.tre"
input_B = "suboptimalDEP_5.tre"
vartimer = 10
sampletime = 1000

my_alpha = 0.55
inferior_limit = (-125)
#rgbfill <- rgb(red = 100, green = 200, blue = 250, maxColorValue = 255)
rgbfill <- rgb(red = 120, green = 180, blue = 220, maxColorValue = 255)
# 1. Create the data frame for the rectangles
rect_data <- data.frame(
  xmin = c(-66, -34, -5.33),
  xmax = c(-56, -23, -2.58),
  ymin = -Inf,
  ymax = Inf
)
breaks_vec <- c(inferior_limit, -66, -56, -33.9, -23, -5.3, -2.6)

#1.  STEP - PREPARING DATA ####
my_processed_data <- prepare_my_data(input_A, input_B)


#Create a tibble from reference and plot
reference_tree_tibble <- as_tibble(my_processed_data$reference_tree)
reference_tree_tibble$median_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$min_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$max_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$branch.length <- vector(mode = "logical", length = nrow(reference_tree_tibble))
ggtree(as.phylo(reference_tree_tibble), branch.length = "none") + geom_tiplab(size=2)


#2.  STEP - TIME-SCALING INDIVIDUAL TREES ####
my_dated_data <- generate_dated_tree(others = "rga.csv")
main_tree <- my_dated_data$main_tree

#2B. STEP - PLOTTING TREES ####
# Replace "_" by blank
main_tree@phylo$tip.label <- gsub("_", " ", main_tree@phylo$tip.label)

#Preserve data for nodes of interest only (those included in node 70)
ingroup_index = unlist(Descendants(main_tree@phylo, 70, type = "all"))
main_tree@data$median_trait[-ingroup_index] <- NA
main_tree@data$body_mass[-ingroup_index] <- NA

# ggtree objects have a data slot that is a data frame.
tree_data_filtered <- ggtree(main_tree)$data |> dplyr::filter(!isTip)

# Start the plot with ggtree
f3 <- ggtree(main_tree, ladderize = TRUE, right = TRUE) +
  theme_tree2() +
  # Add the geom_rect layer first
  geom_rect(data = rect_data, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = rgbfill, alpha = my_alpha, inherit.aes = FALSE) +
  # Add the tree and other tree-related layers next
  geom_tree(layout = "rectangular", ladderize = TRUE, right = TRUE, size = 0.95, colour = rgb(99, 99, 99, maxColorValue = 255))+
            #aes(color = body_mass)) +
  #geom_text(aes(x=branch, label=round(median_trait, digits = 2)), size = 2.75, hjust=1, vjust=1.3)+
  # Add all other geoms
  # Pass the pre-filtered data frame directly to the data argument
  geom_range(data = tree_data_filtered, range = 'range', colour = 'red', size = 1.25, alpha = 0.2,
             position = position_nudge(x = -0.5)) +
  #scale_color_continuous(low = 'blue', high = 'red') +
  #scale_color_distiller(palette = "RdBu")+
  geom_tiplab(size = 3.0, offset = 0.5, fontface = "italic") + labs(colour = "Body mass") +
  # Finally, add the coordinate and scale transformations
  coord_geo(xlim = c(inferior_limit, Ntip(main_tree) + 1), ylim = c(0.5, Ntip(main_tree)), expand = TRUE,
            dat = list("eras", "periods", "epochs"), abbrv = list(F, F, T),
            skip = c("Pliocene", "Pleistocene", "Holocene", "Quaternary"),
            pos = list("top", "top", "top"), alpha = 1, height = unit(0.75, "line"),
            size = "auto", fittext_args = list(size = 22), rot = 0, neg = TRUE) +
  scale_x_continuous(breaks = breaks_vec, labels = abs(breaks_vec),
                     expand = expansion(mult = c(0.009, 0.14))); f3_final <- revts(f3); f3_final

ggsave(filename = "plotted_tree.svg", device = "svg", width = 40, height = 25, units = "cm")


aposttree <- main_tree
main_tree@phylo$node.label <- NULL
write.tree(main_tree@phylo, file = "exportado.nex") #This is to be used in PhyGeo

#2C. STEP - SENSITIVITY PLOT ####

# Read comparisons
comptax_k5  <- read.csv("~/gTNT/mydata/majo/res_jun/comptax_k5.csv",  comment.char = "#")
comptax_k10 <- read.csv("~/gTNT/mydata/majo/res_jun/comptax_k10.csv", comment.char = "#")
comptax_k15 <- read.csv("~/gTNT/mydata/majo/res_jun/comptax_k15.csv", comment.char = "#")
comptax_ew  <- read.csv("~/gTNT/mydata/majo/res_jun/comptax_ew.csv",  comment.char = "#")

# Rename first column to RowID
colnames(comptax_k5)[1] <- "RowID"
colnames(comptax_k10)[1] <- "RowID"
colnames(comptax_k15)[1] <- "RowID"
colnames(comptax_ew)[1] <- "RowID"

# Combine all by RowID
allcomptax <- comptax_k5 %>%
  left_join(comptax_k10, by = "RowID") %>%
  left_join(comptax_k15, by = "RowID") %>%
  left_join(comptax_ew,  by = "RowID")

# Identify the columns that contain "A2"
a2_cols <- grep("A2", colnames(allcomptax), value = TRUE)

# Replace A2 values for "clade_I"
allcomptax[allcomptax$RowID == "clade_I", a2_cols] <-
  allcomptax[allcomptax$RowID == "clade_I_No_Ossturii", a2_cols]

# Replace A2 values for "Osmundaceae"
allcomptax[allcomptax$RowID == "Osmundaceae", a2_cols] <-
  allcomptax[allcomptax$RowID == "Osmundaceae_No_Ossturii", a2_cols]

# Replace A2 values for "Osmundopsis"
allcomptax[allcomptax$RowID == "Osmundopsis", a2_cols] <-
  allcomptax[allcomptax$RowID == "Os_rafaelii_Os_zunigai", a2_cols]

# Discard useless rows 
leftme <- c("Os_rafaelii_Os_zunigai", "Osmundaceae_No_Ossturii", "clade_I_No_Ossturii")
allcomptax <- allcomptax %>%
  filter(!RowID %in% leftme)

#Rename
allcomptax$RowID[1] <- "clade I"
allcomptax$RowID[2] <- "clade leptopteroid"

# Reshape to long format
df_long_allcomptax <- allcomptax %>%
  pivot_longer(
    cols = -RowID,
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  mutate(
    Category = str_extract(Variable, "k5|k10|k15|ew"),
    Condition = str_extract(Variable, "A\\d+")
  )

# Plot heatmap
sensitivy_plot <- ggplot(df_long_allcomptax, aes(x = Condition, y = fct_rev(RowID), fill = factor(Value))) +
  geom_tile(color = "white") +
  facet_wrap(~Category, ncol = 2) +
  scale_fill_manual(values = c("0" = "white", "1" = "steelblue")) +
  guides(fill = "none") +
  labs(fill = "Value", x = "", y = "", title = "Sensitivity plot") +
  theme(
    plot.title = element_text(size = 10, hjust = 0.5, face = "bold"),
    axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 9, face = "italic"),
    strip.text = element_text(size = 8, face = "bold")
  )

#3.  STEP (OLD RUDIMENTARY VERSION IT WORKS BUT IT IS ODD) - NOW LTT - ####

# Now extracting the number of lineages through time from the dated phylogenies #
lttmcmctree <- ltt.plot.coords(aposttree@phylo)
lttapost <- ltt.plot.coords(aposttree@phylo)

# Set the time to a positive scale #
lttmcmctree[,1] <- lttmcmctree[,1] * (-1)  
lttapost[,1] <- lttapost[,1] * (-1)

# Remove rows where the first column (time) is > 390 or < 12 Ma
lttmcmctree <- lttmcmctree[lttmcmctree[,1] <= 390 & lttmcmctree[,1] > 0, ]
lttapost <- lttapost[lttapost[,1] <= 390 & lttapost[,1] > 0, ]

# Find the maximum number of rows
max_rows <- max(nrow(lttmcmctree), nrow(lttapost))

# Extend both matrices with NA to match row lengths
lttmcmctree_extended <- rbind(lttmcmctree, matrix(NA, nrow = max_rows - nrow(lttmcmctree), ncol = ncol(lttmcmctree)))
lttapost_extended <- rbind(lttapost, matrix(NA, nrow = max_rows - nrow(lttapost), ncol = ncol(lttapost)))

# Rename columns of each matrix to avoid conflicts
colnames(lttmcmctree_extended)[1] <- "mcmctree_time"
colnames(lttmcmctree_extended)[2] <- "mcmctree_ltt"
colnames(lttapost_extended)[1] <- "apost_time"
colnames(lttapost_extended)[2] <- "apost_ltt"

# Merge the matrices column-wise
merged_ltt <- cbind(lttmcmctree_extended, lttapost_extended)

# Read paleoclimate data from Judd et al. (2024): 10.1126/science.adk3705
paleodata <- read.csv("PhanDA_GMSTandCO2_percentiles.csv", header = TRUE, sep = ",")
paleodata <- paleodata[, (names(paleodata) %in% c("AverageAge", "GMST_05", "GMST_50", "GMST_95"))]
colnames(paleodata)[1] <- "clim_time"

# Combining with merged_ltt
#This works: combined_paleodata_ltt <- NULL
#This works: combined_paleodata_ltt <- merge(merged_ltt, paleodata, all = TRUE)
combined_paleodata_ltt <- merge(merged_ltt, paleodata, all = TRUE) %>% 
  drop_na()

# Reshape data for being plotted
paleoltt_long_data <- combined_paleodata_ltt %>%
  pivot_longer(
    cols = c(mcmctree_ltt, apost_ltt, GMST_50),
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(time = case_when(
    variable == "mcmctree_ltt" ~ mcmctree_time,
    variable == "apost_ltt" ~ apost_time,
    variable == "GMST_50" ~ clim_time
  ))

# Create a separate dataset for geom_ribbon
paleo_ribbon_data <- combined_paleodata_ltt %>%
  select(clim_time, GMST_05, GMST_50, GMST_95) %>%
  drop_na()

# Define a function to rescale GMST values relative to LTT values
gmst_rescale <- function(x) {(x - min(paleoltt_long_data$value, na.rm = TRUE)) / 
    (max(paleoltt_long_data$value, na.rm = TRUE) - min(paleoltt_long_data$value, na.rm = TRUE)) *
    (max(paleodata$GMST_50, na.rm = TRUE) - min(paleodata$GMST_50, na.rm = TRUE)) + 
    min(paleodata$GMST_50, na.rm = TRUE)}

#3B. STEP (OLD RUDIMENTARY VERSION IT WORKS BUT IT IS ODD) - LTT PLOTS - ####
# Plot the data
LTT <- ggplot(paleoltt_long_data, aes(x = time, y = value, color = variable)) +
  geom_line(linewidth = 1) + 
  geom_ribbon(data = paleo_ribbon_data, aes(x = clim_time, ymin = GMST_05, ymax = GMST_95), 
              fill = "#ffb09c", alpha = 0.45, inherit.aes = FALSE) +  # Adjust ribbon color
  scale_color_manual(values = c("GMST_50" = "#ee2400",  # Red for GMST_50
                                "GMST_05" = "#ffb09c",  # Light red for GMST_05
                                "GMST_95" = "#ffb09c",  # Light red for GMST_95
                                "mcmctree_ltt" = "darkgreen",  # Green for MCMC LTT
                                "apost_ltt" = "#00008B")) +  # Blue for Apost LTT
  labs(x = "Geological Time (Ma)",
       y = "Lineages Through Time") +
  scale_y_continuous(sec.axis = sec_axis(~ gmst_rescale(.), name = "Global Mean Surface Temperature (°C)")) +
  theme(legend.position = "none")+
  xlim(5, 350) +  
  coord_geo(xlim = c(350, 5), 
            size = "auto", fittext_args = list(size=15),
            dat = list("eras", "periods", "epoch"),
            pos = list("b", "b", "b"), abbrv = list(F, F, F),
            height = unit(0.8, "line")) + 
  scale_x_continuous(breaks = seq(350, 0, by = -25))+
  scale_x_reverse(); LTT


# Alternative plot
Alt_LTT <- ggplot(paleoltt_long_data, aes(x = time, y = value, color = variable)) +
  geom_rect(xmin = 25, xmax = 65, ymin = -Inf, ymax = Inf, fill="lightgrey")+  
  geom_line(linewidth = 1) + 
  geom_ribbon(data = paleo_ribbon_data, aes(x = clim_time, ymin = GMST_05, ymax = GMST_95), 
              fill = "#ffb09c", alpha = 0.45, inherit.aes = FALSE) +  # Adjust ribbon color
  scale_color_manual(values = c("GMST_50" = "#ee2400",  # Red for GMST_50
                                "GMST_05" = "#ffb09c",  # Light red for GMST_05
                                "GMST_95" = "#ffb09c",  # Light red for GMST_95
                                "mcmctree_ltt" = "darkgreen",  # Green for MCMC LTT
                                "apost_ltt" = "#00008B")) +  # Blue for Apost LTT
  labs(x = "Geological Time (Ma)",
       y = "Lineages Through Time") +
  scale_y_continuous(
    sec.axis = sec_axis(~ gmst_rescale(.), name = "Global Mean Surface Temperature (°C)")
  ) + 
  scale_x_reverse(limits = c(300, 5), breaks = seq(300, 5, by = -25)) + # Set limits and breaks
  theme_minimal() +
  #coord_cartesian(xlim = c(125, 5)) +
  #scale_x_continuous(breaks = seq(125, 0, by = -25)) +
  theme(legend.position = "none");Alt_LTT


# Alternative plot
Alt_LTT <- ggplot(paleoltt_long_data, aes(x = time, y = value, color = variable)) +
  geom_rect(aes(xmin = (breaks_vec[3]*(-1)), xmax = (breaks_vec[2]*(-1)), ymin = -Inf, ymax = Inf), 
            fill = rgbfill, alpha = 0.10, inherit.aes = FALSE, linewidth = 0) +
  geom_rect(aes(xmin = (breaks_vec[5]*(-1)), xmax = (breaks_vec[4]*(-1)), ymin = -Inf, ymax = Inf), 
            fill = rgbfill, alpha = 0.10, inherit.aes = FALSE, linewidth = 0) +  
  geom_line(linewidth = 1) + 
  geom_ribbon(data = paleo_ribbon_data, aes(x = clim_time, ymin = GMST_05, ymax = GMST_95), 
              fill = "#ffb09c", alpha = 0.45, inherit.aes = FALSE) +
  scale_color_manual(values = c("GMST_50" = "#ee2400",
                                "GMST_05" = "#ffb09c",
                                "GMST_95" = "#ffb09c",
                                "mcmctree_ltt" = "darkgreen",
                                "apost_ltt" = "#00008B")) +
  labs(x = "Geological Time (Ma)",
       y = "Lineages Through Time") +
  scale_y_continuous(
    sec.axis = sec_axis(~ gmst_rescale(.), name = "GMST (°C)")
  ) + 
  scale_x_reverse(limits = c(325, 2),
                  breaks = c(325, 193, 175, 34, 30, 2)) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 8)  #  adjust this value
  );Alt_LTT



#4.  STEP NEW LTT SECTION (see function above)####

dated_trees <- my_dated_data$dated_trees

my_ltt <- ltt_and_clime(dated_trees)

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
        plot.title = element_text(size = 12, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12,  face = "bold"),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10))+
  scale_x_reverse(limits = c(125, 0),
                  breaks = -breaks_vec
  )


# Save as SVG
svglite("ltt_clime.svg", width = 10, height = 6)  # width/height in inches
grid::grid.draw(ggplotGrob(ltt_plot))
dev.off()

#5.  STEP (OPTIONAL) Alternative with ltt phytools ####
indice <- vector(mode = "integer", length = 0)
for (i in 1:length(dated_trees)){
  rf = wRF.dist(my_dated_data$main_tree@phylo, dated_trees[[i]], normalize = T)
  if(rf <= 0.069){
    indice <- append(indice, i, after = length(indice))
  }
}

sampled <- dated_trees[indice]
secltt <- ltt(sampled, plot = F)

# plot the original ltt object
plot(secltt, show.tree=TRUE, lwd=2,
     log.lineages=FALSE, log="y", bty="n", cex.lab=0.9,
     transparency=0.05, axes=FALSE,
     xlab="Ma")

# axes
axis(1, at=h-seq(0,350,by=5), labels=seq(0,350,by=5), las=1, cex.axis=0.8) 
axis(2, las=1, cex.axis=0.8)

# Add rectangles from 55 to 60
rect(xleft = 55, ybottom = par("usr")[3], 
     xright = 60, ytop = par("usr")[4],
     col = rgb(1, 0, 0, alpha = 0.95),  # Semi-transparent red
     border = NA)  # No border


df <- lapply(seq_along(secltt), function(i) {
  data.frame(
    id   = i,
    time = secltt[[i]]$times,
    ltt  = secltt[[i]]$ltt
  )
}) %>%
  bind_rows()


for (i in 1:length(df$time)) {
  df$time[i] <- max(df$time) - df$time[i]
}

# check the result
dim(df)    # should be 28500 x 3
head(df)

ggplot(df, aes(x = time, y = ltt, group = id)) +
  geom_rect(data = rect_data, aes(xmin = - xmin, xmax = - xmax, ymin = ymin, ymax = ymax),
            fill = rgbfill, alpha = my_alpha, inherit.aes = FALSE) +
  theme_minimal() +
  geom_line(alpha = 0.2, colour = "red") +
  labs(x = "Time (Ma)", y = "Number of lineages") +
  scale_x_reverse(breaks= seq(0, 125, by=5))#limits = c(130, 0), breaks = c(125, 66, 56, 33.9, 23, 5.3, 2.6))


#6.  STEP (OPTIONAL) PLOTTING DATED TREE AND SENS_PLOT AND LTT PLOT TOGETHER ####
sensitivity_plot <- sensitivity_plot +
  theme(
    plot.title = element_text(margin = margin(b = 5)),  # reduce bottom margin
    axis.title.x = element_text(margin = margin(t = 5)),  # reduce top margin
    axis.title.y = element_text(margin = margin(r = 5))
  )

ltt_plot <- ltt_plot +
  theme(
    plot.title = element_text(margin = margin(b = 5)),
    axis.title.x = element_text(margin = margin(t = 5)),
    axis.title.y = element_text(margin = margin(r = 5))
  )

left_column <- sensitivity_plot / ltt_plot + plot_layout(heights = c(.6,.4))
final_plot <- (left_column | f3_final) + 
  plot_layout(widths = c(0.4, 1.25)); final_plot

ggsave("Figure_2.svg", plot = final_plot, width = 16, height = 8, device = svglite)

#7.  STEP (OPTIONAL) PLOTTING TREES FOR SUPPLEMENTARY MATERIAL ####
#fsize
fsize <- 3.15
#Read all trees
pi5 <- c("pi5_Arbroles1.tre", "pi5_Arbroles2.tre", "pi5_Arbroles3.tre",
         "pi5_Arbroles4.tre", "pi5_Arbroles5.tre", "pi5_Arbroles6.tre")
pi10 <- c("pi10_Arbroles1.tre", "pi10_Arbroles2.tre", "pi10_Arbroles3.tre",
          "pi10_Arbroles4.tre", "pi10_Arbroles5.tre", "pi10_Arbroles6.tre")
pi15 <- c("pi15_Arbroles1.tre", "pi15_Arbroles2.tre", "pi15_Arbroles3.tre",
          "pi15_Arbroles4.tre", "pi15_Arbroles5.tre", "pi15_Arbroles6.tre")
ew <- c("Arbroles1.tre", "Arbroles2.tre", "Arbroles3.tre",
        "Arbroles4.tre", "Arbroles5.tre", "Arbroles6.tre")

pi5_trees  <- vector("list", 6) ; pi5_ggtrees  <- vector("list", 6)
for (i in 1:6) {
  titleme <- paste("A",i,sep = "")
  pi5_trees[[i]] <- ReadTntTree(pi5[[i]])
  if(inherits(pi5_trees[[i]], "multiPhylo")) { pi5_trees[[i]] <- consensus(pi5_trees[[i]]) } 
  pi5_trees[[i]] <- root.phylo(pi5_trees[[i]], outgroup = "Dipteris_conjugata")
  
  # Abbreviate tip labels
  pi5_trees[[i]]$tip.label <- gsub("^([A-Za-z])[a-z]+_", "\\1_", pi5_trees[[i]]$tip.label)
  
  # Now plot
  pi5_ggtrees[[i]] <- ggtree(pi5_trees[[i]], ladderize = F, size = 1.4, color="darkgrey") +
    geom_tiplab(size = fsize, offset = 0.0, fontface = "italic") +
    xlim(0, 20) +
    labs(title = titleme) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
}

upperrow <- pi5_ggtrees[[1]] | pi5_ggtrees[[2]] | pi5_ggtrees[[3]]
lowerrow <- pi5_ggtrees[[4]] | pi5_ggtrees[[5]] | pi5_ggtrees[[6]]
patchtitle <- "k5"
FigS1_plot <- (upperrow / lowerrow)  + plot_annotation(title = patchtitle) & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
FigS1_plot
ggsave("FigS1.svg", plot = FigS1_plot, width = 10, height = 15, device = svglite)

pi10_trees <- vector("list", 6); pi10_ggtrees <- vector("list", 6)
for (i in 1:6) {
  titleme <- paste("A",i,sep = "")
  pi10_trees[[i]] <- ReadTntTree(pi10[[i]])
  if(inherits(pi10_trees[[i]], "multiPhylo")) { pi10_trees[[i]] <- consensus(pi10_trees[[i]]) } 
  pi10_trees[[i]] <- root.phylo(pi10_trees[[i]], outgroup = "Dipteris_conjugata")
  
  # Abbreviate tip labels
  pi10_trees[[i]]$tip.label <- gsub("^([A-Za-z])[a-z]+_", "\\1_", pi10_trees[[i]]$tip.label)
  
  # Now plot
  pi10_ggtrees[[i]] <- ggtree(pi10_trees[[i]], ladderize = F, size = 1.4, color="darkgrey") +
    geom_tiplab(size = fsize, offset = 0.0, fontface = "italic") +
    xlim(0, 20) +
    labs(title = titleme) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
  
}
upperrow <- pi10_ggtrees[[1]] | pi10_ggtrees[[2]] | pi10_ggtrees[[3]]
lowerrow <- pi10_ggtrees[[4]] | pi10_ggtrees[[5]] | pi10_ggtrees[[6]]
patchtitle <- "k10"
FigS2_plot <- (upperrow / lowerrow) + plot_annotation(title = patchtitle) & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
FigS2_plot
ggsave("FigS2.svg", plot = FigS2_plot, width = 10, height = 15, device = svglite)


pi15_trees <- vector("list", 6); pi15_ggtrees <- vector("list", 6)
for (i in 1:6) {
  titleme <- paste("A",i,sep = "")
  pi15_trees[[i]] <- ReadTntTree(pi15[[i]])
  if(inherits(pi15_trees[[i]], "multiPhylo")) { pi15_trees[[i]] <- consensus(pi15_trees[[i]]) } 
  pi15_trees[[i]] <- root.phylo(pi15_trees[[i]], outgroup = "Dipteris_conjugata")
  
  # Abbreviate tip labels
  pi15_trees[[i]]$tip.label <- gsub("^([A-Za-z])[a-z]+_", "\\1_", pi15_trees[[i]]$tip.label)
  
  # Now plot
  pi15_ggtrees[[i]] <- ggtree(pi15_trees[[i]], ladderize = F, size = 1.4, color="darkgrey") +
    geom_tiplab(size = fsize, offset = 0.0, fontface = "italic") +
    xlim(0, 20) +
    labs(title = titleme) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
}
upperrow <- pi15_ggtrees[[1]] | pi15_ggtrees[[2]] | pi15_ggtrees[[3]]
lowerrow <- pi15_ggtrees[[4]] | pi15_ggtrees[[5]] | pi15_ggtrees[[6]]
patchtitle <- "k15"
FigS3_plot <- (upperrow / lowerrow) + plot_annotation(title = patchtitle) & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
FigS3_plot
ggsave("FigS3.svg", plot = FigS3_plot, width = 10, height = 15, device = svglite)


ew_trees   <- vector("list", 6); ew_ggtrees <- vector("list", 6)
for (i in 1:6) {
  titleme <- paste("A",i,sep = "")
  ew_trees[[i]] <- ReadTntTree(ew[[i]])
  if(inherits(ew_trees[[i]], "multiPhylo")) { ew_trees[[i]] <- consensus(ew_trees[[i]]) } 
  ew_trees[[i]] <- root.phylo(ew_trees[[i]], outgroup = "Dipteris_conjugata")
  
  # Abbreviate tip labels
  ew_trees[[i]]$tip.label <- gsub("^([A-Za-z])[a-z]+_", "\\1_", ew_trees[[i]]$tip.label)
  
  # plot
  ew_ggtrees[[i]] <- ggtree(ew_trees[[i]], ladderize = F, size = 1.4, color="darkgrey") +
    geom_tiplab(size = fsize, offset = 0.0, fontface = "italic") +
    xlim(0, 20) +
    labs(title = titleme) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
  
}
upperrow <- ew_ggtrees[[1]] | ew_ggtrees[[2]] | ew_ggtrees[[3]]
lowerrow <- ew_ggtrees[[4]] | ew_ggtrees[[5]] | ew_ggtrees[[6]]
patchtitle <- "ew"
FigS4_plot <- (upperrow / lowerrow) + plot_annotation(title = patchtitle) & theme(plot.title = element_text(hjust = 0.5, face = "bold"))
FigS4_plot
ggsave("FigS4.svg", plot = FigS4_plot, width = 10, height = 15, device = svglite)

#8.  STEP (OPTIONAL) ALTERNATIVE PLOTTING OF TWO CONTINUOUS VARIABLES ####
ggtree(main_tree, aes(color=body_mass), continuous = 'colour', yscale = "trait") + 
  scale_color_gradient(name = "Body Mass", 
                       low = "blue", high = "red")

main_tree@data$RGA <- main_tree@data$median_trait 

# option 0: two opposite rectangular trees
p1 <- ggtree(main_tree, aes(color = body_mass), size = 1, ladderize = T, right = T) + 
  scale_color_continuous(low = 'blue', high = 'red', name="Body mass") +
  theme_minimal() +
  scale_x_continuous(breaks = seq(0, 125, by = 25),
                     labels = function(x) 125 - x,  # Convert to Ma
                     limits = c(-1, 155))+
  theme(legend.position = "left",
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())   # legend on the left

p2 <- ggtree(main_tree, aes(color = RGA), size = 1, ladderize = T, right = T) + 
  scale_color_continuous(low = 'blue', high = 'red', name="RGA") +
  scale_x_reverse(breaks = seq(0, 125, by = 25),
                  labels = function(x) 125 - x,  # Same time conversion
                  limits = c(155, -1)) +  # Note: limits are reversed too!
  theme_minimal() + 
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "right") # legend on the right

labels <- ggtree(main_tree, alpha=0, ladderize = T, right = T) + geom_tiplab(size=2.95, hjust = 0) + xlim(-1,1)
labels$data$x <- -1

# Place them side by side
p1 + labels + p2 + plot_layout(widths = c(2.4,0.8,2.4))
ggsave(filename = "rgabm.svg", device = "svg", width = 40, height = 25, units = "cm")


# option 1: two opposite rectangular trees
# Left tree (normal orientation)
p1 <- ggtree(main_tree, aes(color = body_mass), size = 1, ladderize = T, right = T) + 
  scale_color_continuous(low = 'blue', high = 'red', name = "Body mass") +
  #scale_color_distiller(palette = "Reds", name = "Body mass")+
  geom_tiplab(align = F, hjust = -0.0025, size = 3) +  # Labels on the right
  scale_x_continuous(breaks = seq(0, 125, by = 25),
                     labels = function(x) 125 - x,
                     limits = c(-1, 155)) +
  theme_minimal() +
  theme(legend.position = "left",
        axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())

# Right tree (reversed orientation) - FIXED
p2 <- ggtree(main_tree, aes(color = RGA), size = 1, ladderize = T, right = T) + 
  scale_color_continuous(low = 'blue', high = 'red', name = "RGA")+
  geom_tiplab(align = F, hjust = 1, size = 3) +  # Labels on the LEFT for reversed tree
  scale_x_reverse(breaks = seq(0, 125, by = 25),
                  labels = function(x) 125 - x,
                  limits = c(155, -1)) +
  theme_minimal() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "right")

# Place them side by side
p1 + p2 + plot_layout(widths = c(1, 1))
ggsave(filename = "rgabm_2.svg", device = "svg", width = 40, height = 25, units = "cm")





#option 2
ggtree(main_tree, aes(color = body_mass),
       continuous = 'colour', yscale = "trait", lineend="round", linejoin="round", size=1, alpha=1) + 
  scale_color_gradient(name = "Body Mass", 
                       low = "blue", high = "red") + 
  geom_tiplab(align = T, size = 2.5, colour="black")+
  theme_minimal() + 
  new_scale_color() +
  geom_tree(data = main_tree, aes(color = RGA), 
            continuous = 'colour', 
            position = position_nudge(x = -0.9),
            alpha = 1,
            size = 1.5,
            lineend = "round",
            linejoin = "round") +
  scale_color_distiller(name = "RGA", 
                        palette = "RdPu",
                        direction = 1,
                        guide = guide_colorbar(override.aes = list(alpha = 1))) +
  theme(axis.line.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank()) +
  scale_x_continuous(breaks = seq(0, 125, by = 25),
                     labels = function(x) 125 - x,
                     limits = c(-1, 155))
