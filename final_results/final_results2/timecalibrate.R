#Load packages
library(phytools)
library(ape)
library(treeio)
library(TreeTools)
library(Claddis)
library(ggtree)
library(tidytree)
library(stringr)
library(ggplot2)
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




setwd("~/gTNT/mydata/spara/final_results/final_results2")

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


#0. STEP - INITIALIZING SOME VARIABLES FOR TIME SCALING ####
vartimer = 10
sampletime = 100

#1. STEP - PREPARING DATA ####
#Open calibrated non-parametric bootstrap replicates from Sterli et al.'s TNT script
#branch lengths here actually are discarded
optimal_tree <- ReadTntTree("5dep.tre")
suboptimal_trees <- ReadTntTree("suboptimalDEP_5.tre")


# checks whether I have one or multiple trees in "optimal_tree"
if (inherits(optimal_tree, "multiPhylo"))
  {
  cat("The object is of class 'multiPhylo' -- a strict consensus is computed \n")
  
  #Establish a consensus tree, to function as reference
  reference_tree <- consensus(allreplicates, rooted = TRUE)
  
  } else if (inherits(optimal_tree, "phylo"))
    { cat("The object is of class 'phylo' -- no strict consensus computed \n")
      reference_tree <- optimal_tree} else { stop("The object is neither 'phylo' nor 'multiPhylo'.\n") }

# all individual trees
  allreplicates <- c(optimal_tree, suboptimal_trees)

#The max-minFAD (or FAD-LAD) matrix
#check that tiplabels and names in FAD match
  FAD <- read.csv("FAD.csv", header=T, row.names=1)
  macheado <- match(reference_tree$tip.label, rownames(FAD)) 
  excludeme <- NULL
  for(x in 1:length(macheado)) {if(is.na(macheado[x])) excludeme <- append(excludeme, x, after = length(excludeme))}

  if(!is.null(excludeme))
    {macheado <- macheado[-c(excludeme)]}
  
  FAD <- FAD[macheado,]

  for(x in 1:nrow(FAD)) {if(FAD$FAD[x] < 6) FAD$FAD[x] <- 0}
  rangeCont <- as.matrix(FAD)

#Plot reference
reference_tree_tibble <- as_tibble(reference_tree)
reference_tree_tibble$median_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$min_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$max_age <- vector(mode = "logical", length = nrow(reference_tree_tibble))
reference_tree_tibble$branch.length <- vector(mode = "logical", length = nrow(reference_tree_tibble))
plot((as.phylo(reference_tree_tibble))); nodelabels(cex=0.75, frame = "none"); tiplabels(cex=0.75, frame = "none")


#2. STEP - TIME-SCALING INDIVIDUAL TREES ####
#Time-scale with timePaleoPhy each tree found in "optimal_tree" and "suboptimal_trees"
#This will return optimal and suboptimal trees (replicates) with root time and branch lengths.
#Such replicates are then used to estimate node ages in the reference tree
#using "dateNodes" and the respective root time.
dated_trees <- NULL
for (i in 1:length(allreplicates)) {
    tree_i <- allreplicates[[i]]
    tree_i_dated <- timePaleoPhy(tree = tree_i,
                                 ntrees = sampletime, 
                                 randres = F, 
                                 vartime = vartimer,
                                 dateTreatment = "minMax",
                                 timeData = rangeCont, 
                                 type = "equal", 
                                 plot = F)

    dated_trees <- append(dated_trees, tree_i_dated, after = length(dated_trees))
}
#Create a list of tibbles, where each tibble is a dated tree
dated_trees_tibbled <- vector(mode = "list", length = length(dated_trees))
for (z in 1:length(dated_trees_tibbled)) {
  dated_trees_tibbled[[z]] <- as_tibble(dated_trees[[z]])
  dated_trees_tibbled[[z]][["nodeages"]] <- dateNodes(tree = dated_trees[[z]])
  dated_trees_tibbled[[z]][["nodeages"]] <- round(dated_trees_tibbled[[z]][["nodeages"]], digits = 3)
  dated_trees_tibbled[[z]][["nodeages"]] <- as.vector(dated_trees_tibbled[[z]][["nodeages"]])
}

#Now time-scale only the optimal trees to compute consensus edge.lengths in the reference tree
optimal_dated <- NULL
if(inherits(optimal_tree, "phylo")){
  
  tree_i_optimal <- optimal_tree
  tree_i_dated_optimal <- timePaleoPhy(tree = tree_i_optimal,
                                       ntrees = sampletime, 
                                       randres = F, 
                                       vartime = vartimer,
                                       dateTreatment = "minMax",
                                       timeData = rangeCont, 
                                       type = "equal", 
                                       plot = F)
  optimal_dated <- append(optimal_dated, tree_i_dated_optimal, after = length(optimal_dated))
  
} else if(inherits(optimal_tree, "multiPhylo")) {
  
  for (i in 1:length(optimal_tree)) {
    tree_i_optimal <- optimal_tree[[i]]
    tree_i_dated_optimal <- timePaleoPhy(tree = tree_i_optimal,
                                         ntrees = sampletime, 
                                         randres = F, 
                                         vartime = vartimer,
                                         dateTreatment = "minMax",
                                         timeData = rangeCont, 
                                         type = "equal", 
                                         plot = F)
    optimal_dated <- append(optimal_dated, tree_i_dated_optimal, after = length(optimal_dated))}
  
}
consedges <- consensus.edges(optimal_dated)




final_mat <- NULL
for (j in 1:length(dated_trees)) {
  temporal_mat <- vectoreame(dated_multiphylo_list = dated_trees, dated_multiphylo_tibble = dated_trees_tibbled,
                             reference_phylo = reference_tree, reference_tibble = reference_tree_tibble, A = j)
  final_mat <- cbind(final_mat, temporal_mat)
}

# Remove columns with names matching "node.X" and "ages.X"
final_branch.lengths <- final_mat[, !grepl("^node\\..*$", colnames(final_mat))]
final_branch.lengths <- final_branch.lengths[, !grepl("^ages\\..*$", colnames(final_branch.lengths))]
# Estimate median of branch lengths as final columns
final_branch.lengths <- cbind(final_branch.lengths, NA)
colnames(final_branch.lengths)[ncol(final_branch.lengths)] <- "branch.length"
for (yy in 1:nrow(final_branch.lengths)) {
  final_branch.lengths[yy,ncol(final_branch.lengths)] <- median(unname(unlist(final_branch.lengths[yy,1:ncol(final_branch.lengths)])),
                                                                    na.rm = T) 
}

reference_tree_tibble <- cbind(reference_tree_tibble, final_mat)

# Remove columns with names matching "node.X" and "branch.length.X"
reference_tree_tibble <- reference_tree_tibble[, !grepl("^node\\..*$", colnames(reference_tree_tibble))]
reference_tree_tibble <- reference_tree_tibble[, !grepl("^branch\\.length\\..*$", colnames(reference_tree_tibble))]

# Estimate median values from ages, minimum and maximum ages and median branch lengths
for (ii in 1:nrow(reference_tree_tibble)) {
  
  #Ages:
  reference_tree_tibble$median_age[ii] <- median(unname(unlist(reference_tree_tibble[ii,8:ncol(reference_tree_tibble)])),
                                                 na.rm = T)
  reference_tree_tibble$min_age[ii] <- min(unname(unlist(reference_tree_tibble[ii,8:ncol(reference_tree_tibble)])),
                                           na.rm = T)
  reference_tree_tibble$max_age[ii] <- max(unname(unlist(reference_tree_tibble[ii,8:ncol(reference_tree_tibble)])),
                                           na.rm = T)

}



#Tibble to plot later on
main_tibble <- reference_tree_tibble[,1:6]
main_tibble <- cbind(main_tibble,final_branch.lengths[,ncol(final_branch.lengths)])
colnames(main_tibble)[ncol(main_tibble)] <- "branch.length"
#Create ranges from min and max ages
range_string <-  list()
for (x in 1:nrow(main_tibble)) {
  
    range_string[[x]] <- c(main_tibble$min_age[[x]], main_tibble$max_age[[x]])

}
cols_to_delete <- c("min_age", "max_age")
main_tibble <- main_tibble[,!colnames(main_tibble) %in% cols_to_delete]
main_tibble$range <- range_string

main_tibble <- as_tibble(main_tibble)
write.nexus(consedges, file = "temporal.temp")
main_tree <- as_tibble(read.nexus("temporal.temp"))
main_tree$median_ages <- main_tibble$median_age
main_tree$range <- main_tibble$range
main_tree <- as.treedata(main_tree)


f3 <- ggtree(main_tree, layout = "rectangular", 
             ladderize=TRUE,
             right=TRUE,
             size=1,
             color="#333333")+
  geom_range(range = 'range', colour='red', size=1.75, alpha=0.3)+
  geom_tiplab(size=4.5, offset = 3)+
  coord_geo(xlim=c(-125,Ntip(main_tree)+1), ylim=c(.5,Ntip(main_tree)), expand=T,
            dat = list("eras", "periods", "epochs"), abbrv = list(F, F, T), 
            skip = c("Pliocene", "Pleistocene", "Holocene","Quaternary"),
            pos = list("top", "top", "top"),
            alpha = 1, height = unit(0.75, "line"),
            rot = 0, size = 2.5, neg = TRUE) +
  scale_x_continuous(breaks=seq(-125,0,25), labels=abs(seq(-125,0,25)),
                     expand = expansion(mult = 0))+theme_tree2();revts(f3)




# Extract LTT data
lttapost <- ltt.plot.coords(main_tree@phylo)

# Ensure time is positive
lttapost[, 1] <- lttapost[, 1] * (-1)
colnames(lttapost) <- c("apost_time", "apost_ltt")
lttapost <- lttapost[lttapost[,1] <= 120, ]
lttapost <- as.data.frame(lttapost)

# Assuming your dataframe is called combined_paleodata_ltt
ggplot(combined_paleodata_ltt, aes(x = apost_time, y = apost_ltt)) +
  geom_line(color = "blue", linewidth = 1) +  # Line for apost_ltt
  geom_point(color = "blue") +  # Points for apost_ltt
  labs(
    x = "Apost Time",
    y = "Apost LTT",
    title = "Apost LTT vs Apost Time"
  ) +
  theme_minimal()+scale_x_reverse()

# Read paleoclimate data
paleodata <- read.csv("PhanDA_GMSTandCO2_percentiles.csv", header = TRUE, sep = ",")
paleodata <- paleodata[, (names(paleodata) %in% c("AverageAge", "GMST_05", "GMST_50", "GMST_95"))]
colnames(paleodata)[1] <- "clim_time"
paleodata <- paleodata[paleodata[,1] <= 120, ]
paleodata <- paleodata %>% arrange(desc(clim_time))

# Plotting GMST_50 with a ribbon for GMST_05 and GMST_95
ggplot(combined_paleodata_ltt, aes(x = clim_time)) +
  geom_ribbon(aes(ymin = GMST_05, ymax = GMST_95), fill = "lightblue", alpha = 0.5) +  # Ribbon for GMST_05 and GMST_95
  geom_line(aes(y = GMST_50), color = "blue", linewidth = 1) +  # Line for GMST_50
  geom_point(aes(y = GMST_50), color = "blue") +  # Points for GMST_50
  labs(
    x = "Clim Time",
    y = "GMST",
    title = "GMST 50 with Confidence Interval"
  ) +
  theme_minimal()+scale_x_reverse()

# Ensure time variables as numbers
lttapost$apost_time <- as.numeric(lttapost$apost_time)
paleodata$clim_time <- as.numeric(paleodata$clim_time)

# Calculate how many NA rows to add
na_rows_to_add <- nrow(lttapost) - nrow(paleodata)

# Create a DataFrame of NA rows with the same structure
na_rows <- data.frame(clim_time = rep(NA, na_rows_to_add), 
                      GMST_05 = rep(NA, na_rows_to_add),
                      GMST_50 = rep(NA, na_rows_to_add),
                      GMST_95 = rep(NA, na_rows_to_add))

na_rows$clim_time <- as.numeric(na_rows$clim_time) 

# Combine the original dataframe with the NA rows
paleodata <- rbind(paleodata, na_rows)

# Combining with merged_ltt
combined_paleodata_ltt <- merge(lttapost, paleodata, all = TRUE)


# Reshape data for plotting
paleoltt_long_data <- combined_paleodata_ltt %>%
  pivot_longer(
    cols = c(apost_ltt, GMST_50),
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(time = apost_time)

# Create a separate dataset for geom_ribbon
paleo_ribbon_data <- combined_paleodata_ltt %>%
  select(apost_time, GMST_05, GMST_50, GMST_95) %>%
  drop_na()
colnames(paleo_ribbon_data)[1]  <- "clim_time"
#rename(clim_time = apost_time)



# Define a function to rescale GMST values relative to LTT values
gmst_rescale <- function(x) {(x - min(paleoltt_long_data$value, na.rm = TRUE)) / 
    (max(paleoltt_long_data$value, na.rm = TRUE) - min(paleoltt_long_data$value, na.rm = TRUE)) *
    (max(paleodata$GMST_50, na.rm = TRUE) - min(paleodata$GMST_50, na.rm = TRUE)) + 
    min(paleodata$GMST_50, na.rm = TRUE)}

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
       y = "Lineages Through Time",
       color = "Variable") +
  #scale_y_continuous(
  #  sec.axis = sec_axis(~ gmst_rescale(.), name = "Global Mean Surface Temperature (°C)")
  #) +
  xlim(12, 300) +  
  coord_geo(xlim = c(300, 12), 
            size = 1.5, 
            height = unit(0.8, "line")) + scale_x_reverse(); LTT



# - NOW PLOT EVERYTHING TOGETHER - #
CF_LTT <- CFtt + LTT + plot_layout(nrow = 2)
ggsave(filename = "CF-LTT.svg", device = "svg", plot = CF_LTT, height = 25, width = 20, units = "cm")
