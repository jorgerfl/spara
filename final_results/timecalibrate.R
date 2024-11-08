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

plotmytree <- function(phylo_tree) {
    if(!inherits(phylo_tree, "phylo")){
      stop("No phylo object\n")
    }
  
    figure <- ggtree(phylo_tree, layout = "rectangular", 
                 ladderize=TRUE,
                 right=TRUE,
                 size=1,
                 color="#333333")+
      geom_range(range = 'range', colour='red', size=1.75, alpha=0.25)+
      geom_tiplab(size=3, offset = 3)+
      coord_geo(xlim=c(-500,Ntip(phylo_tree)+25), ylim=c(0.5,Ntip(phylo_tree)), expand=T,
                dat = list("eras", "periods", "epochs"), abbrv = list(T, T, T), 
                skip = c("Pliocene", "Pleistocene", "Holocene","Quaternary"),
                pos = list("top", "top", "top"),
                alpha = 1, height = unit(.75, "line"),
                rot = 0, size = 1.75, neg = TRUE) +
      scale_x_continuous(breaks=seq(-500,0,50), labels=abs(seq(-500,0,50)))+
      theme_tree2()
    
    return(figure)
}

#0. STEP - INITIALIZING SOME VARIABLES FOR TIME SCALING ####
vartimer = 1000
sampletime = 10

#1. STEP - PREPARING DATA ####
#Open calibrated non-parametric bootstrap replicates from Sterli et al.'s TNT script
#branch lengths here actually are discarded
optimal_tree <- ReadTntTree("15dep.tre")
suboptimal_trees <- ReadTntTree("suboptimalDEP_15.tre")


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

#This is the max-minFAD matrix
  FAD <- read.csv("FAD.csv", header=T, row.names=1)
  rangeCont <- as.matrix(FAD)

#Plot reference
reference_tree_tibble <- as_tibble(reference_tree)
plot((as.phylo(reference_tree_tibble))); nodelabels(cex=0.75, frame = "none"); tiplabels(cex=0.75, frame = "none")


#2. STEP - TIME-SCALING INDIVIDUAL TREES ####
#Time-scale with timePaleoPhy each tree found in "optimal_tree" and "suboptimal_trees"
#This will return optimal and suboptimal trees (replicates) with root time and branch lengths.
#Such replicates are then used to estimate node ages in the reference tree
#using "dateNodes" and the respective root time.
dated_trees <- NULL
#for (i in 1:length(allreplicates)) {
for (i in 1:1) {
    tree_i <- allreplicates[[i]]
    tree_i_dated <- timePaleoPhy(tree = tree_i,
                                 ntrees = sampletime, 
                                 randres = F, 
                                 vartime = 10,
                                 dateTreatment = "minMax",
                                 timeData = rangeCont, 
                                 type = "equal", 
                                 plot = F)
          
      dated_trees <- append(dated_trees, tree_i_dated, after = length(dated_trees))
    

}



#KEEP WORKING:
tib1 <- reference_tree_tibble
for (z in 1:2) {
  cat("z", z, "\n")
  coso <- as_tibble(tree_i_dated[[z]])
  colnames(coso) <- paste(colnames(coso), z, sep = ".")
  #print(coso)
  
  tib1 <- bind_rows(tib1, coso)
}



#Node ages, for all the replicates, are saved in 'nodeages'.
#Note that in "nodeages" ncol = ("allreplicates" * iterations in timePaleoPhy)
#From "nodeages" you can take the min and max for each node and add them to a tibble.
#Again, not all nodes in "nodeages" are found in the reference tree
bootrep <- NULL
counterA = 0
nodeages <- matrix(data = NA,
                   nrow = length(allreplicates[[1]][["tip.label"]])+allreplicates[[1]][["Nnode"]],
                   ncol = (length(allreplicates) * sampletime))
for (i in 1:length(allreplicates)) {
  temp <- allreplicates[[i]]
  tempB <- timePaleoPhy(temp,
                        ntrees = sampletime,
                        randres = F,
                        vartime = 10,
                        dateTreatment = "minMax",
                        timeData = rangeCont,
                        type = "equal",
                        plot = F) #tmpB has now ntrees replicates 
  
  
  for (j in 1:length(tempB)) {
    counterA = counterA + 1
    tempC <- tempB[[j]]
    roottiming = tempC$root.time
    nodeages[,counterA] <- round(dateNodes(tempC, rootAge = roottiming),
                                 digits = 3)
    bootrep <- append(bootrep, tempC, after = length(bootrep) )
  }
} #Output here "nodeages" and "bootrep". The former has node ages for all trees, the latter has the trees



#3. STEP - FINDING EQUIVALENT NODES IN IND. TREES RELATIVB TO THE REFERENCE TREE ####
#Because not all the nodes in the individual trees are found in the reference (i.e., the tibble)
#it is necessary to find which nodes in "nodeages" correspond to the actual nodes in the reference.
#Now, using the reference tree, the non-equivalent nodes among replicates
#(and iterations from paleotree) will be discarded from "nodeages".
#The idea is to use a matrix to save the indexes of the equivalent nodes ("nodequivalence")
#The first column in "nodequivalence" is the node indexes in the reference tree

#Initializing variables:
noduli <- unique(reference_tree[["edge"]][,1])
nodequivalence <- matrix(data = NA,
                         nrow = length(noduli),
                         ncol = 1 + (length(allreplicates) * sampletime))
nodequivalence[,1] <- noduli #indexes in the ref. tree

#ancestor node indexes for a given set of tips
mrca_in_bur <- vector(mode = "numeric", length = length(bootrep)) 

for (y in 1:length(noduli)) { #looping through nodes in ref. tree
  
  #if it is an inner node, subtracts the descendants tips
  if(noduli[y] > length(reference_tree$tip.label) ){
    
    tipsnum <- Descendants(reference_tree, noduli[y], type = "tips")
    listax <- reference_tree_tibble$label[tipsnum[[1]]]
    
    for (x in 1:length(bootrep)) { #looping through replicates
      
      mrca_in_bur[x] <- find_mrca(listax, bootrep[[x]])
      
    }
    nodequivalence[y,2:ncol(nodequivalence)] <- mrca_in_bur
  }
}



#4. STEP - FINDING AGES IN EQUIVALENT NODES (RELATIVE TO REF. TREE) AND ESTIMATING MEDIAN AND RANGES ####
#Traverse the reference tree (using the first column of "nodequivalence") searching for
#ages across replicates stored in "nodeages" (1:ncol(nodeages)) but keeping track of the
#equivalent node in the replicate in question (stored in "nodequivalence" as "2:ncol(nodequivalence)").
#Check for oldest and youngest ages, and estimate median ages from "nodeages", where the
#row numbers are the nodes in the replicate trees.

#"ageequivalence" saves ages for equivalent nodes across replicates (relative to ref. tree)
ageequivalence <- matrix(data = NA, nrow = nrow(nodequivalence), ncol = ncol(nodequivalence))
nodemin <- vector(mode = "numeric", length = nrow(nodequivalence))
nodemax <- vector(mode = "numeric", length = nrow(nodequivalence))
#catext <- file("text.txt")
#cat("OUTPUT\n", file = catext, fill = T);close(catext)
for (i  in 1:nrow(nodequivalence)) {
  
  #node in reference tree
  nodeinreference = nodequivalence[i,1] 
  
  for (j in 2:ncol(nodequivalence)) {
    #node in replicate tree (j >= 2), equivalent to node 'nodeinreference'
    nodinburtree = nodequivalence[i,j]
    #nodinburtree = nodequivalence[nodeinreference,j]
    
    ageequivalence[i, j] <- nodeages[nodinburtree, (j-1)]
  }
}

#Saving the median age across replicates in the very first column
for (ii in 1:nrow(ageequivalence)) {
  ageequivalence[ii, 1] <- median(ageequivalence[ii, 2:ncol(ageequivalence)])
}

#Adding two columns, the maximum and minimum across replicates 
ageequivalence <- cbind(ageequivalence, c(nodemax))
ageequivalence <- cbind(ageequivalence, c(nodemin))

#Saving maximum and minimum values
for (iii in 1:nrow(ageequivalence)) {
  ageequivalence[iii, ncol(ageequivalence)-1] <- max(ageequivalence[iii, 2:ncol(ageequivalence)-2])
}
for (iv in 1:nrow(ageequivalence)) {
  ageequivalence[iv, ncol(ageequivalence)] <- min(ageequivalence[iv, 2:ncol(ageequivalence)-2])
}


#Creating "fillers" to add columns to the ref. tree tibble
filler_tip_age <- vector(mode = "numeric", length = length(reference_tree$tip.label))
filler_nodes <- c(filler_tip_age, ageequivalence[,1]) 
filler_maxnodes <-  c(filler_tip_age, ageequivalence[,ncol(ageequivalence)-1])
filler_minnodes <-  c(filler_tip_age, ageequivalence[,ncol(ageequivalence)])

reference_tree_tibble$median_age <- filler_nodes

#The FAD matrix might have rows in a different order from that of the tibble
#so let's rearrange it accordingly
vectornamed <- reference_tree_tibble$label[1:length(reference_tree$tip.label)]
FAD <- FAD[match(vectornamed, rownames(FAD)), , drop = FALSE]

#Get the median age for the tips using the FAD 
for (w in 1:nrow(reference_tree_tibble)) {
  
  if(w <= length(reference_tree$tip.label)) {
    
    reference_tree_tibble$median_age[[w]] <- median(c(FAD[w,][[1]], FAD[w,][[2]]))
  }
  
}


#Get the ranges for the tips from the FAD
range_string <-  list()
counter = length(reference_tree$tip.label)+1
for (x in 1:length(filler_nodes)) {
  
  if(x > length(reference_tree$tip.label)){
    range_string[[x]] <- c(filler_maxnodes[[x]], filler_minnodes[[x]])
    
  } else {
    
    
    range_string[[x]] <- c(FAD[x,][[1]], FAD[x,][[2]])
  }
}
reference_tree_tibble$range <- range_string
#At this point, reference_tree_tibble should have median node ages and 
#age ranges as a list double vectors of length two
#branch lenghts are missing, though





#5. STEP - PROCESSING AND PLOTTING (FIG. 3) ####



#The variable "tpp" will save a single topology taken from the BUR trees as saved
#in "allreplicates". In "tpp", there are "ntrees" replicates with randomly inferred 
#branch lengths and root time, estimated on the basis of FAD-LAD and vartime
#consen_tree <- consensus.edges(allreplicates, method = c('mean.edges', 'least.squares'))

#Get branch lenghts for the ref tree from the FAD by time-scaling
consen_tree <- reference_tree 

tpp <- timePaleoPhy(consen_tree, ntrees = 10,
                    randres = F, vartime = sampletime,
                    dateTreatment = "minMax",
                    rangeCont,
                    type = "equal",
                    plot = F) 


#Summary of branch lengths found in "tpp"
sumtree <- consensus.edges(tpp, method = "mean.edge")


#Export, "re-read" the summary tree and transform to tibble
write.nexus(sumtree, file = "temporal_tree.temp")
datedtree <- read.nexus("temporal_tree.temp")
tibbleame <- as_tibble(datedtree)

#Adding columns from the ref tibble
tibbleame$median_ages <- reference_tree_tibble$median_age
tibbleame$range <- reference_tree_tibble$range
#Now I have got branch lengths, median ages and ranges

#plot 
moiche <- as.treedata(tibbleame)
f3 <- ggtree(moiche, layout = "rectangular", 
             ladderize=TRUE,
             right=TRUE,
             size=1,
             color="#333333")+
  geom_range(range = 'range', colour='red', size=1.75, alpha=0.25)+
  geom_tiplab(size=3, offset = 3)+
  coord_geo(xlim=c(-500,Ntip(moiche)+25), ylim=c(0.5,Ntip(moiche)), expand=T,
            dat = list("eras", "periods", "epochs"), abbrv = list(T, T, T), 
            skip = c("Pliocene", "Pleistocene", "Holocene","Quaternary"),
            pos = list("top", "top", "top"),
            alpha = 1, height = unit(.75, "line"),
            rot = 0, size = 1.75, neg = TRUE) +
  scale_x_continuous(breaks=seq(-500,0,50), labels=abs(seq(-500,0,50)))+
  theme_tree2();revts(f3)


#6. STEP - PROCESSING AND PLOTTING (FIG. 4) ####
#plot(as.phylo(moiche));nodelabels(cex=0.5, frame="none");tiplabels(cex=1, frame = "none", col = "red")
vec <- unlist(c(Descendants(as.phylo(moiche), node = c(98, 106,130), type = "tip"), 36, 37, 69, 70))

#Dropping tips
cropped <- DropTipPhylo(as.phylo(moiche), vec)
croppedtd <- as.treedata(cropped)

#Saving for mapping in TNT
write.beast(croppedtd, file = "croppedtd.tre")


#f4 <- ggtree(croppedtd, layout = "rectangular", 
#             ladderize=TRUE,
#             right=TRUE,
#             size=1,
#             color="#333333")+
#geom_range(range = 'range', colour='red', size=1.75, alpha=0.25)+
#  geom_tiplab(size=3, offset = 3)+
#  coord_geo(xlim=c(-500,Ntip(croppedtd)+25), ylim=c(0.5,Ntip(croppedtd)), expand=T,
#            dat = list("eras", "periods", "epochs"), abbrv = list(T, T, T), 
#            skip = c("Pliocene", "Pleistocene", "Holocene","Quaternary"),
#            pos = list("top", "top", "top"),
#            alpha = 1, height = unit(.75, "line"),
#            rot = 0, size = 1.75, neg = TRUE) +
#  scale_x_continuous(breaks=seq(-500,0,50), labels=abs(seq(-500,0,50)))+
#  theme_tree2();revts(f4)

#The actual characters are two characters linked with the "xlink" command in TNT
#bapalclad <- ReadTntCharacters("bapalclad.tnt")

#Tibble the cropped tree
croppedtd_tib <- as_tibble(croppedtd)
plot(as.phylo(croppedtd_tib));nodelabels(cex=0.5, frame = "none")

#Reorder the matrix columns
#vectornamed <- croppedtd_tib$label[1:length(croppedtd@phylo$tip.label)]
#bapalclad <- bapalclad[match(vectornamed, rownames(bapalclad)), , drop = FALSE]

#Add an empty column to include states as mapped by TNT
annotate_tib <- vector(mode = "character", length = nrow(croppedtd_tib))
croppedtd_tib$map <- annotate_tib

#Edit empty column
#Eleven nodes are to be edited
croppedtd_tib$map[44] <- "short stalk"
croppedtd_tib$map[38] <- "inapplicable"
croppedtd_tib$map[36] <- "sessil"
croppedtd_tib$map[35] <- "nonbranched stalk \n or short stalk \n or sessil"
croppedtd_tib$map[31] <- "nonbranched stalk"
croppedtd_tib$map[27] <- "inapplicable"
croppedtd_tib$map[23] <- "branched stalk"
croppedtd_tib$map[21] <- "short stalk"
croppedtd_tib$map[14] <- "?"
croppedtd_tib$map[12] <- "sessil"
croppedtd_tib$map[9] <- "short stalk"
croppedtd_tib$map[8] <- "nonbranched stalk"
croppedtd_tib$map[6] <- "short stalk \n or sessil"




#Transform and plot
croppedtd_tib <-  as.treedata(croppedtd_tib)
croppedtd_tib@phylo$tip.label <- rectiplab <- c("R_sandaolingensis†",
                                                "R_ferganica†",
                                                "R_fluitans",           
                                                "C_fimbriata",
                                                "C_coriandrina",
                                                "C_kurtzii†",      
                                                "C_conicum",
                                                "S_alpina",
                                                "A_pinguis",         
                                                "P_quadrata",
                                                "W_denudata",
                                                "T_hypophylla",      
                                                "D_hirsuta",
                                                "M_cyathodoides†",
                                                "R_hemisphaerica",
                                                "A_tenella",
                                                "C_tenerum",
                                                "M_elegans†",      
                                                "M_polymorpha",
                                                "R_parisii",
                                                "M_sphaerocarpus",  
                                                "S_texanus",
                                                "N_mirabilis",
                                                "B_huolinhensis†",    
                                                "B_pusilla",
                                                "M_sharonae†")
svglite("f5.svg", width = 11, height = 6)
f5 <- ggtree(croppedtd_tib,
             ladderize=TRUE,
             right=TRUE,
             size=1,
             color="#333333") +
  geom_text(aes(x=branch, label=map), size=3, 
            vjust=-.3, hjust=1.1, color="darkgreen")+
  geom_tiplab(size=3, offset = 3)+
  coord_geo(xlim=c(-500,Ntip(croppedtd_tib)+25), ylim=c(0.5,Ntip(croppedtd_tib)), expand=T,
            dat = list("eras", "periods", "epochs"), abbrv = list(T, T, T), 
            skip = c("Pliocene", "Pleistocene", "Holocene","Quaternary"),
            pos = list("top", "top", "top"),
            alpha = 1, height = unit(.75, "line"),
            rot = 0, size = 1.75, neg = TRUE) +
  scale_x_continuous(breaks=seq(-500,0,50), labels=abs(seq(-500,0,50)))+
  theme_tree2();revts(f5)
dev.off()