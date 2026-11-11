README -- _Babot et al_

*FOLDERS AND FILES*

The folder ./BEA/ includes four folders "holoclemensia_const", "holoclemensia_float", "calibrate_and_plot" and "BM".

The main folder contains:
- "probor26.tnt" -> dataset in TNT format, including character names.
- "probor_searches.tnt" -> TNT script to automate analyses.
- "dependencies.run" -> TNT file with the dependencies using the xlinks format (see help in TNT with xlinks?)
- "comp.run" -> TNT script to compute RF distances
- "SEARCHES_OUTPUT_*0.log" -> output log files from the analyses under equal and extented implied weighting and constraining Holoclemensia within Metatheria

Both "holoclemensia_const" and "holoclemensia_float" include:
- optimal tree files inferred under each condition
- subtopimal tree files inferred under each condition
- (reduced) consensus tree files under each condition
- (reduced) resampling tree files under each contidion 

Except for the "resampling" tree files, which are in newick format, trees are in "plain" parenthetic format.
Tree file names are indicate type of weighting approach and strength, and whether dependencies were included or not:
- "EW": equal weighting

- "eIW": extended implied weighting

- "dep": dependencies included

- "nodep": dependencies excluded

- "k*i*": the strength of the weighting function given by number *i*

Analyses included in **holoclemensia_const** were performed by constraining the Metatheria with Holoclemensia_texana as a member of the clade (see details in the manuscript). In the TNT script probor_searches.run, this is:

"force + [{Dasyuromorpha}] [{Metatheria}];" (see help in TNT with "force?")

Analyses in **holoclemensia_float** constrained the monophyly of Metatheria while allowing Holoclemensia_texana to float across the tree (see details in the manuscript). In the TNT script probor_searches.run, this is:

"force + [{Dasyuromorpha}] [{Metatheria_excluding_Holoclemensia} (Holoclemensia_texana)];" (see help in TNT with "force?")

The folder *calibrate_and_plot* includes:
- "script_to_date.R" -> the R script to calibrate and plot trees, and associated figures (e.g., LTT and RF heatmaps).
- input files:

	. "annot.tre" -> an annotated newick tree with min, max and mean Body Mass and RGA values (see "BM"). This tree (with branch lengths set to 1) is read by the R script and employed to annotate the actual calibrated tree with branches corresponding to time (see comments in the R script).

	. "fossil_table.csv" -> a csv file with terminals and their respective FAD-LAD ranges, and BM and RGA values. This file is employed by the R script to calibrate the trees (using the FAD-LAD ranges).

	. "PhanDA_GMSTandCO2_percentiles.csv" -> a comma-separated table with Global Mean Surface Temperature across 485 Ma (Judd et al., 2025). This file is used by the R script to plot LTT along with GMST values through time.

	. "date_res.Rdata" -> R data with objects and functions.

The folder *BM* includes a single file "bm.tnt" which consists of dataset with four "characters" (FAD, LAD, BM, RGA) and a TNT script immediately after the main dataset (see comments in the script and the description below).  


Workflow was:

Perform tree searches (probor_searches) -> perform ancestral character states reconstructions (bm.tnt) -> compare optimal topologies under each analysis (comp.run) -> calibrate and plot (script_to_date)

*PROBOR_SEARCHES*

In TNT, the script is run from the command line (or prompt) giving three arguments, and right after the main dataset is read: "proc probor26.tnt; run probor_searches.run X Y Z;".

Argument X can take two values:
	0- constrains the monophyly of Metatheria with Holoclemensia included 
	1- constrains the monophyly of Metatheria but Holoclemensia is allow to float across the tree 

Argument Y can take two values:
	0- runs tree searches under equal weighting
	1- runs tree searches under extednded implied weighting

Argument Z can take two values: runs in parallel (1) or not (0). 

For details, check comments within the script.

NB. Our analyses were run in a Linux machine. Tree searches under extended implied weighting and using dependencies crashed in machines with TNT mac versions. Tree searches in Windows machines were not attempted.


*BM SCRIPT*

The script (starting in line 72 of bm.tnt) estimates ancestral character states for characters 2 (BM) and 3 (RGA). Optimisations often lead to ambiguous nodes, so that for a single tree (with more than one ambigously optimised node) there might be multiple combinations of ancestral character states. The script traverses the tree of reference (command *travtree*, see "travtree?" in TNT) and loops across reconstructions (using the commad *iterrecs*, see help in TNT with "iterrecs?"). At each iteration, the reconstructed state is saved to a user variable for a internal node i (*mean_bm[i]* or *mean_rga[i]*) and checks whether the saved state is higher or lower than the maximum and minimum values set so far (*min_bm[i]*, *min_rga[i]*, *max_bm[i]*, *max_rga[i]*). Afterwards, the script reads a resampling tree (in newick format) with support values as node labels. Values from rga and bm arrays are intergrated along with the support values into the topology of the "resampling tree" topology. This annotated is finally exported as a nweick tree ("annot.tre"). Note that, in order to be properly read by R, "annot.tre" must be manually edited or else read and resaved by other software (e.g., Figtree). Thus, the file "annot.tre" contains a non-calibrated topology whose clades are then matched with those of the calibrated tree in R.

*COMP*

The script computes Robinson-Foulds distance (RF) between topology groups generated under each analytical condition (see main manuscript). It opens all the tree files generated by probor_searches and creates a tree group for each of them. It then loops across trees in each tree group and performs pairwise RF comparisons; the average RF distance between tree groups is computed and saved in a csv file ("comparison_RF.csv"), which is read in R to plot a pairwise RF heatmap.

*SCRIPT_TO_DATE*

The R script performs an a posteriori time calibration implemented in the *paleotree* package (Bapst, 2012). In our analyses, we time calibrate both the optimal and the suboptimal trees inferred under extended implied weighting with a strong concavity (5). This  calibration was performed by using the "minimum branch length" (mbl) option, which adds a minimum branch length to branches below a certain threshold (Laurin, 2004). This minimum branch length (set in "vartime") is commonly a fixed value (e.g., Wang and Lloyd, 2016). However, since setting a specific vartime is arbitrary, we explored multiple vartime values, each randomly drawn from a normal distribution with mean 'vartime_mean' (1.5) and SD "vartime_sd_val" (0.25). Each vartime was then employed to calibrate a given topology, whether optimal or suboptimal. Node ages were primarily determined by using FAD values and extending terminal branches to the respective LAD values, using the "firstLast", "add_terminal" and "inc_term_adj" options in the function "timePaleoPhy" (Bapst, 2012). In turn, a given topology is time-calibrated 100 times -each time with a vartime randomly drawn from the normal distribution. Thus, the complete set of time-calibrated topologies entail 100 replicates of the optimal topology and 100 of each of the 10 subtopmal topologies. Bars around node ages reflect then the age variability across vartimes (drawn from the normal distribution) and uncertainty in fossil placement (as given by the suboptimal topologies); under "firstLast", the FAD age is always employed across iterations.

In addition, note that the script gives the user the possibility of easily shifting to other strategies:

==== *********** EXAMPLE CALLS (or use the dating_mode switch) *********** =======

 1. Basic, minMax (random tip dates; bars show tip-date + topology uncertainty)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime = 3)

 2. minMax with explicit settings
    typedate   : time-scaling method ("mbl", "equal", "basic")
    vartime    : minimum branch length in Myr 
    sampletime : replicates per topology 
    max_attempts: retries if any tip falls outside its FAD-LAD range
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   typedate     = "mbl",
                                   vartime      = 3,
                                   sampletime   = 70,
                                   max_attempts = 10)

 3. firstLast with add.term and inc.term.adj (deterministic; 11 trees,
    sampletime is ignored, no retries; bars show topology uncertainty only)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime        = 3,
                                   date_treatment = "firstLast",
                                   add_terminal   = TRUE,
                                   inc_term_adj   = TRUE)

 4. Constrain the root and one clade (minimum ages in Ma)
 resultado <- dated_tree_iterative(
   my_processed_data = my_processed_data,
   vartime           = 3,
   node_constraints  = list(
     list(taxa = "root", age = 100),
     list(taxa = c("Taxon_A", "Taxon_B"), age = 20)
   ))

 5. Collapse ALL ranges to midpoints (tips fixed; very small bars under minMax)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime       = 3,
                                   midpoint_taxa = "all")

 6. Collapse only some taxa (e.g. poorly constrained ranges)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime       = 3,
                                   midpoint_taxa = c("Taxon_A", "Taxon_B"))

 7. Different outgroup and removal of wildcard taxa AFTER dating
    Wildcards are included during the calibration but dropped before matching and plotting.
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime   = 3,
                                   outgroup  = "Taxon_A",
                                   wildcards = c("Taxon_X", "Taxon_Y"))

 8. Everything together, in firstLast mode.
    Do not use midpoint_taxa together with add_terminal for the SAME taxa: a zero-length range gives add.term nothing to add.
 resultado <- dated_tree_iterative(
   my_processed_data = my_processed_data,
   vartime           = 1.5,
   date_treatment    = "firstLast",
   add_terminal      = TRUE,
   inc_term_adj      = TRUE,
   outgroup          = "Prokennalestes_spp",
   node_constraints  = list(list(taxa = "root", age = 100)),
   midpoint_taxa     = c("Taxon_A", "Taxon_B"))

 9. Single run without the retry loop (no range check, no 'success' flag).
    The result is the inner list, i.e. the equivalent of resultado$resul_dating.
 res_single <- generate_dated_tree(processed_data = my_processed_data,
                                   vartime = 3, sampletime = 70,
                                   typedate = "mbl", date_treatment = "minMax")

 10. firstLast + random vartime (uncertainty around nodes are given by vartime only)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   date_treatment = "firstLast",
                                   add_terminal   = TRUE,
                                   inc_term_adj   = TRUE,
                                   vartime        = 1,
                                   vartime_sd     = 0.5,
                                   sampletime     = 70,
                                   seed           = 123)

 11. minMax + random vartime (bars from tip dates, topology AND vartime)
 resultado <- dated_tree_iterative(my_processed_data = my_processed_data,
                                   vartime = 1, vartime_sd = 0.5, seed = 123)

==== ************************************************************************* =======




Ref.

Bapst, D. W. (2012). paleotree: an R package for paleontological and phylogenetic analyses of evolution. Methods in Ecology and Evolution, 3(5), 803-807.

Laurin M. 2004. The evolution of body size, Cope's rule and the origin of amniotes. Syst. Biol. 53, 594–622.

Min Wang, Graeme T. Lloyd; Rates of morphological evolution are heterogeneous in Early Cretaceous birds. Proc. R. Soc. B 1 April 2016; 283 (1828): 20160214.
