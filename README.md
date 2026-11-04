README -- _Babot et al_

*FOLDERS AND FILES*

The folder ./Babot_et_al/ includes four folders "holoclemensia_const", "holoclemensia_float", "calibrate_and_plot" and "BM".

Both "holoclemensia_const" and "holoclemensia_float" include:
- "probor26.tnt" -> dataset in TNT format, including character names.
- "probor_searches.tnt" -> TNT script to automate analyses.
- optimal tree files inferred under each condition
- subtopimal tree files inferred under each condition
- (reduced) consensus tree files under each condition
- (reduced) resampling tree files under each contidion 

Except for the "resampling" tree files, which are in newick format, trees are in "plain" parenthetic format.

Analyses included in **holoclemensia_const** were performed by constraining the Metatheria withi Holoclemensia_texana as a member of the clade (see details in the manuscript). In the TNT script probor_searches.run, this is:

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

*BM SCRIPT*

The script (starting in line 72 of bm.tnt) estimates ancestral character states for characters 2 (BM) and 3 (RGA). Optimisations often lead to ambiguous nodes, so that for a single tree (with more than one ambigously optimised node) there might be multiple combinations of ancestral character states. The script traverses the tree of reference (command *travtree*, see "travtree?" in TNT) and loops across reconstructions (using the commad *iterrecs*, see help in TNT with "iterrecs?"). At each iteration, the reconstructed state is saved to a user variable for a internal node i (*mean_bm[i]* or *mean_rga[i]*) and checks whether the saved state is higher or lower than the maximum and minimum values set so far (*min_bm[i]*, *min_rga[i]*, *max_bm[i]*, *max_rga[i]*). Afterwards, the script reads a resampling tree (in newick format) with support values as node labels. Values from rga and bm arrays are intergrated along with the support values into the topology of the "resampling tree" topology. This annotated is finally exported as a nweick tree ("annot.tre"). Note that, in order to be properly read by R, "annot.tre" must be manually edited or else read and resaved by other software (e.g., Figtree). Thus, the file "annot.tre" contains a non-calibrated topology whose clades are then matched with those of the calibrated tree in R.

*PROBOR_SEARCHES*

>>> 

*SCRIPT_TO_DATE*

The R script performs an a posteriori time calibration implemented in the *paleotree* package (Bapst, 2012). In our analyses, we time calibrate both the optimal and the suboptimal trees inferred under extended implied weighting with a strong concavity (5). This time calibration was performed by using the "minimum branch length" (mbl) option, which adds a minimum branch length to branches below a certain threshold (Laurin, 2004). This minimum branch length (set in "vartime") is commonly a fixed value (e.g., Wang and Lloyd, 2016). However, since setting a specific vartime is arbitrary, we explored multiple vartime values, each randomly drawn from a normal distribution with mean 'vartime_mean' (1.5) and SD "vartime_sd_val" (0.25). Each vartime was then employed to calibrate a given topology, whether optimal or suboptimal. Node ages were primarily determined by using FAD values and extending terminal branches to the respective LAD values, using the "firstLast", "add_terminal" and "inc_term_adj" options in the function "timePaleoPhy" (Bapst, 2012). In turn, a given topology is time-calibrated 100 times -each time with a vartime randomly drawn from the normal distribution. Thus, the complete set of time-calibrated topologies entail 100 replicates of the optimal topology and 100 of each of the 10 subtopmal topologies. Bars around node ages reflect then the age variability across vartimes and uncertainty in fossil placement.

In addition, note that the script gives the user the possibility of easily shifting to other strategies. 

Ref.

Laurin M. 2004. The evolution of body size, Cope's rule and the origin of amniotes. Syst. Biol. 53, 594–622.

Min Wang, Graeme T. Lloyd; Rates of morphological evolution are heterogeneous in Early Cretaceous birds. Proc. R. Soc. B 1 April 2016; 283 (1828): 20160214.