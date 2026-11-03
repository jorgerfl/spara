README -- _Babot et al_

*FOLDERS AND FILES*

The folder ./Babot_et_al/ includes four folders "holoclemensia_const", "holoclemensia_float", "calibrate_and_plot" and "BM".

Both "holoclemensia_const" and "holoclemensia_float" include:
- optimal tree files inferred under each condition
- subtopimal tree files inferred under each condition
- (reduced) consensus tree files under each condition
- (reduced) resampling tree files under each contidion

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

The folder *BM* includes a single file "bm.tnt" which consists of dataset with four "characters" (FAD, LAD, BM, RGA) and a TNT script immediately after the main dataset.  