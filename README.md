README _Babot et al_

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
