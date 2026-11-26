0) Spatialdm_union.py first to get significantly spatially co-exp LR pairs for pattern region per sample, 
and for non-pattern region per sample.

1) CellChat_script to filter by sc LR pairs, cell types of interest IF the composition enrichment gives anything,
upregulated genes in a cell type in pattern across all samples (so either L upregulated in a cell type, R upreg in a cell type, or both -
see 1.5 below),
and spatial co-exp in patt in @ least 1 sample. 
-> Track which cell type(s) L or R or both is upregulated in for all LR pairs (row name = pair, col1 is ligand cell type if so, col2 is receptor cell type if so)

1.5) HOW to do the DE filtering: For each LR pair, (1) Get list of cell type combos that have comm prob>0 from sc data
(2) Are any of these senders = cell type that ligand is upregulated in pattern, or receiver = cell type that receptor is upregulated in pattern?

OR for all the pairs, only keep the ones where ligand is in the sender cell types' list of upreg genes or receptor is in rec cell types' list of upreg genes
If not, remove from table/only print those that are.
If none, go back to not including cell type info in DE filter step in 1) and considering cell type info from sc data only


2) Rank the lr pairs based on how many samples they are unique to pattern in re: spatial co-exp.
Heatmap for top 15 lr pairs (sample x pair) and commot plots for samples/pairs of interest for pattern region.
-> THIS process allows us to find LR pairs most likely interacting btwn certain cell type combos (from both cell type specific DE and..
..cellchat) higher in pattern region than rest of tissue.

3) Are any of these pairs upstream regulators of pathways from DE of a specific (receiver) cell type?