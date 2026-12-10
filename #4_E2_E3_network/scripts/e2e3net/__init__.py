"""E2 knockout network analysis: E2 -> E3 -> substrate, from single-cell Perturb-MS.

Modules
-------
settings    parameter file, settings ID, run folder, run manifest
outputs     writing tables and figures into the step folders (+ outputs_index.csv)
de_tables   reading the limma DE tables, gene symbols, KO -> gene
string_db   STRING v12: mapping, edges, look-ups
network     hit calling, hits vs chance, the KO -> E3 -> substrate network, chains, Cytoscape tables
evidence    Perturb-seq, double-KO and bulk Perturb-MS evidence; PPI support; the scRNA filter
plotting    hub panels and the three network views (rings, E3-mediated, tree)
pipeline    steps 1-10 in order (called by scripts/run_network_analysis.py)
"""

__version__ = "7.0.1"
