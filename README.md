# Did network models predict the 2026 Strait of Hormuz closure?

Code and derived data for a COMP0123 (Complex Networks and Online Social Networks) coursework project.
A weighted port-to-port freight network (1,039 ports, 20,054 links) is reconstructed from a published
global port model, every link crossing the Strait of Hormuz is removed, and each port's predicted change
in traffic is compared with the change observed in 2026.

## Layout
- `code/` analysis scripts (Python 3.13; pandas, numpy, scipy, networkx, geopandas, matplotlib, pyarrow)
- `data/` derived inputs: reconstructed port-to-port flow matrix (`p2p_directed.parquet`, `p2p_undirected.parquet`), port list with coordinates (`ports_all.csv`), country-by-chokepoint dependency table
- `results/` every number used in the report (scores, null models, robustness, replication)
- `figures/` all figures as PDF and PNG

## Data sources and credit
- Verschuur, Koks and Hall (2022), "Global port supply-chains", Mendeley Data, doi:10.17632/vzzy3b9gg4 (CC BY 4.0). The port-to-port matrix in `data/` is derived from its `port_trade_network.csv`.
- Verschuur, Lumma and Hall (2025), chokepoint dependency tables, Zenodo (CC BY 4.0): `data/chokepoint_systemic_trade_risk.csv`.
- IMF PortWatch (portwatch.imf.org), daily port activity and chokepoint transits. Source: IMF PortWatch. The raw PortWatch downloads are not redistributed here. The `pw_pull*.py` scripts fetch monthly aggregates from the public ArcGIS API, and `results/observed.csv` holds the derived per-port outcomes used in the analysis.

## Run order
The scripts expect the unzipped Mendeley folder and a work directory; edit `D` and `W` in `code/common.py`
(and the `sys.path.append` line at the top of each script) to match your machine.

1. `pw_pull4.py`, `pw_pull_vol.py`, `pw_pull_choke.py`, `pw_pull_ukr.py`: PortWatch monthly port calls, volumes and chokepoint transits (use date-range filters; year/month filters time out)
2. `look_trade.py`, then `build_p2p.py`: port-to-port flow matrix
3. `basic.py`: basic properties, ER and rewired references, rich club, Louvain, spatial properties
4. `obs.py`: observed outcomes and port matching
5. `run_preds.py` (uses `predict.py`): predictors
6. `score.py`, `extra.py`: scores, tonnes outcome, Holm correction, partial correlations
7. `validate.py`: modelled against observed throughput, backbone thresholds
8. `nulls_placebo.py`: placebo closures; `nulls_rewire2.py`, `nulls_rewire2b.py`: degree-preserving and rich-club-preserving rewiring; `nulls_rewire_len3.py`: length-preserving rewiring (`nulls_rewire.py` is an earlier, under-mixed run kept for the record)
9. `robust.py`: time windows and placebo year; `vt.py`: chokepoint routing
10. `ukraine.py`: replication on the 2022 closure of Ukraine's ports
11. `pw_pull_vol24.py`, `extra2.py`, `pretrend_tonnes.py`: previous-year trend control, energy-layer predictors, scenario by model, country-clustered tests, degree-distribution tail
12. `nulls_rewire_100.py MODE` (MODE = deg, rc or len): 100 rewired networks per null model, with link overlap; supersedes the smaller runs in step 8
13. `fig_network.py`, `figs3.py`: final figures (`figs.py` and `figs2.py` are earlier versions)

## Key result files
`scores_v2.csv` (main table), `partial.csv`, `pretrend.csv`, `scenario_model.csv`, `country_cluster.csv`, `rewire100_summary.json`, `validation.json`, `threshold_backbone.csv`, `nulls_i.json`,
`null_random_regions.csv`, `rewire_summary.json`, `robustness.csv`, `threshold_sensitivity.csv`,
`vulnerability_transfer.csv`, `ukraine_scores.csv`.
