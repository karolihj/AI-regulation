# AI regulation: code and data

MATLAB code and data for reproducing the figures and tables in the paper:
'Can historical experience with growth, unwanted side effects and regulation 
guide us in dealing with AI?' by Aslak Tveito, Karoline H. Jaeger, and Klas Pettersen.
The model is a three-state regulatory-response model (activity `v`,
cumulative harm `d`, regulation rate `r`) fitted to six historical cases
(lead in gasoline, asbestos, tobacco, CFCs, and road deaths in Scandinavia
and in the United States), then used to compute conditional AI incident
scenarios.

## Contents

```
Data/       input data; Data/README.txt describes sources and processing
Code/       run_all.m                  main analysis, figures and tables
            uncertainty_sensitivity.m  sensitivity to m and tau (called by run_all)
Results/    created by run_all (not included in this repository)
  figures/    the paper's figures, PDF and PNG
  tables/     the paper's tables, CSV and Markdown
  numerical/  full-precision results (CSV, MAT)
```

## Running

In MATLAB, from the `Code` folder:

```matlab
run_all
```

This fits the six historical cases (m = 4, tau = 5 years), runs the timing,
strength and road-exchange experiments, computes the AI scenarios, refits
for response times of 2 and 10 years, and runs the m/tau sensitivity
analysis. All output is written to `Results/`. Fits use fixed random seeds,
so repeated runs give the same results. The full run takes a few minutes.

Only base MATLAB is required (no toolboxes). The results were produced with
MATLAB R2026a and reproduced with R2026b.

## Figures and tables

File names follow the numbering in the paper (S = Supplementary Information).

| File | Paper | Content |
|---|---|---|
| `figures/Fig1_overview` | Figure 1 | Model solutions and observations for the six historical cases |
| `figures/Fig2_timing` | Figure 2 | Regulation 2 or 5 years earlier or later |
| `figures/Fig3_strength` | Figure 3 | Regulation 25% or 50% stronger or weaker |
| `figures/Fig4_road_swap` | Figure 4 | Exchange of `r0` between Scandinavia and the US |
| `figures/Fig5_ai_scenarios` | Figure 5 | Conditional AI incident scenarios |
| `figures/FigS1_volvo_amazon` | Figure S1 | Volvo Amazon negative control |
| `figures/FigS2_ai_regulatory_response` | Figure S2 | Regulatory response rates in the AI scenarios |
| `figures/FigS3_road_exchange_comparison` | Figure S3 | Three road-fatality response exchanges |
| `tables/Table1_parameters` | Table 1 | Estimated parameters, m = 4, tau = 5 years |
| `tables/TableS9_road_exchange` | Table S9 | Cumulative modeled road deaths, 1950-2023 |
| `tables/TableS11_sensitivity_m_tau` | Table S11 | Sensitivity of fits and AI peaks to m and tau |

The numbered stars in Figure 1 mark the historical milestones listed in
Table 2 of the paper. Tables 2 and 4 and the data tables in the
Supplementary Information are not produced by the code; the underlying data
and their sources are in `Data/`.

## Numerical output

`Results/numerical` contains, among others:

- `parameters.csv`: fitted parameters for the six historical cases
- `<case>_curve.csv`, `<case>_timing.csv`, `<case>_strength.csv`: model trajectories
- `road_deaths_*_response_swap.csv`, `road_deaths_*_three_exchanges.csv`: road exchanges
- `ai_growth_<rate>.csv`, `ai_scenario_summary.csv`: AI scenarios for 3.6%, 5% and 10% capacity growth
- `response_time_*.csv`, `uncertainty_*.csv`: response-time, identifiability and m/tau sensitivity results
