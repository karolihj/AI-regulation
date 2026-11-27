Data used in the paper
======================

Input files include text files and CSV files. In the text files, lines
starting with % are comments; the numerical rows are whitespace-separated.
Some files document supporting data or comparisons in the Supplementary
Information of the paper and are not read by the code (see the list at the
end of this file).

Keys in square brackets refer to the reference list at the end of this file.

In every case v is the flow that carries the harm: tonnes of lead, not
gallons of gasoline; deaths, not cars or vehicle-miles; recorded AI
incidents, not compute or electricity.


1. lead_gasoline_us.txt                                    [nriagu1990]
---------------------------------------------------------------------------
Lead consumed in gasoline in the United States, kt Pb per year, 1926-1986,
61 values.

Digitized from Figure 1 of Nriagu (1990), which is a raster figure without a
table.  The page was rendered at 300 dpi, the axes
calibrated on the tick marks, and the centroid of the dark pixels taken in
each column.  Accuracy is of order a few kt on a scale of 300, and worse at
the sharp peaks.  Nriagu's text says the peak exceeded 270 kt; his figure
shows about 257 kt, and the digitization reproduces the figure.

Used as: v for the lead case.


2. lead_regulation_index_us.txt                            [newell2003]
---------------------------------------------------------------------------
A measured regulatory index for lead in gasoline, United States, 1965-1995,
31 values.  Columns: year; average lead content of leaded gasoline, kappa,
in g/gal; share of gasoline sold unleaded, s; the index

    I(t) = 1 - (1 - s(t)) kappa(t) / max_t (1 - s(t)) kappa(t),

the fraction of the unregulated fleet-average lead intensity that has been
removed.  The maximum of (1 - s) kappa is 2.358 g/gal, in 1969.

kappa and s were recovered from the vector coordinates of the plotted
markers in Figures 1 and 2 of Newell and Rogers (2003), with the axes
calibrated by least squares on the tick labels (recovered years land within
0.02 of integers).  Before 1970 the unleaded share is taken as zero.

Used as: an independent check on the fitted regulation rate r(t) for lead.
It never enters the fit.


3. asbestos_consumption_us.txt                              [kelly2014]
---------------------------------------------------------------------------
Apparent consumption of asbestos in the United States, kt per year,
1900-2022, 123 values.

From the asbestos table of USGS Data Series 140 (file
ds140-asbestos-2022.xlsx), column "apparent consumption", converted from
metric tons to kt.

Used as: v for the asbestos case.


4. cigarettes_canada.txt                     [forey2002, owid2026cigarettes]
---------------------------------------------------------------------------
Cigarettes sold per adult (aged 15 and older) per day in Canada, 1920-2010,
91 values.

From Our World in Data, whose source for Canada is International Smoking
Statistics (Forey, Hamling, Lee and Wald).  The values are manufactured
cigarettes only.  For 1920-1995 they agree with Table 5.2 of the book's
Canada chapter (Forey et al. 2002) to within 0.1 per adult per day, except
1920 (1.0 against 1.2); hand-rolled cigarettes, about 2 per adult per day
from 1955, are not included.  The years after 1995 come from the later web
edition used by Our World in Data.  Canada rather than the United
States because the United States is not in that compilation and no
tabulated American series of the same kind was found.

Used as: v for the tobacco case.


5. cfc_production_world.txt                                  [afeas2002]
---------------------------------------------------------------------------
World production of CFC-11 and CFC-12 combined, kt per year, 1931-2000,
70 values.  CFC-11 is not reported before 1934; until then the value is
CFC-12 alone.

Transcribed from the AFEAS production table as published by the UNFCCC
(https://unfccc.int/sites/default/files/afeasprod.pdf), converted from
metric tons to kt.

Used as: v for the chlorofluorocarbon case.


6. road_deaths_scandinavia.txt          [ssb2026, dst2026, trafikanalys2026]
---------------------------------------------------------------------------
Road traffic deaths per year in Norway, Denmark and Sweden, 1950-2025, and
their sum (column 5), 76 values.  Killed means dead within 30 days of the
accident.

Norway: Statistics Norway, StatBank table 12043, read October 2026; agrees
with Veitrafikkulykker 1967 (NOS A240, table 1) and 1970 (NOS A435, table 1).
Denmark: Statistics Denmark, Faerdselsuheld 1963 (tabel 2) for 1950-1963,
1970 (tabel 2) for 1964-1970, 1985 (tabel 1.1) for 1971-1985, 1997
(oversigtstabel 1) for 1986-1997, and StatBank UHELDK1 for 1998-2025; the
overlaps agree.
Sweden: Trafikanalys, Vagtrafikskador 2025 (Statistik 2026:12), table 0.0.
Official figure for 1960-1993; accidents and suicides for 1994-2009 (illness
cases removed); accidents only from 2010 (suicides excluded, 17-42 per year).

The values were transcribed through a web-reading tool and checked on the
overlaps listed; a direct download of table 12043 and UHELDK1 would be a
useful second check.  The Swedish series starts in 1960.  For 1950-1959
the Swedish value is set equal to Norway + Denmark; in 1960-1966 the
recorded ratio Sweden/(Norway + Denmark) lies between 0.90 and 1.03.

Used as: v for the Scandinavian road-death case (column 5).


7. road_deaths_us.txt                                          [nhtsa2026]
---------------------------------------------------------------------------
Motor vehicle traffic deaths in the United States, 1920-2023, 104 values
(30-day definition from 1976).

NHTSA, Motor vehicle traffic fatalities and fatality rates, 1899-2023.
Identical to Federal Highway Administration, Highway Statistics Summary to
1995, table FI-200, for 1920-1966; FI-200 gives somewhat higher values for
1967-1973 (for example 55 600 against 54 589 in 1972), and the NHTSA values
are used throughout.  2024-2025 are estimates and are left out.

Used as: v for the United States road-death case, fitted from 1920 and, as
a check on the starting year, from 1946.


8. ai_incidents.txt                                   [mit2026, slattery2026ai]
---------------------------------------------------------------------------
Recorded AI incidents per year, 2016-2025, 10 values.

MIT AI Risk Repository, incident tracker, incident timeline
(https://airisk.mit.edu/ai-incident-tracker/incident-timeline), accessed
September 2026.  The values were read off the published stacked bar chart,
not downloaded from a table, so each is accurate to a few units and the
larger bars to perhaps ten.  They should be replaced by the underlying table
if it can be obtained.  The 2026 bar is a partial year and is left out.

The count is of reported incidents, and the reporting effort has itself
grown; part of the growth is coverage rather than harm.  Most incidents are
minor, and all are counted alike.

Used as: annual reported incidents; the 2025 count initializes v and the
sum of the 2016-2025 counts initializes cumulative incidents. The AI growth
rate is calibrated from electricity assumptions, not fitted to these counts.


9. damage_inputs.txt                    [lanphear2018, furuya2018, cdc2002]
---------------------------------------------------------------------------
Inputs for converting cumulative output into life-years lost.

Lead: 412 000 deaths per year in the United States attributable to lead
exposure (Lanphear et al. 2018, NHANES III cohort), at 12 life-years per
death.  Reference output 234 kt Pb per year, the recorded consumption in
1976 (file 1), chosen to allow for the lag between exposure and death.

Asbestos: 39 275 asbestos-related deaths per year in the United States
(Furuya et al. 2018), at 14 life-years per death.  Reference output 360 kt
per year, which is the recorded consumption around 1980 (356 kt in 1980,
asbestos file), again to allow for the lag.

Tobacco: 5.6 million years of potential life lost per year in the United
States, 1995-1999 (CDC 2002), used directly.  Reference output 440 billion
cigarettes per year: CDC (2002) gives about 22 billion packs sold in the United States in 1999, at 20 cigarettes per pack.
Unlike lead and asbestos, this reference output is not lagged.  The damage per
cigarette is taken from the United States and applied to Canada.

Chlorofluorocarbons are not included: the published health figures are
deaths avoided under a counterfactual without controls, which cannot be
converted into damage per tonne produced.


10. population.txt                      [census2000, census2025, worldbank2026]
---------------------------------------------------------------------------
United States resident population, July 1, for the years needed: 1966,
1972, 1974 (U.S. Census Bureau, series POPH on FRED) and 2025 (Census
Bureau, Vintage 2025 estimate, 341.8 million).

Canada: share of the population aged 15 and older, 1972-1975, computed as
1 minus the World Bank share aged 0 to 14 (series SP.POP.0014.TO.ZS, via
FRED).  Used to convert life-years per adult into life-years per head.


11. population_road.txt  [owid2026population, gapminder2022population, un2024wpp]
---------------------------------------------------------------------------
Population of Norway, Denmark and Sweden, their sum, and the United States,
1920-2025.  Our World in Data, population data page, read October 2026,
which uses Gapminder (version 7, 2022) for 1800-1949 and the UN World
Population Prospects 2024 from 1950.  The source ends in 2023; for
2024-2025 the Scandinavian values are extrapolated linearly from 2019-2023,
and the United States column is NaN (the US road record ends in 2023).  The
source has a step of about 5 percent in the US series between 1949 and 1950
(146.1 to 154.2 million), where the underlying series change.

Used for the population information in the Supplementary Information, not as a threshold in the
current three-variable model.


Dates of regulatory measures (drawn on the figures, never given to the model)
---------------------------------------------------------------------------
The plotted event years are set in ../Code/run_all.m. The dates below describe historical context;
they do not enter the model.

Lead: catalytic converters on 1975 models; 0.5 g/gal from late 1979; 0.1
g/gal from 1 January 1986; lead additives prohibited from 1 January 1996
(Newell and Rogers 2003, Table 1).
Asbestos: OSHA exposure standard 1971; spray application banned 1973; EPA
ban 1989, largely overturned 1991.
Tobacco: US Surgeon General's report 1964; warnings on Canadian packages
1972; Tobacco Products Control Act and advertising ban 1988; graphic
warnings 2001.
Chlorofluorocarbons: Molina and Rowland 1974; US ban in aerosols 1978;
Montreal Protocol 1987; production ended in industrial countries 1996.
Road deaths, Scandinavia: front seat belts in new cars 1969 (Denmark,
Sweden; Norway 1971); belt use compulsory 1975-1976 (drawn at 1975.5).
Road deaths, United States: belts in new cars 1968; first state belt-use law
1984 (New York); 0.08 percent alcohol limit in every state 2005.
Sources for the road dates: Store norske leksikon, "bilbelte"; Sveriges
riksdag, Prop. 1974:86 and motion 1986/87:Ju622; European Transport Safety
Council, drink-driving fact file Norway, 2022; FDM articles on the history
of seat belts and of the alcohol limit in Denmark; Bureau of Transportation
Statistics, Pocket Guide to Transportation, 2017.

Volvo Amazon negative control: volvo_amazon.txt
---------------------------------------------------------------------------
Production totals for P120, P130 and P220 combined, by model year
1957--1970, in thousands of vehicles. Transcribed from the Totals column
of the Volvo Owners Club's Volvo Amazon Series Background, reproduced
with permission from Fredrik Lofter's Volvo Amazon site:
https://volvoclub.org.uk/background_amazon.shtml (accessed 2026-11-10).
Model years are not calendar years; early production periods are irregular
and overlap. The 1957 period is August 1956 to spring 1958; 1958 is
February to November 1958. Later model years are approximately August to
July. The source notes differences among records for 1967 and 1969.
The listed 1963 total is transcribed as published; its P120 component
is inconsistent with its stated chassis range and the later breakdown.
Volvo states the four-door model was replaced by the Volvo 144:
https://www.volvocars.com/uk/media/models/amazon/1956/.
Used as a negative control, not as an AI donor.

The US vehicle-travel and fatality-rate series (road_use_activity_and_risk.csv
in Results/numerical) is computed from road_use_fhwa_us_1950_2024.csv.


Files read by the code
---------------------------------------------------------------------------
Read by ../Code/run_all.m: lead_gasoline_us.txt, asbestos_consumption_us.txt,
cigarettes_canada.txt, cfc_production_world.txt, road_deaths_scandinavia.txt,
road_deaths_us.txt, ai_incidents.txt, volvo_amazon.txt and
road_use_fhwa_us_1950_2024.csv.

Documentation only (not read by the code): lead_regulation_index_us.txt,
damage_inputs.txt, population.txt and population_road.txt.


References
---------------------------------------------------------------------------
[afeas2002] Alternative Fluorocarbons Environmental Acceptability Study
  (2002). Annual global fluorocarbon production. AFEAS production table,
  as published by the UNFCCC,
  https://unfccc.int/sites/default/files/afeasprod.pdf.
[cdc2002] Centers for Disease Control and Prevention (2002). Annual
  smoking-attributable mortality, years of potential life lost, and
  economic costs - United States, 1995-1999. Morbidity and Mortality
  Weekly Report 51(14), 300-303.
[census2000] U.S. Census Bureau (2000). National population, 1900-1999
  (resident population, July 1). Series POPH, FRED, Federal Reserve Bank
  of St. Louis, https://fred.stlouisfed.org/series/POPH.
[census2025] U.S. Census Bureau (2026). Vintage 2025 national and state
  population estimates, https://www.census.gov/newsroom/press-kits/2026/
  national-state-population-estimates.html.
[dst2026] Statistics Denmark (2026). Faerdselsuheld 1963, 1970, 1985 and
  1997, and StatBank table UHELDK1, https://www.statbank.dk/UHELDK1.
[forey2002] Forey, B., Hamling, J., Lee, P. and Wald, N. (2002).
  International Smoking Statistics: A Collection of Historical Data from
  30 Economically Developed Countries, 2nd ed. Oxford University Press.
  Chapter 5, Canada. doi:10.1093/acprof:oso/9780198508564.001.0001.
[furuya2018] Furuya, S., Chimed-Ochir, O., Takahashi, K., David, A. and
  Takala, J. (2018). Global asbestos disaster. International Journal of
  Environmental Research and Public Health 15(5), 1000.
  doi:10.3390/ijerph15051000.
[gapminder2022population] Gapminder (2022). Population, version 7,
  https://www.gapminder.org/data/documentation/gd003/.
[kelly2014] Kelly, T. D. and Matos, G. R. (2014). Historical statistics for
  mineral and material commodities in the United States. U.S. Geological
  Survey Data Series 140, asbestos statistics, file ds140-asbestos-2022.xlsx.
[lanphear2018] Lanphear, B. P., Rauch, S., Auinger, P., Allen, R. W. and
  Hornung, R. W. (2018). Low-level lead exposure and mortality in US
  adults: a population-based cohort study. The Lancet Public Health 3(4),
  e177-e184. doi:10.1016/S2468-2667(18)30025-2.
[mit2026] MIT AI Risk Initiative (2026). AI incident tracker: incident
  timeline. MIT AI Risk Repository,
  https://airisk.mit.edu/ai-incident-tracker/incident-timeline.
[newell2003] Newell, R. G. and Rogers, K. (2003). The Market-based Lead
  Phasedown. Discussion Paper 03-37, Resources for the Future, Washington, DC.
[nhtsa2026] National Highway Traffic Safety Administration (2026). Motor
  vehicle traffic fatalities and fatality rates, 1899-2023. U.S.
  Department of Transportation, https://cdan.dot.gov/tsftables/
  Fatalities%20and%20Fatality%20Rates.pdf.
[nriagu1990] Nriagu, J. O. (1990). The rise and fall of leaded gasoline.
  The Science of the Total Environment 92, 13-28.
[owid2026cigarettes] Our World in Data (2026). Sales of cigarettes per
  adult per day, https://ourworldindata.org/grapher/
  sales-of-cigarettes-per-adult-per-day.
[owid2026population] Our World in Data (2026). Population,
  https://ourworldindata.org/grapher/population.
[slattery2026ai] Slattery, P., Saeri, A. K., Grundy, E. A. C., Graham, J.,
  Noetel, M., Uuk, R., Dao, J., Pour, S., Casper, S. and Thompson, N.
  (2026). The AI risk repository: A meta-review, database, and taxonomy
  of risks from artificial intelligence. Patterns 7, 101517.
  doi:10.1016/j.patter.2026.101517.
[ssb2026] Statistics Norway (2026). Table 12043: Road traffic accidents
  involving personal injury, persons killed. StatBank Norway,
  https://www.ssb.no/en/statbank/table/12043.
[trafikanalys2026] Trafikanalys (2026). Vagtrafikskador 2025. Statistik
  2026:12, Stockholm.
[un2024wpp] United Nations, Department of Economic and Social Affairs,
  Population Division (2024). World Population Prospects 2024,
  https://population.un.org/wpp/.
[worldbank2026] World Bank (2026). Population ages 0 to 14, percent of
  total, Canada. Series SP.POP.0014.TO.ZS, via FRED, series
  SPPOP0014TOZSCAN, https://fred.stlouisfed.org/series/SPPOP0014TOZSCAN.
