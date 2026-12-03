# Data

All sizes are main-axis lengths in cm. Study site: Garganelu Islet, Scandola Nature Reserve (Corsica, France).

| File | Content | Used by |
|---|---|---|
| `census_50m_2001_2015.csv` | Annual census (October) of tagged individuals in the seven permanent quadrats of the 50-m mixed forest, 2001-2015. One row per individual. `Num`, `Marca` (tag), `Rectangle` (quadrat), one column per year, `Observacions` (notes), `Sp` (species: `spinosa` = *Gongolaria montagnei*, `zosteroides` = *Ericaria zosteroides*; also `funkii`, `usneoides`), `Marcador` (observer). | VitalRateModels, Figure1, SpeciesInteractions, PopulationReconstruction |
| `census_27m_2001_2015.xlsx` | Annual census of tagged *G. montagnei* in the twenty permanent quadrats at 27 m, 2001-2015. `Nº`, `Marca`, `Quadrat`, one column per year, `Observacions`, `Marcador`, `Espècie` (`spinosa`; `S.t` rows are another species and are excluded). | VitalRateModels, Figure1, PopulationReconstruction |
| `cleared_quadrats_27m_1999_2015.xls` | Individuals of the six quadrats cleared at 27 m in June 1994, measured 1999-2015 (sheet `C. spinosa joves 2015`). `Nº`, `Quadrat`, `Marca`, `Especie`, one column per year, `Observacions`. | VitalRateModels (recruit survival), PopulationReconstruction (developing-stand kernel, validation) |
| `fertility_ezosteroides.csv` | Fertility survey of 84 *E. zosteroides*. `Alga` (individual), `Mida` (size, cm), `Fertil` (Si/No), `Poblacio` (population), `F` (1 = fertile). | VitalRateModels |
| `recruitment_experiment_2009_2015.csv` | *G. montagnei* recruits counted every October 2009-2015 in the experimental plots (semicolon-separated). `season pelat` (clearing date: `oct-07` or `may-08`), `quadrat`, `treatment`, one column per year, `surface (cm2)`. | Figure4 |
| `historical_size_distributions.csv` | Size distributions digitised from Ballesteros et al. (1998, Fig. 5; June 1994, 27 m) and Ballesteros et al. (2009, Fig. 3; October 1995 and 2005, 45-50 m). `species`, `site`, `depth_m`, `year`, `sampling_month`, `n`, `size_class_cm` (class centre), `class_width_cm`, `freq_pct`, `source`. | Figure1, OutOfSampleValidation, PopulationReconstruction |

Known quirks of the raw sheets: the 50-m census has one size entered as `?` (2001) and the 27-m census one size entered with a comma decimal separator (`29,5`, 2002). Sheet row is the unique key of an individual (`Num` + `Marca` + quadrat is not unique).
