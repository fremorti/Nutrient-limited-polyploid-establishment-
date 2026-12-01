# Nutrient-limited-polyploid-establishment-
Code and data for the article titled "Mortality, not nutrient uptake, constrains polyploid establishment"

This repository includes a R-project file "Nutrient use" and a folder structure for it to work.
The R project contains 3 scripts that analyze a number of raw data files

* quota_analysis.py: script that estimates Droop growth parameters from the following data files
    - Biomass.csv: fresh weight growth data during the nutrient omission tests
    - medium.csv: ion concentrations in medium samples at start and end of nutrient omission tests using IC
    - plant.csv: plant elemental concentrations in plant tissue from samples at start and end of nutrient omission tests using ICP-OES
    - plant_samples: dry weight from plant samples used in ICP-OES from nutrient omission tests

* "nutrient uptake fitting.py": script that estimates Monod uptake parameters from the following data files:
    - NUmedium.csv: ion concentrations in medium samples at start and end of nutrient uptake tests using IC
    - nutrient_uptake.csv: fresh weight growth data during the nutrient uptake tests
    
* Synthesis.py: script that combines posterior draws from both fitted models using saved Rdatafiles that contain the posterior distributions from the other scripts
