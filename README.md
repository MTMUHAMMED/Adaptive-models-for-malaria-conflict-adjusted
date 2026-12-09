# R code for "Bayesian Spatial Modeling of Conflict-Adjusted Under-Five Malaria Prevalence in Nigeria"

Attached are the codes for the work entitled "Bayesian Spatial Modeling of Conflict-Adjusted Under-Five Malaria Prevalence in
Nigeria" by M.T. Muhammed et al.
To reproduce the work, kind write to https://dhsprogram.com/ for permission to use their data (Nigeria Malaria Indicator Survey 2021 (NMIS) and georeferenced data (NGGE81FL_NMIS_2021/NGGE81FL.shp). Those data are not available in our current repository due to data privacy law.,

The codes are:

Step 1-- "1.Conflict zone.R": Here we clean and categorize the ACLED data for our work into various conflict zones and visualized


Step 2-- "2. Sensitivity Conflict Grouping.R": Here were merged our ACLED data to NMIS data based on 5km, 10km and 15km buffer one after the other. Likewise the continous and categorical grouping of conflict were made.


Step 3-- "3. Sensitivity models and camparison": Here we model our data and check various metrics and mappings. 


Generally, the code obtained from data derived from the 10km buffer is available. To get other buffer or time window, refer to "2. Sensitivity conflict Grouping.R" and adjust the buffer or time window.
