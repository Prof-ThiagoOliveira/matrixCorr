# Sources for the worked examples

* `peak-flow.csv` contains Table 1 of Bland and Altman (1986), 
[*Statistical methods for assessing agreement between two methods of clinical measurement*](https://doi.org/10.1016/S0140-6736(86)90837-8). 
Each of 17 people provided two peak expiratory flow readings with each meter. 
Flow is measured in litres per minute. [Authors' data table](https://www-users.york.ac.uk/~mb55/meas/repeated.htm)
* `wine-ratings.csv` contains the five-category version of the bitterness 
scores in Randall (1989), [*The analysis of sensory data by generalized linear model*](https://doi.org/10.1002/bimj.4710310703). 
Rows identify bottles and columns identify judges. Ratings group the original 
scores into 20-point bands. The values match the bottle-by-judge table in the 
R dataset `ordinal::wine`.
* `point-counts.csv` contains the observations for raters 123 and 1234 from the 
SISMEC method-comparison course in Ancona on 28 September 2011, distributed as 
the R dataset `MethComp::Ancona`. Each rater estimated the number of points in 
ten pictures on three presentations. The picture identifier is its actual point 
count, and `score` is the rater's estimate.
* `maize/paired-2018.csv.gz` and `maize/paired-2019.csv.gz` contain matched 
maize heights by UAV and by hand from the [data deposit](https://doi.org/10.13020/j01t-wq81) (CC0) 
of Tirado, Hirsch and Springer (2020), 
[*UAV-based imaging platform for monitoring maize growth throughout development*](https://doi.org/10.1002/pld3.230). 
Heights are in centimetres. `block` joins the planting and the replicate. The 
rows are plots measured by the hand protocol of two plants per row, at visits 
with both heights. Three groups of 2018 are left out because the hand heights 
were constant (23 May, and the late planting on 5 June) or repeated the visit 
before (the early planting on 9 August).
* The UAV heights of 2018 have corrected plot names. The plot boundary files 
of the deposit number the plots from north to south in every range. The heights 
and the stand counts fit a serpentine that starts again in each planting. It 
runs from north to south in the first range and then alternates. Each height 
was moved to the plot at the position of its polygon, on every date. No height 
was changed and no hand height was used. The positions come from the deposit. 
The serpentine is an inference that the authors of the data have not confirmed. 
The 2019 heights keep their deposited names. The boundary files of 2019 number 
the 144 plots in the same serpentine at all 23 flights, so they needed no 
correction.
