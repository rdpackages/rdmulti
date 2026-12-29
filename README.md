# Robust Local Polynomial Methods for RD designs with Multiple Cutoffs or Multiple Scores

The package `rdmulti` implements estimation, inference, and graphical procedures for Regression Discontinuity (RD) designs with multiple cutoffs or multiple scores.

- `rdmc`: point estimation and robust bias-corrected inference for multi-cutoff designs.
- `rdmcplot`: data-driven RD plots for multi-cutoff designs.
- `rdms`: point estimation and robust bias-corrected inference for multi-score designs.

For changes in 2.1.0, see the [changelog](CHANGELOG.md) and the [Python migration notes](Python/rdmulti/README.md#updating-code-from-version-201).

## Python Implementation

To install/update in Python type:
```
pip install rdmulti
```

- Help: [PYPI repository](https://pypi.org/project/rdmulti/).

- Replication: [rdmulti illustration](Python/rdmulti_illustration.py), [multi-cutoff data](Python/simdata_multic.csv), [cumulative-cutoff data](Python/simdata_cumul.csv), [multi-score data](Python/simdata_multis.csv).

## R Implementation

To install/update in R type:
```
install.packages('rdmulti')
```

- Help: [R Manual](https://cran.r-project.org/web/packages/rdmulti/rdmulti.pdf), [CRAN repository](https://cran.r-project.org/package=rdmulti).

- Replication: [rdmulti illustration](R/rdmulti_illustration.R), [rdmcplot illustration](R/rdmcplot_illustration.R), [multi-cutoff data](R/simdata_multic.csv), [cumulative-cutoff data](R/simdata_cumul.csv), [multi-score data](R/simdata_multis.csv), [R illustration](R/rdmulti_illustration.pdf).

## Stata Implementation

To install/update in Stata type:
```
net install rdmulti, from(https://raw.githubusercontent.com/rdpackages/rdmulti/main/stata) replace
```

- Help: [rdmc](stata/rdmc.pdf), [rdmcplot](stata/rdmcplot.pdf), [rdms](stata/rdms.pdf).

- Replication: [rdmulti illustration](stata/rdmulti_illustration.do), [rdmcplot illustration](stata/rdmcplot_illustration.do), [multi-cutoff data](stata/simdata_multic.dta), [cumulative-cutoff data](stata/simdata_cumul.dta), [multi-score data](stata/simdata_multis.dta).

## References

For overviews and introductions, see the [rdpackages website](https://rdpackages.github.io).

### Software and Implementation

- Cattaneo, Titiunik and Vazquez-Bare (2020): [Analysis of Regression Discontinuity Designs with Multiple Cutoffs or Multiple Scores](https://rdpackages.github.io/references/Cattaneo-Titiunik-VazquezBare_2020_Stata.pdf).<br>
_Stata Journal_ 20(4): 866-891.

### Technical and Methodological

- Keele and Titiunik (2015): [Geographic Boundaries as Regression Discontinuities](https://rdpackages.github.io/references/Keele-Titiunik_2015_PA.pdf).<br>
_Political Analysis_ 23(1): 127-155.

- Cattaneo, Keele, Titiunik and Vazquez-Bare (2016): [Interpreting Regression Discontinuity Designs with Multiple Cutoffs](https://rdpackages.github.io/references/Cattaneo-Keele-Titiunik-VazquezBare_2016_JOP.pdf).<br>
_Journal of Politics_ 78(4): 1229-1248.<br>
[Supplemental Appendix](https://rdpackages.github.io/references/Cattaneo-Keele-Titiunik-VazquezBare_2016_JOP--Supplement.pdf).

- Cattaneo, Keele, Titiunik and Vazquez-Bare (2020): [Extrapolating Treatment Effects in Multi-Cutoff Regression Discontinuity Designs](https://rdpackages.github.io/references/Cattaneo-Keele-Titiunik-VazquezBare_2021_JASA.pdf).<br>
_Journal of the American Statistical Association_ 116(536): 1941-1952.<br>
[Supplemental Appendix](https://rdpackages.github.io/references/Cattaneo-Keele-Titiunik-VazquezBare_2021_JASA--Supplement.pdf).

## Funding

This work was supported in part by the National Science Foundation through grant [SES-1357561](https://www.nsf.gov/awardsearch/showAward?AWD_ID=1357561).


<br><br>
