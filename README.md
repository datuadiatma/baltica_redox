# baltica_redox
This repository contains python scripts and jupyter notebooks associated with 
the Adiatma et al. paper titled: **Oscilaltory redox conditions in early Paleozoic 
oceans**. 

[*Link*](https://www.sciencedirect.com/science/article/pii/S0012821X26007387) 

## Repository Structure
- ***Data***
    
    Contains geochemical, geographical, sedimentological and diversity data to 
    reproduce figures in the paper

- ***Figure***
    
    All figures generated in this project, most of them are presented in the 
    main manuscript or supplementary materials, but some are only available
    in this repository for analysis purposes (statistics, etc)

- ***Notebook***
    
    Jupyter notebooks used to perform analyses and generate figures used in 
    this study:
        
        - `agecalibration.ipynb` : recalibrate age model from original age to
                                   GTS2020
        - `bmar.ipynb`           : calculate BMAR and compare with Cenozoic data 
                                   (Costa et al)
        - `compilation.ipynb`    : statistical analyses (loess, bootstrap etc) and
                                   scripts to generate the early Paleozoic
                                   compilation figure

        - `krapperup_plot.ipynb` : reproduce chemostratigraphic plot for Krapperup

        - `lerhamn_plot.ipynb`   : reproduce chemostratigraphic plot for Lerhamn
        
        - `paleogeography.ipynb` : reproduce paleogeography plots and calculate
                                   the paleo lon lat of Krapperup and Lerhamn
                                   using the Gplates Web API (using `requests`)
        
        - `stats.ipynb`          : perform various statistical analyses on the
                                   geochemical data
        
        - `v_model.ipynb`        : run the v model as a notebook and generate
                                   modeling figure presented in the paper and its
                                   associated sensitivity analyses
        
        - `xplot.ipynb`          : generate various crossplots for analysis
                                   purposes (most are presented in the 
                                   supplementary file, but some are only
                                   available in the notebook)
 
- ***Output***
    
    Excel and CSV files of statistical analysis and modeling sensitivity
    analyses

- ***Paleogeography***
    
    Basemap from Scotese PaleoDEM project.

- ***Script***
    
    Various helper script to generate figures and perform statistical analyses
    which includes the `model.py` and `params.py` (the main scripts to
    run the V enrichment model)

## Citations
If you use any portion of the scripts, figures, or analyses presented in this
repository, please cite the main paper as following (BiBTeX):
```bibtex
@article{ADIATMA2027120561,
title = {Oscillatory paleoredox conditions in early Paleozoic oceans},
journal = {Earth and Planetary Science Letters},
volume = {701},
pages = {120561},
year = {2027},
issn = {0012-821X},
doi = {https://doi.org/10.1016/j.epsl.2026.120561},
url = {https://www.sciencedirect.com/science/article/pii/S0012821X26007387},
author = {Y. Datu Adiatma and Anders Lindskog and Mackenzie S. Fravel and Josh T. Crissey and Merid Schwartz and Gary A. White and Per Ahlberg and Rachel E.B. Reid and Timothy W. Lyons and Nevin P. Kozik and Benjamin C. Gill and Jeremy D. Owens and Seth A. Young}
}
```

or (plaintext):
```bash
Adiatma, Y.D., Lindskog, A., Fravel, M.S., Crissey, J.T., Schwartz, M., White, G.A., Ahlberg, P., Reid, R.E.B., Lyons, T.W., Kozik, N.P., Gill, B.C., Owens, J.D., Young, S.A., 2027. Oscillatory paleoredox conditions in early Paleozoic oceans. Earth and Planetary Science Letters 701, 120561. https://doi.org/10.1016/j.epsl.2026.120561
```

## Contact
If you have any questions or comments please feel free reach out to me via 
email:
 - yadiatma@fsu.edu
 - datu.adiatma@proton.me