# Unifying-patch-and-population-models


Matlab code in the manuscript *"Reconciling contrasting predictions from patch- and population-based spatial models"*.


The tables below identify which scripts correspond to each analysis. To reproduce a particular panel, please check the scenario and dispersal-rate grid against the relevant figure caption and Appendix S1, Table S1. The default settings and parameters do not cover every panel.


## 1. Deterministic dynamics with pulse perturbations


Folder: [`1_deterministic_simulation/`](1_deterministic_simulation/)


| Main script | Analysis | Figures |
| --- | --- | --- |
| [`single_det_LV_main.m`](1_deterministic_simulation/single_det_LV_main.m) | Single-species logistic model | 3 |
| [`single_det_resource_main.m`](1_deterministic_simulation/single_det_resource_main.m) | Single-species resource competition model | S2 |
| [`two_det_LV_invasion_main.m`](1_deterministic_simulation/two_det_LV_invasion_main.m) | Mutual invasion in the Lotka–Volterra model | 5, S8a–c |
| [`two_det_LV_main.m`](1_deterministic_simulation/two_det_LV_main.m) | Two-species Lotka–Volterra model: relative and absolute abundance | S7, S8d–i |
| [`two_det_resource_invasion_main.m`](1_deterministic_simulation/two_det_resource_invasion_main.m) | Mutual invasion in the resource competition model | S9a–c |
| [`two_det_resource_main.m`](1_deterministic_simulation/two_det_resource_main.m) | Two-species consumer–resource model: relative and absolute abundance | S9d–i |
| [`two_patch_trajectories.m`](1_deterministic_simulation/two_patch_trajectories.m) | Two-patch metapopulation size trajectories | S1 |


**Supporting functions:** [`det_LV_ode.m`](1_deterministic_simulation/det_LV_ode.m) and [`det_resource_ode.m`](1_deterministic_simulation/det_resource_ode.m) define the ODEs. [`invasion_analysis_LV.m`](1_deterministic_simulation/invasion_analysis_LV.m) and [`invasion_analysis_resource.m`](1_deterministic_simulation/invasion_analysis_resource.m) compute invader growth for the two models.


## 2. Dynamics with environmental stochasticity


Folder: [`2_sde_simulation/`](2_sde_simulation/)


| Main script | Analysis | Figures |
| --- | --- | --- |
| [`single_sde_lv_main.m`](2_sde_simulation/single_sde_lv_main.m) | Single-species logistic model | 4a–b, S3 |
| [`single_sde_resource_main.m`](2_sde_simulation/single_sde_resource_main.m) | Single-species resource competition model | S4 |
| [`two_sde_lv_main.m`](2_sde_simulation/two_sde_lv_main.m) | Two-species Lotka–Volterra model | S10, S11 |
| [`two_sde_resource_main.m`](2_sde_simulation/two_sde_resource_main.m) | Two-species resource competition model | S12 |


**Supporting functions:** [`LV_sde.m`](2_sde_simulation/LV_sde.m) runs the logistic and Lotka–Volterra SDE simulations. [`consumer_drift.m`](2_sde_simulation/consumer_drift.m) defines the drift for the consumer–resource SDEs.


## 3. Dynamics with demographic stochasticity


Folder: [`3_demographic_simulation/`](3_demographic_simulation/)


| Main script | Analysis | Figures |
| --- | --- | --- |
| [`single_dem_LV_main.m`](3_demographic_simulation/single_dem_LV_main.m) | Single-species logistic model | 4c–d, S5 |
| [`single_dem_resource_main.m`](3_demographic_simulation/single_dem_resource_main.m) | Single-species resource competition model | S6 |
| [`two_dem_LV_main.m`](3_demographic_simulation/two_dem_LV_main.m) | Two-species Lotka–Volterra model | S13, S14 |
| [`two_dem_resource_main.m`](3_demographic_simulation/two_dem_resource_main.m) | Two-species resource competition model | S15 |


**Supporting functions:** [`dem_LV_dispersal.m`](3_demographic_simulation/dem_LV_dispersal.m) defines dispersal between birth and death events. [`dem_resource_dispersal.m`](3_demographic_simulation/dem_resource_dispersal.m) defines continuous resource dynamics.