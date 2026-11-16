# Suggested manuscript rewording and response language

## Control plateau slope / residual response
We thank the reviewer for pointing out the downward trend during the stimulation plateau. In the revised analysis we no longer treat this as an anecdotal feature of a single fit. We quantify the stimulation-plateau slope for every experimental K-pump trace using the same plateau-window feature already implemented in our feature-extraction notebook (`plateau_slope_mV_per_s`). This analysis shows that the plateau slope is present in the experimental population, especially in control recordings, where most sweeps have a negative plateau slope. We therefore interpret the slope as an experimentally present slow-drift component, likely related to patch/seal/leak evolution under whole-cell current-clamp, rather than a behavior invented by the model. We now report model-vs-target plateau slope, residual plateau slope, and rise-overshoot metrics for every accepted configuration.

## Fit performance
We added trace-level metrics (RMSE, NRMSE, MAE, and R²) and feature-level pass/fail metrics against experimental variability envelopes. The model is therefore evaluated quantitatively rather than by visual trace similarity alone.

## Parameter-space structure
We revised the parameter-space analysis. UMAP, when available, is used only as a visualization layer. Clustering is performed and validated in three spaces: the original fitted parameter space, an effective parameter space (`Pkgap`, drive strength, volume ratio, and current-to-flux conversion proxies), and a mechanistic-score space derived from flux/current/gate summaries. Cluster claims are reported with silhouette, Davies–Bouldin, Calinski–Harabasz, and seed-stability metrics, and they are run for control, MFA, barium/MFA+Ba, and the pooled ensemble.

## Ko compensation
We replaced the qualitative statement that degeneracy ensures K+ homeostasis with a class-based analysis of model-internal Ko recovery. Each accepted trajectory is labeled as fast compensated, slow compensated, delayed compensated, or not compensated based on recovery time and final error. These classes are then cross-tabulated against input current, parameter-space clusters, and mechanistic modes.

## Reduced-model limitation
We now state explicitly that the model does not prove full physiological K+ homeostasis. It captures a lower-dimensional projection of local uptake, gap-junctional electrical coupling, and state-dependent spatial redistribution under the iontronic K-pump protocol. Na/K-ATPase, Ca2+-dependent pathways, pH regulation, volume changes, and explicit spatial ECS gradients remain outside the current model scope.
